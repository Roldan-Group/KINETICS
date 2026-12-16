"""
Side-effect-free kinetics module for the object-based microkinetic workflow.

This module is designed to work with Main.py, where each stage is called as Routine(model).

Expected model structure:
	model.species[name]      -> Species object
	model.processes[id]     -> Process object
	species.thermo          -> ThermodynamicProperties object

Main outputs kept in memory:
	RConstants(model).results
	REquations(model).all_equations
	Profile(model).data
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import reduce
from math import gcd
from typing import Iterable
import numpy as np
import sympy as sp
from collections import Counter
from Thermodynamics import Enthalpy, Interpolation, positive_weighted_frequencies
from Symbols_def import temp, h, kb, hc, JtoeV, constants, cov


@dataclass(slots=True)
class KineticProperties:
	activation: sp.Expr | float = 0.0
	activation_gibbs: sp.Expr | float = 0.0
	sticky: sp.Expr | float = 1.0
	arrhenius: sp.Expr | float = 1.0
	ktunneling: sp.Expr | float = 1.0
	krate0: sp.Expr | float = 0.0
	reaction_energy: sp.Expr | float = 0.0

@dataclass(slots=True)
class KineticsResults:
	by_process: dict[str, KineticProperties] = field(default_factory=dict)
	matched_profile: dict[str, dict[str, float]] = field(default_factory=dict)
	matched_references: dict[str, tuple[str, str, tuple[float, ...]]] = field(default_factory=dict)

# --- DEFINITIONS
def _model_key(model) -> int:
	return id(model)

def kinetic_results(model) -> KineticsResults:
	"""Return the in-memory kinetic results associated with a model."""
	key = _model_key(model)
	return model.kinetics

def process_key(process) -> str:
	return str(process.id)

def process_kinetics(model, process) -> KineticProperties:
	results = kinetic_results(model)
	key = process_key(process)
	if key not in results.by_process:
		results.by_process[key] = KineticProperties()
	kin = results.by_process[key]
	if hasattr(process, "kinetics"):
		try:
			if process.kinetics is None:
				process.kinetics = kin
			else:
				process.kinetics.activation = kin.activation
				process.kinetics.activation_gibbs = kin.activation_gibbs
				process.kinetics.sticky = kin.sticky
				process.kinetics.arrhenius = kin.arrhenius
				process.kinetics.ktunneling = kin.ktunneling
				process.kinetics.krate0 = kin.krate0
		except (AttributeError, TypeError):
			pass
	return kin

def get_thermo(species):
	if not hasattr(species, "thermo"):
		raise AttributeError(f"{species.name}: missing `thermo`; run Thermodynamics before Kinetics.")
	return species.thermo

def species_kind(species) -> str:
	return str(species.kind).lower()

def is_molecule(species) -> bool:
	return species_kind(species) == "molecule"

def is_surface(species) -> bool:
	return species_kind(species) == "surface"

def is_adsorbed_like(species) -> bool:
	return species_kind(species) in {"adsorbate", "transitionstate", "ts"}

def first_existing_attr(obj, names: Iterable[str], default=None):
	for name in names:
		if hasattr(obj, name):
			value = getattr(obj, name)
			if value is not None:
				return value
	return default


class MatchedCoverage:
	"""Match full DFT cells for each elementary process at a common spectator coverage."""
	def __init__(self, model):
		self.model = model
		self.species = model.species
		self.backgrounds = {}
		self.raw_cache = {}
		self.coverage_sites = {s.sites for s in self.species.values() if s.coverage_model}
		self.surfaces = {s.sites: s for s in self.species.values() if is_surface(s)}
		self.dynamic = {i.species for p in model.processes.values() for i in (*p.reactants, *p.products)}

	@staticmethod
	def fragment_key(fragments):
		if fragments is None:
			return None
		return Counter(tuple(sorted(f.items())) for f in fragments)

	@staticmethod
	def fragment_atoms(fragments):
		atoms = Counter()
		for fragment, multiplicity in fragments.items():
			for element, number in fragment:
				atoms[element] += number * multiplicity
		return atoms

	@staticmethod
	def coefficient(item):
		n = int(item.coefficient)
		if n <= 0 or n != item.coefficient:
			raise ValueError(f"{item.species}: matched DFT states require positive integer coefficients.")
		return n

	def background(self, site):
		if site in self.backgrounds:
			return self.backgrounds[site]
		surface = self.surfaces.get(site)
		if surface is None or not surface.atom_composition or not surface.maxsites:
			raise ValueError(f"{site}: a reference surface with ATOM_COMPOSITION and MAXSITES is required.")
		candidates = []
		for s in self.species.values():
			if s.name not in self.dynamic or not is_adsorbed_like(s) or s.sites != site:
				continue
			if not s.coverage_model:
				continue
			keys = [self.fragment_key(p.fragment_compositions) for p in s.coverage_model]
			if any(k is None for k in keys):
				continue
			types = {f for k in keys for f in k}
			clean = any(not k and p.coverage == 0 and p.atom_composition == surface.atom_composition
			            for p, k in zip(s.coverage_model, keys))
			if clean and len(types) == 1:
				candidates.append((s, next(iter(types))))
		if len(candidates) != 1:
			raise ValueError(f"{site}: expected one pure spectator coverage series, found {len(candidates)}.")
		ref, fragment = candidates[0]
		self.backgrounds[site] = (surface, ref, fragment)
		return self.backgrounds[site]

	def active_fragment(self, species, ref, spectator):
		if species.name == ref.name:
			return spectator
		configs = species.coverage_model or [species]
		active = []
		for p in configs:
			f = self.fragment_key(p.fragment_compositions)
			if f is None:
				raise ValueError(f"{species.name}: active fragment cannot be identified; FRAGMENTS is unknown.")
			f.pop(spectator, None)
			if sum(f.values()) != 1:
				raise ValueError(f"{species.name}: expected one identifiable non-spectator fragment.")
			active.append(next(iter(f)))
		if len(set(active)) != 1:
			raise ValueError(f"{species.name}: non-spectator fragment changes with coverage.")
		return active[0]

	def describe(self, items, ref, spectator):
		ads = []
		fragments = Counter()
		gas_atoms = Counter()
		gas = [sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(1)]
		for item in items:
			s = self.species[item.species]
			n = self.coefficient(item)
			if is_adsorbed_like(s):
				ads.append(s)
				fragments[self.active_fragment(s, ref, spectator)] += n
			elif is_molecule(s):
				if not s.atom_composition:
					raise ValueError(f"{s.name}: missing ATOM_COMPOSITION.")
				for element, number in s.atom_composition.items():
					gas_atoms[element] += n * number
				gas[0] += n * s.energy0
				gas[1] += n * s.thermo.energy_zpe
				gas[2] += n * s.thermo.gibbs3d
				gas[3] *= s.thermo.q3d ** n
		return ads, fragments, gas_atoms, gas

	def raw(self, species, point):
		key = (species.name, id(point))
		if key not in self.raw_cache:
			freqs, weights = positive_weighted_frequencies(point.frequencies, point.vibrational_weights)
			e0 = sp.Float(point.energy0)
			ezpe = e0 + Enthalpy.zero_point_energy(freqs, weights)
			logq = sp.log(species.degeneracy)
			logq -= sp.Add(*[w * sp.log(1 - sp.exp(-hc * f / (kb * temp))) for f, w in zip(freqs, weights)])
			self.raw_cache[key] = (e0, ezpe, logq)
		return self.raw_cache[key]

	def select(self, species, atoms, fragments=None):
		candidates = []
		for s in {s.name: s for s in species}.values():
			for p in s.coverage_model or [s]:
				if not p.atom_composition:
					raise ValueError(f"{s.name}: missing ATOM_COMPOSITION.")
				if Counter(p.atom_composition) != atoms:
					continue
				if fragments is not None and self.fragment_key(p.fragment_compositions) != fragments:
					continue
				candidates.append((s, p))
		if len(candidates) > 1:
			raise ValueError(f"Ambiguous DFT configurations for {dict(atoms)}: {[s.name for s, p in candidates]}.")
		return candidates[0] if candidates else None

	def match(self, process):
		all_items = (*process.reactants, *process.products, *process.ts)
		sites = {self.species[i.species].sites for i in all_items if not is_molecule(self.species[i.species])}
		if not sites & self.coverage_sites:
			return None
		if len(sites) != 1:
			raise ValueError(f"Process {process.id}: multi-site DFT coverage matching is not implemented.")
		site = next(iter(sites))
		surface, ref, spectator = self.background(site)
		states = {"reactants": self.describe(process.reactants, ref, spectator),
		          "products": self.describe(process.products, ref, spectator)}
		totals = [self.fragment_atoms(f) + g for _, f, g, _ in states.values()]
		if totals[0] != totals[1]:
			raise ValueError(f"Process {process.id}: unbalanced atoms {dict(totals[0])} -> {dict(totals[1])}.")
		if process.ts:
			ts_ads = [i for i in process.ts if is_adsorbed_like(self.species[i.species])]
			if len(ts_ads) != 1 or self.coefficient(ts_ads[0]) != 1:
				raise ValueError(f"Process {process.id}: expected one explicit surface TS configuration.")
			ts_gas = [i for i in process.ts if is_molecule(self.species[i.species])]
			_, _, gas_atoms, gas = self.describe(ts_gas, ref, spectator)
			active = totals[0].copy()
			active.subtract(gas_atoms)
			if any(n < 0 for n in active.values()):
				raise ValueError(f"Process {process.id}: transition-state gas composition is inconsistent.")
			states["ts"] = ([self.species[ts_ads[0].species]], None, +active, gas)
		rows = {name: [] for name in states}
		theta_values = []
		for background in sorted(ref.coverage_model, key=lambda p: p.coverage):
			bg_fragments = self.fragment_key(background.fragment_compositions)
			if bg_fragments is None or not background.atom_composition:
				raise ValueError(f"{ref.name}: missing background composition.")
			ref_values = self.raw(ref, background)
			matched = {}
			for name, (ads, fragments, active, gas) in states.items():
				wanted = None if fragments is None else bg_fragments + fragments
				atoms = Counter(background.atom_composition)
				atoms.update(active if fragments is None else self.fragment_atoms(fragments))
				if not ads:
					pair = (ref, background)
				else:
					pair = self.select(ads, atoms, wanted)
				if pair is None:
					break
				matched[name] = tuple(a - b for a, b in zip(self.raw(*pair), ref_values))
			if len(matched) == len(states):
				theta_values.append(background.coverage)
				for name, values in matched.items():
					rows[name].append(values)
		if len(theta_values) < 2:
			raise ValueError(f"Process {process.id}: fewer than two matched DFT backgrounds.")
		# Use the instantaneous spectator coverage as the regression variable.
		theta = sp.Symbol(ref.name) * ref.nsites
		result = {}
		for name, values in rows.items():
			_, ezpe, logq = [Interpolation.interpolate(theta_values, list(v)) for v in zip(*values)]
			ezpe, logq = (x.xreplace({cov: theta}) for x in (ezpe, logq))
			gas_e0, gas_ezpe, gas_g, gas_q = states[name][3]
			result[name] = {"energy0": float(values[0][0] + gas_e0),
			                "energy_zpe": ezpe + gas_ezpe,
			                "gibbs3d": ezpe - kb * temp * JtoeV * logq + gas_g,
			                "q3d": sp.exp(logq) * gas_q}
		self.model.kinetics.matched_references[process_key(process)] = (ref.name, site, tuple(theta_values))
		print(f"  Process {process.id}: {ref.name}, matched background coverages {theta_values}.", flush=True)
		return result


class RConstants:
	def __init__(self, model):
		self.model = model
		self.coverage_by_site = {}
		participating_names = {item.species for process in model.processes.values()
							   for item in (*process.reactants, *process.products)}
		for name in sorted(participating_names):
			species = model.species[name]
			if not is_adsorbed_like(species):
				continue
			sites = species.sites
			weight = 1 if species.nsites is None else species.nsites
			self.coverage_by_site[sites] = (self.coverage_by_site.get(sites, 0) + weight * sp.Symbol(name))
		self.matcher = MatchedCoverage(model)
		self.matched_states = {}
		self.build()

	def build(self):
		self.matched_states.clear()
		self.model.kinetics.matched_profile.clear()
		self.model.kinetics.matched_references.clear()
		self.model.kinetics.by_process.clear()
		for pid, process in self.model.processes.items():
			matched = self.matcher.match(process)
			if matched is not None:
				self.matched_states[process_key(process)] = matched
				self.model.kinetics.matched_profile[process_key(process)] = {
					name: values["energy0"] for name, values in matched.items()}
			kinetics = KineticProperties()
			kinetics.activation = self.activation(process)
			kinetics.activation_gibbs = self.activation_gibbs(process)
			kinetics.reaction_energy = self.reaction_energy(process)
			kinetics.arrhenius = self.arrhenius(process)
			kinetics.ktunneling = self.tunneling(process)
			if process.kind.upper() == "A":
				kinetics.sticky = self.sticky(process, kinetics.activation)
				kinetics.krate0 = kinetics.sticky * kinetics.arrhenius * kinetics.ktunneling
			else:
				kinetics.sticky = sp.Integer(1)
				kinetics.krate0 = (kinetics.arrhenius * sp.exp(-kinetics.activation / (kb * temp * JtoeV))
								   * kinetics.ktunneling)
			self.model.kinetics.by_process[pid] = kinetics
		return self.model

	def species(self, name):
		return self.model.species[name]

	@staticmethod
	def is_molecule(species):
		return species.kind.lower() == "molecule"

	def coverage_property(self, name, base):
		species = self.species(name)
		thermo = species.thermo
		if not species.coverage_model:
			return getattr(thermo, base)
		expr = getattr(thermo, base + "_theta")
		if expr is None:
			raise ValueError(f"{name}: missing {base}_theta. Run Energy(model) before RConstants(model).")
		sites = species.sites
		if sites not in self.coverage_by_site:
			raise ValueError(f"{name}: no participating adsorbate defines coverage for site type {sites!r}.")
		return sp.sympify(expr).xreplace({cov: self.coverage_by_site[sites]})

	def gibbs3d(self, name):
		return self.coverage_property(name, "gibbs3d")

	def gibbs2d(self, name):
		species = self.species(name)
		if not self.is_molecule(species):
			raise ValueError(f"{name}: 2D Gibbs free energy is only defined for molecules.")
		return species.thermo.gibbs2d

	def q3d(self, name):
		return self.coverage_property(name, "q3d")

	def state_property(self, process, state, base):
		matched = self.matched_states.get(process_key(process))
		if matched is not None:
			return matched[state][base]
		items = getattr(process, state)
		if base == "q3d":
			return sp.prod(self.q3d(i.species) ** i.coefficient for i in items)
		return sp.Add(*(i.coefficient * self.coverage_property(i.species, base) for i in items))

	def reaction_energy(self, process):
		return self.state_property(process, "products", "gibbs3d") - self.state_property(process, "reactants",
		                                                                                 "gibbs3d")

	def activation(self, process):
		er = self.state_property(process, "reactants", "energy_zpe")
		if process.ts:
			return self.state_property(process, "ts", "energy_zpe") - er
		ep = self.state_property(process, "products", "energy_zpe")
		return sp.Max(sp.Integer(0), ep - er)

	def activation_gibbs(self, process):
		gr = self.state_property(process, "reactants", "gibbs3d")
		if process.ts:
			return self.state_property(process, "ts", "gibbs3d") - gr
		side = "reactants" if process.kind.upper() == "A" else "products"
		gts = self.state_property(process, side, "gibbs3d")
		for item in getattr(process, side):
			s = self.species(item.species)
			if is_molecule(s):
				gts += item.coefficient * (s.thermo.gibbs2d - s.thermo.gibbs3d)
		er = self.state_property(process, "reactants", "energy_zpe")
		ep = self.state_property(process, "products", "energy_zpe")
		gts += sp.Max(er, ep) - self.state_property(process, side, "energy_zpe")
		return gts - gr

	def sticky(self, process, activation):
		qr = self.state_property(process, "reactants", "q3d")
		if process.ts:
			ratio = self.state_property(process, "ts", "q3d") / qr
		else:
			ratio = sp.Integer(1)
			for item in process.reactants:
				s = self.species(item.species)
				if is_molecule(s):
					qts = self.adsorption_qts(s, item.coefficient, activation)
					ratio *= qts / s.thermo.q3d ** item.coefficient
		return sp.Min(sp.Integer(1), ratio * sp.exp(-activation / (kb * temp * JtoeV)))

	def adsorption_qts(self, species, coefficient, activation):
		''' The vibrational partition function is shared, but translational and rotational degrees of freedom are
		progressively restricted.  '''
		thermo = species.thermo
		qinternal = (thermo.qrot * thermo.qelec * thermo.qvib3d)
		expr1 = thermo.q3d ** coefficient
		expr2 = thermo.q2d ** coefficient
		expr3 = qinternal ** coefficient
		expr4 = (thermo.qelec * thermo.qvib3d) ** coefficient
		s1 = self.smooth_step(activation, 0.25, 0.02)
		s2 = self.smooth_step(activation, 0.70, 0.05)
		s3 = self.smooth_step(activation, 1.00, 0.05)
		w1 = 1 - s1
		w2 = s1 * (1 - s2)
		w3 = s1 * s2 * (1 - s3)
		w4 = s1 * s2 * s3
		return (w1 * expr1 + w2 * expr2 + w3 * expr3 + w4 * expr4)

	@staticmethod
	def smooth_step(x, x0, width):
		return 1 / (1 + sp.exp(-(x - x0) / width))

	def arrhenius(self, process):
		if process.kind.upper() == "A":
			molecule = self.adsorbing_molecule(process)
			mass = molecule.mass
			area = molecule.area
			if mass is None:
				raise ValueError(f"{molecule.name}: molecular mass is required for adsorption.")
			if area is None:
				raise ValueError(f"{molecule.name}: adsorption area could not be resolved from the surface site information.")
			return area / sp.sqrt(2 * sp.pi * mass * kb * temp)
		qts = self.transition_state_partition_function(process)
		qr = self.state_property(process, "reactants", "q3d")
		return kb * temp / h * qts / qr

	def transition_state_partition_function(self, process):
		if process.ts:
			return self.state_property(process, "ts", "q3d")
		qts = self.state_property(process, "products", "q3d")
		for item in process.products:
			s = self.species(item.species)
			if is_molecule(s):
				qts *= (s.thermo.q2d / s.thermo.q3d) ** item.coefficient
		return qts

	def adsorbing_molecule(self, process):
		for item in process.reactants:
			species = self.species(item.species)
			if self.is_molecule(species):
				return species
		raise ValueError(f"Process {process.id}: adsorption process has no molecular reactant.")

	def tunneling(self, process):
		''' Second order harmonic Wigner approach to shallow quantum tunneling valid for
		vast numbers of reaction including surface-catalysed --> DOI: 10.1039/C4CP03235G '''
		correction = sp.Integer(1)
		for item in process.ts:
			species = self.species(item.species)
			imaginary_frequencies = [abs(float(freq)) for freq in species.frequencies if freq < 0.0]
			if not imaginary_frequencies:
				continue
			ifreq = max(imaginary_frequencies)	# Dominant imaginary frequency
			correction *= (1 + sp.Rational(1, 24) * (hc * ifreq / (kb * temp))**2)
		return correction


class REquations:
	def __init__(self, model):
		self.model = model
		self.build()

	def build(self):
		constant_temperature: dict[str, list[sp.Expr]] = {}
		equation_factors: dict[str, list[float]] = {}
		tpd: dict[str, list[sp.Expr]] = {}
		tpd_factors: dict[str, list[float]] = {}
		for name in self.dynamic_species_names():
			constant_temperature[name] = []
			equation_factors[name] = []
			tpd[name] = []
			tpd_factors[name] = []
			for process in self.model.processes.values():
				equation, factor = self.equation(process, name)
				constant_temperature[name].append(equation)
				equation_factors[name].append(factor)
				if process.kind.upper() != "A":
					tpd[name].append(equation)
					tpd_factors[name].append(factor)
		eq = self.model.equations
		eq.isothermal = constant_temperature
		eq.equation_factors = equation_factors
		eq.tpd = tpd
		eq.tpd_factors = tpd_factors
		eq.overall_stoichiometry = self.overall_stoichiometry()
		return self.model

	def dynamic_species_names(self) -> list[str]:
		names = set()
		for process in self.model.processes.values():
			names.update(item.species for item in process.reactants)
			names.update(item.species for item in process.products)
		return sorted(name for name in names if not is_surface(self.model.species[name]))

	@staticmethod
	def coefficient_for(items, name: str) -> float:
		return sum(float(item.coefficient) for item in items if item.species == name)

	def equation(self, process, name: str) -> tuple[sp.Expr, float]:
		product_coeff = self.coefficient_for(process.products, name)
		reactant_coeff = self.coefficient_for(process.reactants, name)
		net_factor = product_coeff - reactant_coeff
		if net_factor == 0.0:
			return sp.Integer(0), 0.0
		kin = process_kinetics(self.model, process)
		if kin.krate0 == 0.0:
			raise ValueError(f"Process {process.id}: missing krate0. Run RConstants(model) before REquations(model).")
		rate = kin.krate0
		for item in process.reactants:
			rate *= sp.Symbol(item.species) ** item.coefficient
		return net_factor * rate, net_factor

	def overall_stoichiometry(self) -> list[sp.Expr]:
		names = self.dynamic_species_names()
		factors = self.model.equations.equation_factors
		ids = list(self.model.processes)
		if len(ids) % 2:
			raise ValueError("Expected consecutive reversible process pairs.")
		for name in names:		# Verify forward/backward stoichiometry.
			for i in range(0, len(ids), 2):
				if not np.isclose(factors[name][i] + factors[name][i + 1], 0.0, atol=1e-12,	rtol=0.0,):
					raise ValueError(f"Processes {ids[i]} and {ids[i + 1]} are not reversible for {name}.")
		forward = list(range(0, len(ids), 2))
		S = sp.Matrix([[sp.nsimplify(factors[name][i]) for i in forward] for name in names])
		ads_indices = [i for i, name in enumerate(names) if is_adsorbed_like(self.model.species[name])]
		ads = S.extract(ads_indices, list(range(len(forward))),)
		candidates = [S * vector for vector in ads.nullspace()]# Eliminate accumulation of surface intermediates.
		candidates = [vector for vector in candidates if any(value != 0 for value in vector)]
		# Determine linearly independent overall reactions.
		basis = (sp.Matrix.hstack(*candidates).columnspace() if candidates else [])
		reactions = []
		for vector in basis:
			vector = self.normalise_integer_vector(vector)
			feed_change = sum(vector[i]	for i, name in enumerate(names)	if (is_molecule(self.model.species[name])
                                                                      and self.model.species[name].pressure0 > 0.0))
			if feed_change > 0:
				vector = -vector
			reactions.append(list(vector))
		self.model.equations.overall_reactions = reactions
		# Retain the original attribute for compatibility.
		return reactions[0] if reactions else []

	@staticmethod
	def normalise_integer_vector(vector):
		values = [value for value in vector]
		denominators = [value.as_numer_denom()[1] for value in values]
		def lcm(a, b):
			return abs(int(a) * int(b)) // gcd(int(a), int(b))
		lcm_denominator = reduce(lcm, denominators, 1)
		integers = [int(value * lcm_denominator) for value in values]
		nonzero = [abs(value) for value in integers if value != 0]
		if nonzero:
			common = reduce(gcd, nonzero)
			integers = [value // common for value in integers]
		return sp.Matrix(integers)


class Profile:
	"""Build an in-memory free-energy profile table."""
	def __init__(self, model, temp_num: float = 300.0):
		self.model = model
		self.temp_num = temp_num
		self.cache: dict[tuple, float] = {}
		self.data = self.build()
		self.model.profile.data = self.data

	def build(self) -> list[list[str]]:
		data: list[list[str]] = [["Process", "Kind", "Reaction", f"E0 [eV]", "Ea [eV]", "Er [eV]"]]
		for process in self.model.processes.values():
			react_state = self.state_key(process.reactants)
			product_state = self.state_key(process.products)
			matched = self.model.kinetics.matched_profile.get(process_key(process))
			if matched is not None:
				g_react = matched["reactants"]
				g_product = matched["products"]
				g_ts = matched.get("ts")
			else:
				g_react = self.state_energy(react_state)
				g_product = self.state_energy(product_state)
				g_ts = self.state_energy(self.state_key(process.ts)) if process.ts else None
			ts_label = self.state_label(self.state_key(process.ts)) if process.ts else ""
			ea = g_ts - g_react if g_ts is not None else None
			er = g_product - g_react
			reaction = " > ".join([self.state_label(react_state), ts_label, self.state_label(product_state),])
			energy_path = " > ".join([f"{g_react:.2f}", f"{g_ts:.2f}" if g_ts is not None else "", f"{g_product:.2f}",])
			data.append([str(process.id), process.kind, reaction, energy_path,
						 f"{ea:.2f}" if ea is not None else "---", f"{er:.2f}",])
		return data

	def species_gibbs(self, name: str):
		species = self.model.species[name]
		thermo = get_thermo(species)
		if is_molecule(species):
			return thermo.gibbs3d
		return first_existing_attr(thermo, ["gibbs_theta", "gibbs3d"])

	def species_gibbs_adsorption_ts(self, name: str):
		species = self.model.species[name]
		thermo = get_thermo(species)
		if is_molecule(species):
			return thermo.gibbs2d
		return first_existing_attr(thermo, ["gibbs_theta", "gibbs3d"])

	def state_energy(self, state) -> float:
		"""Total DFT electronic energy E0 of a reaction state."""
		if state in self.cache:
			return self.cache[state]
		value = 0.0
		for name, coefficient in state:
			species = self.model.species[name]
			if species.coverage_model:  # lowest explicitly supplied coverage for each species to Profile.txt
				point = min(species.coverage_model, key=lambda p: p.coverage,)
				energy0 = point.energy0
			else:
				energy0 = species.energy0
			value += coefficient * float(energy0)
		self.cache[state] = value
		return value

	def state_energy_adsorption_ts(self, state) -> float:
		"""Electronic energy of the specified state."""
		return self.state_energy(state)

	def evaluate_at_temperature(self, expr) -> float:
		func = sp.lambdify(temp, expr, ("numpy", "sympy"))
		return float(func(self.temp_num))

	@staticmethod
	def state_key(items):
		return tuple(sorted((item.species, float(item.coefficient)) for item in items))

	@staticmethod
	def state_label(state) -> str:
		pieces = []
		for name, coefficient in state:
			if float(coefficient).is_integer():
				coefficient = int(coefficient)
			pieces.append(f"{coefficient}.{name}")
		return " + ".join(pieces)

