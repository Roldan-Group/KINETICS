"""
Main driver for the microkinetic workflow.

Workflow:
	Atomistic outputs -> Input2mk.py -> file.mk.in -> Main_refactored.py
	-> Thermodynamics.py -> Kinetics.py -> Experiments.py

by Alberto Roldan
"""

from __future__ import annotations
import argparse, re, time, math
from dataclasses import dataclass, field
from enum import Enum
from collections import Counter
import sympy as sp

from Thermodynamics import Energy, PartitionFunctions
from Kinetics import (Profile, RConstants, REquations, KineticsResults)
from Experiments import (Isothermal, TPR, ExperimentResults)
from Diagnostics import DiagnosticResults, Diagnostics
from PrintModel import ThermodynamicsReporter, KineticsReporter, ExperimentReporter, DiagnosticsReporter
from Symbols_def import kb, temp



class SpeciesType(str, Enum):
	molecule = "Molecule"
	surface = "Surface"
	adsorbate = "Adsorbate"
	ts = "TransitionState"
	unknown = "Unknown"

@dataclass
class CoveragePoint:
	coverage: float
	energy0: float = 0.0
	frequencies: list[float] = field(default_factory=list)
	vibrational_weights: list[float] = field(default_factory=list)
	ir_intensities: list[float] = field(default_factory=list)
	atom_composition: dict[str, int] = field(default_factory=dict)
	fragment_compositions: list[dict[str, int]] | None = None

@dataclass
class Species:      # SYSTEMS in the reaction (not in coverage)
	name: str
	energy0: float = 0.0
	kind: str = SpeciesType.unknown.value
	frequencies: list[float] = field(default_factory=list)
	vibrational_weights: list[float] = field(default_factory=list)
	ir_intensities: list[float] = field(default_factory=list)
	degeneracy: int = 1
	mass: float | None = None
	symmetry_factor: float = 1.0
	pressure0: float = 0.0
	coverage0: float = 0.0
	linear: bool = False
	inertia: list[float] = field(default_factory=list)
	nmolsites: float = 1.0
	molsite: str | None = None
	volume: sp.Expr | None = None
	pressure: sp.Symbol | None = None
	area: float | None = None   # m^2 per site for surfaces
	sites: str | None = None    # Identity of the associated surface site
	nsites: float | None = None   # Number of occupied sites
	maxsites: int | None = None # Maximum number of available sites in the atomistic surface model
	coverage_model: list[CoveragePoint] = field(default_factory=list)
	dft_sites: float | None = None
	atom_composition: dict[str, int] = field(default_factory=dict)
	fragment_compositions: list[dict[str, int]] | None = None

@dataclass
class SpeciesCoefficient:   # reaction stoichiometry
	species: str
	coefficient: float = 1.0

@dataclass(slots=True)
class KineticProperties:
	activation: sp.Expr | float = 0.0
	activation_gibbs: sp.Expr | float = 0.0
	sticky: sp.Expr | float = 1.0
	arrhenius: sp.Expr | float = 1.0
	ktunneling: sp.Expr | float = 1.0
	krate0: sp.Expr | float = 0.0

@dataclass(slots=True)
class Process:
	id: int
	kind: str
	reactants: list[SpeciesCoefficient]
	products: list[SpeciesCoefficient]
	ts: list[SpeciesCoefficient] = field(default_factory=list)
	kinetics: KineticProperties = field(default_factory=KineticProperties)
	@property
	def reactant_names(self) -> list[str]:
		return [item.species for item in self.reactants]
	@property
	def product_names(self) -> list[str]:
		return [item.species for item in self.products]
	@property
	def ts_names(self) -> list[str]:
		return [item.species for item in self.ts]
	@property
	def reactant_stoich(self) -> list[float]:
		return [item.coefficient for item in self.reactants]
	@property
	def product_stoich(self) -> list[float]:
		return [item.coefficient for item in self.products]

@dataclass(slots=True)
class Scan:
	start: float
	stop: float | None = None
	step: float | None = None
	def values(self) -> list[float]:
		if self.stop is None:
			return [self.start]
		if self.step is None or self.step == 0:
			raise ValueError("Scan requires a non-zero step when stop is provided.")
		values: list[float] = []
		x = self.start
		if self.step > 0:
			while x <= self.stop + 1e-12:
				values.append(x)
				x += self.step
		else:
			while x >= self.stop - 1e-12:
				values.append(x)
				x += self.step
		return values

@dataclass(slots=True)
class TPRConditions:
	temperature_initial: float = 150.0
	temperature_final: float = 1273.0
	temperature_step: float = 1.0
	heating_rate: float = 5.0      # K/min

@dataclass(slots=True)
class Conditions:
	temperature: Scan | None = None
	time: Scan | None = None
	potential: Scan | None = None
	ph: Scan | None = None
	run_tpr: bool = False      # switch on/off the TPR experiment
	tpr: TPRConditions = field(default_factory=TPRConditions)

@dataclass(slots=True)
class EquationResults:
	isothermal: dict[str, list[sp.Expr]] = field(default_factory=dict)
	equation_factors: dict[str, list[float]] = field(default_factory=dict)
	tpd: dict[str, list[sp.Expr]] = field(default_factory=dict)
	tpd_factors: dict[str, list[float]] = field(default_factory=dict)
	overall_stoichiometry: list[sp.Expr] = field(default_factory=list)
	overall_reactions: list[list[sp.Expr]] = field(default_factory=list)

@dataclass(slots=True)
class ProfileResults:
	data: list[list[str]] = field(default_factory=list)

@dataclass(slots=True)
class MKModel:
	conditions: Conditions = field(default_factory=Conditions)
	species: dict[str, Species] = field(default_factory=dict)
	processes: dict[str, Process] = field(default_factory=dict)
	equations: EquationResults = field(default_factory=EquationResults)
	kinetics: KineticsResults = field(default_factory=KineticsResults)
	experiments: ExperimentResults = field(default_factory=ExperimentResults)
	profile: ProfileResults = field(default_factory=ProfileResults)
	diagnostics: DiagnosticResults | None = None

# --- PARSERS
def strip_comment(line: str) -> str:
	return line.split("#", 1)[0].strip()

def split_keyword(line: str) -> tuple[str, str]:
	clean = strip_comment(line)
	if "=" not in clean:
		raise ValueError(f"Expected KEY = VALUE, got: {line!r}")
	key, value = clean.split("=", 1)
	return key.strip().upper(), value.strip()

def parse_bool(value: str) -> bool:
	return value.strip().lower() in {"true", "t", "yes", "y", "1", ".true."}

def parse_scan(value: str) -> Scan:
	values = [float(x) for x in value.split()]
	if len(values) == 1:
		return Scan(start=values[0])
	elif len(values) == 2:
		return Scan(start=0.0, stop=values[0], step=values[1])
	elif len(values) == 3:
		return Scan(start=values[0], stop=values[1], step=values[2])
	raise ValueError( f"Scan expects 1, 2, or 3 values, got {len(values)}: {value}")

def parse_species_process(text: str) -> list[SpeciesCoefficient]:
	items: list[SpeciesCoefficient] = []
	stoich_re = re.compile(r"^([0-9]*\.?[0-9]+)\s*([A-Za-z_][A-Za-z0-9_]*)$")
	for raw_term in text.split("+"):
		term = raw_term.strip()
		if not term:
			continue
		match = stoich_re.match(term)
		if match:
			coeff = float(match.group(1))
			name = match.group(2)
		else:
			coeff = 1.0
			name = term
		items.append(SpeciesCoefficient(species=name, coefficient=coeff,))
	return items

def parse_process(line: str, number: int) -> Process:
	_, right = line.split("=", 1)
	fields = right.strip().split(maxsplit=1)
	if len(fields) != 2:
		raise ValueError(f"Invalid PROCESS line: {line}")
	kind = fields[0]
	reaction = fields[1]
	pieces = [piece.strip() for piece in reaction.split(">")]
	if len(pieces) == 2:
		reactants = parse_species_process(pieces[0])
		ts = []
		products = parse_species_process(pieces[1])
	elif len(pieces) == 3:
		reactants = parse_species_process(pieces[0])
		if pieces[1] in {"", "1", "none", "None"}:
			ts = []
		else:
			ts = parse_species_process(pieces[1])
		products = parse_species_process(pieces[2])
	else:
		raise ValueError(f"Cannot parse process:\n{line}")
	return Process(id=number, kind=kind, reactants=reactants, ts=ts, products=products,)

def validate_vibrational_weights(frequencies: list[float], weights: list[float], *, label: str,) -> list[float]:
	"""   Validate vibrational weights and assign unit weights when they are not explicitly provided.    """
	if not all(math.isfinite(freq) for freq in frequencies):
		raise ValueError(f"{label}: Non-finite vibrational frequencies.")
	if not weights:
		return [1.0] * len(frequencies)
	if len(weights) != len(frequencies):
		raise ValueError(f"{label}: Inconsistent vibrational data.\n  Frequencies = {len(frequencies)}\n"
						 f"  Weights     = {len(weights)}")
	for i, weight in enumerate(weights):
		if not math.isfinite(weight):
			raise ValueError(f"{label}: Non-finite vibrational weight for mode {i + 1}.")
		if not 0.0 <= weight <= 1.0:
			raise ValueError(f"{label}: Invalid vibrational weight {weight} for mode {i + 1}. "
							 "Expected a value between 0 and 1.")
	return list(weights)

def validate_ir_intensities(frequencies, intensities, *, label,):
	if not intensities:
		return []
	if len(frequencies) != len(intensities):
		raise ValueError(f"{label}: Inconsistent IR data.\n  Frequencies    = {len(frequencies)}\n"
						 f"  IR intensities = {len(intensities)}")
	for i, intensity in enumerate(intensities):
		if not math.isfinite(intensity) or intensity < 0.0:
			raise ValueError(f"{label}: Invalid IR intensity for mode {i + 1}: {intensity}")
	return list(intensities)

def parse_atom_composition(value, *, label):
	composition = {}
	for token in value.split():
		match = re.fullmatch(r"([A-Z][a-z]?):([1-9]\d*)", token)
		if match is None:
			raise ValueError(f"{label}: invalid elemental composition entry {token!r}.")
		element, number = match.groups()
		if element in composition:
			raise ValueError(f"{label}: duplicate element {element!r} in ATOM_COMPOSITION.")
		composition[element] = int(number)
	if not composition:
		raise ValueError(f"{label}: empty elemental composition.")
	return composition

def parse_fragments(value, *, label):
	value = value.strip()
	if value.upper() == "UNKNOWN":
		return None
	if value.upper() == "NONE":
		return []
	return [parse_atom_composition(fragment, label=label) for fragment in value.split("|")]

def parse_system(lines, i):
	name = lines[i].split("=", 1)[1].strip()
	species = Species(name=name)
	footprint = None
	i += 1
	while not lines[i].startswith("END"):
		line = lines[i].strip()
		if not line or line.startswith("#"):
			i += 1
			continue
		if line.startswith("MODEL_COVERAGE"):
			i += 1
			while i < len(lines):
				coverage_line = strip_comment(lines[i])
				if coverage_line == "END_MODEL_COVERAGE":
					break
				if not coverage_line:
					i += 1
					continue
				key, value = split_keyword(coverage_line)
				if key == "POINT":
					fields = value.split()
					if len(fields) < 2:
						raise ValueError(f"{species.name}: POINT requires coverage and electronic energy.")
					species.coverage_model.append(CoveragePoint(coverage=float(fields[0]), energy0=float(fields[1]),
																frequencies=[float(x) for x in fields[2:]],))
				elif key in {"ATOM_COMPOSITION", "FRAGMENTS"}:
					if not species.coverage_model:
						raise ValueError(f"{species.name}: {key} must follow a POINT definition.")
					point = species.coverage_model[-1]
					label = f"{species.name}, coverage={point.coverage:g} ML"
					if key == "ATOM_COMPOSITION":
						point.atom_composition = parse_atom_composition(value, label=label)
					else:
						point.fragment_compositions = parse_fragments(value, label=label)
				elif key == "WEIGHTS3D":
					if not species.coverage_model:
						raise ValueError(f"{species.name}: WEIGHTS3D must follow a POINT definition.")
					point = species.coverage_model[-1]
					if point.vibrational_weights:
						raise ValueError(f"{species.name}: Duplicate weights at coverage {point.coverage:g} ML.")
					point.vibrational_weights = [float(x) for x in value.split()]
				elif key == "IRINTENSITY":
					if not species.coverage_model:
						raise ValueError(f"{species.name}: IRINTENSITY must follow a POINT definition.")
					point = species.coverage_model[-1]
					if point.ir_intensities:
						raise ValueError(f"{species.name}: Duplicate IR intensities at {point.coverage:g} ML.")
					point.ir_intensities = [float(x) for x in value.split()]
				else:
					raise ValueError(f"{species.name}: unexpected keyword {key!r} in MODEL_COVERAGE.")
				i += 1
			else:
				raise ValueError(f"{species.name}: missing END_MODEL_COVERAGE.")
		else:
			key, value = split_keyword(line)
			if key == "TYPE":
				species.kind = value
			elif key == "ATOM_COMPOSITION":
				species.atom_composition = parse_atom_composition(value, label=species.name)
			elif key == "FRAGMENTS":
				species.fragment_compositions = parse_fragments(value, label=species.name)
			elif key in {"E0", "ENERGY", "ENERGY0"}:
				species.energy0 = float(value)
			elif key in {"DEGENERATION", "DEGENERACY"}:
				species.degeneracy = int(float(value))
			elif key == "DEGENERACY":
				species.degeneracy = int(value)
			elif key == "FREQ":
				species.frequencies = [float(x) for x in value.split()]
			elif key == "VIBWEIGHTS":
				species.vibrational_weights = [float(x) for x in value.split()]
			elif key == "IRINTENSITY":
				species.ir_intensities = [float(x) for x in value.split()]
			elif key == "MASS":
				species.mass = float(value)
			elif key == "SYMFACTOR":
				species.symmetry_factor = float(value)
			elif key == "LINEAR":
				species.linear = parse_bool(value)
			elif key == "INERTIA":
				species.inertia = [float(x) for x in value.split()]
			elif key == "IPRESSURE":
				species.pressure0 = float(value)
			elif key == "ICOVERAGE":
				species.coverage0 = float(value)
			elif key == "MOLSITE":
				fields = value.split()
				if len(fields) == 1:
					species.nmolsites = 1.0
					species.molsite = fields[0]
				elif len(fields) == 2:
					species.nmolsites = float(fields[0])
					species.molsite = fields[1]
				else:
					raise ValueError(f"{species.name}: invalid MOLSITE definition: {value}")
			elif key == "IACAT":
				species.area = float(value)
			elif key == "FOOTPRINT":
				footprint = float(value)
				if not math.isfinite(footprint) or footprint < 0:
					raise ValueError(f"{name}: FOOTPRINT must be finite and non-negative.")
			elif key == "MAXSITES":
				species.maxsites = int(value)
				if species.maxsites <= 0:
					raise ValueError(f"{species.name}: MAXSITES must be positive.")
			elif key == "ISITES":
				fields = value.split()
				if len(fields) == 1:
					species.nsites = 1
					species.sites = fields[0]
				elif len(fields) == 2:
					species.nsites = float(fields[0])
					species.sites = fields[1]
				else:
					raise ValueError(f"{species.name}: invalid ISITES definition: {value}")
		i += 1
	species.vibrational_weights = validate_vibrational_weights(species.frequencies,	species.vibrational_weights,
															   label=species.name,)
	species.ir_intensities = validate_ir_intensities(species.frequencies, species.ir_intensities, label=species.name,)
	for point in species.coverage_model:
		label = (f"{species.name}, coverage={point.coverage:g} ML")
		point.vibrational_weights = validate_vibrational_weights(point.frequencies,	point.vibrational_weights,
																 label=label,)
		point.ir_intensities = validate_ir_intensities(point.frequencies, point.ir_intensities, label=label,)
	if species.coverage_model or footprint is not None:    # Preserve the occupancy of the reference DFT configuration.
		species.dft_sites = species.nsites
	if footprint is not None:    # Assign the kinetic site occupancy.
		if species.kind.lower() != "adsorbate":
			raise ValueError(f"{name}: FOOTPRINT is only valid for adsorbates.")

		species.nsites = footprint
	if species.maxsites is not None:
		if species.kind.lower() != "surface":
			raise ValueError(f"{species.name}: MAXSITES can only be defined for surface species.")
		if species.sites is None:
			raise ValueError(f"{species.name}: MAXSITES requires an ISITES definition.")
	return species, i + 1

def molecular_prop(model: MKModel) -> MKModel:
	""" Assign an effective adsorption area to every species that has MOLSITE. """
	surfaces_by_site = {}
	# Build a lookup table from ISITES labels to surface species.
	for surface in model.species.values():
		if surface.kind.lower() != "surface":
			continue
		if surface.sites is None:
			raise ValueError(f"{surface.name}: surface has no ISITES definition.")
		if (surface.area is None or not math.isfinite(surface.area) or surface.area <= 0.0):
			raise ValueError(f"{surface.name}: IACAT must be a finite, positive area per site.")
		if surface.sites in surfaces_by_site:
			raise ValueError(f"Multiple surfaces use the site label {surface.sites!r}.")
		surfaces_by_site[surface.sites] = surface
	# Assign areas to species associated with a surface site.
	for species in model.species.values():
		if species.kind.lower() == "surface":
			continue
		molsite = species.molsite
		if isinstance(molsite, list):
			if len(molsite) != 1:
				raise ValueError(f"{species.name}: multiple MOLSITE labels are not currently supported: {molsite}")
			molsite = molsite[0]
		if molsite is None:        # Species without MOLSITE do not participate in adsorption.
			continue
		surface = surfaces_by_site.get(molsite)
		if surface is None:
			raise ValueError(f"{species.name}: MOLSITE {molsite!r} does not match any surface ISITES label.")
		occupied_sites = species.nmolsites
		if occupied_sites is None:
			occupied_sites = 1.0
		if occupied_sites <= 0:
			raise ValueError(f"{species.name}: nmolsites must be positive, got {occupied_sites}.")
		species.area = occupied_sites * surface.area
	""" Assign the standard-state molecular volume to all gas molecules. """
	p0 = sp.Integer(101325.0)   # Pa
	for species in model.species.values():
		if species.kind.lower() != "molecule":
			continue
		species.volume = kb * temp / p0

	return model

def validate_coverage_models(model: MKModel) -> None:
	"""Validate and organise coverage-dependent configurations."""
	surfaces_by_site = {species.sites: species for species in model.species.values() if species.kind.lower() == "surface"}
	for species in model.species.values():
		if not species.coverage_model:
			continue
		surface = surfaces_by_site.get(species.sites)        # Identify the associated surface.
		if surface is None:
			raise ValueError(f"{species.name}: no surface associated with site type {species.sites!r}.")
		if surface.maxsites is None:
			raise ValueError(f"{surface.name}: MAXSITES is required for the coverage model of {species.name}.")
		for point in species.coverage_model:        # Validate individual coverage points.
			if (not math.isfinite(point.coverage) or not 0.0 <= point.coverage <= 1.0):
				raise ValueError(f"{species.name}: invalid coverage {point.coverage}.")
			if not math.isfinite(point.energy0):
				raise ValueError(f"{species.name}: non-finite energy at {point.coverage} ML.")
			if not all(math.isfinite(freq) for freq in point.frequencies):
				raise ValueError(f"{species.name}: non-finite frequencies at {point.coverage} ML.")
		species.coverage_model.sort(key=lambda point: point.coverage)        # Sort by increasing coverage.
		# Detect duplicate coverage points.
		for previous, current in zip(species.coverage_model, species.coverage_model[1:],):
			if math.isclose(previous.coverage, current.coverage, rel_tol=0.0, abs_tol=1e-8,):
				raise ValueError(f"{species.name}: duplicate coverage point at {current.coverage} ML.")

def validate_composition_data(model: MKModel) -> None:
	"""Verify consistency between elemental compositions and identified fragments."""
	surfaces = {s.sites: s for s in model.species.values() if s.kind.lower() == "surface"}
	for species in model.species.values():
		kind = species.kind.lower()
		configurations = [(species, species.name)]
		configurations += [(p, f"{species.name}, coverage={p.coverage:g} ML") for p in species.coverage_model]
		for config, label in configurations:
			if not config.atom_composition or config.fragment_compositions is None:
				continue
			total = Counter(config.atom_composition)
			fragments = Counter()
			for fragment in config.fragment_compositions:
				fragments.update(fragment)
			if any(number > total[element] for element, number in fragments.items()):
				raise ValueError(f"{label}: fragment composition exceeds the total atomic composition.")
			if kind == "molecule":
				expected = total
			elif kind == "surface":
				expected = Counter()
			elif kind in {"adsorbate", "transitionstate", "ts"}:
				surface = surfaces.get(species.sites)
				if surface is None or not surface.atom_composition:
					continue
				expected = total.copy()
				expected.subtract(surface.atom_composition)
				if any(number < 0 for number in expected.values()):
					raise ValueError(f"{label}: atomic composition is incompatible with the reference surface.")
				expected = +expected
			else:
				continue
			if fragments != expected:
				raise ValueError(f"{label}: fragment composition {dict(fragments)} != expected {dict(expected)}.")

def read_input(filename: str) -> MKModel:
	model = MKModel()
	with open(filename) as fh:
		lines = [line.strip() for line in fh]
	i = 0
	while i < len(lines):
		line = strip_comment(lines[i])
		if not line:
			i += 1
			continue
		if line.startswith("TEMPERATURE"):
			_, value = split_keyword(line)
			model.conditions.temperature = parse_scan(value)
		elif line.startswith("TIME"):
			_, value = split_keyword(line)
			model.conditions.time = parse_scan(value)
		elif line.startswith("PH"):
			_, value = split_keyword(line)
			model.conditions.ph = parse_scan(value)
		elif line.startswith("POTENTIAL") or line.startswith("ELECTROCHEMICAL"):
			_, value = split_keyword(line)
			model.conditions.potential = parse_scan(value)
		elif line.startswith("TPR_RUN"):
			_, value = split_keyword(line)
			model.conditions.run_tpr = parse_bool(value)
		elif line.startswith("TPR_TEMPERATURE"):
			_, value = split_keyword(line)
			values = [float(x) for x in value.split()]
			if len(values) != 3:
				raise ValueError("TPR_TEMPERATURE expects: initial final step")
			model.conditions.tpr.temperature_initial = values[0]
			model.conditions.tpr.temperature_final = values[1]
			model.conditions.tpr.temperature_step = values[2]
		elif line.startswith("TPR_HEATING_RATE"):
			_, value = split_keyword(line)
			model.conditions.tpr.heating_rate = float(value)
		elif line.startswith("PROCESS"):
			process_id = len(model.processes) + 1
			process = parse_process(line, process_id)
			model.processes[str(process.id)] = process
		elif line.startswith("SYSTEM"):
			species, i = parse_system(lines, i)
			model.species[species.name] = species
			continue
		else:
			raise ValueError(f"Unknown top-level instruction: {line}")
		i += 1
	molecular_prop(model)
	validate_coverage_models(model)
	validate_composition_data(model)
	return model


# --- OTHERS
def run_stage(label, func, model):
	print(f"{label}...")
	start = time.time()
	result = func(model)
	print("   Writing...")
	return result, start

def timing(start):
	elapsed = time.time() - start
	if elapsed < 30:
		print(f"\t{elapsed:.3f} seconds")
	else:
		print(f"\t{elapsed/60:.3f} minutes")

def main():
	start_total = time.time()
	print("Reading input...")
	start = time.time()
	model = read_input(args.input)
	print(f"\t{time.time() - start:.3f} seconds")

	result, start = run_stage("Building partition functions", PartitionFunctions, model)
	#ThermodynamicsReporter(model, output_dir="./").write_and_plot()
	timing(start)
	result, start = run_stage("Building thermodynamics", Energy, model)
	#ThermodynamicsReporter(model, output_dir="./").write_and_plot()
	timing(start)
	start = time.time()
	ThermodynamicsReporter(model, output_dir="./").write_and_plot()
	timing(start)
	result, start = run_stage("Building rate constants", RConstants, model)
	timing(start)
	result, start = run_stage("Building rate equations", REquations, model)
	timing(start)
	result, start = run_stage("Building energy profile", Profile, model)
	timing(start)
	KineticsReporter(model, output_dir="./").write_and_plot()
	result, start = run_stage("Running microkinetics", Isothermal, model)
	ExperimentReporter(model, output_dir="./").write()
	timing(start)
	if model.conditions.run_tpr:
		result, start = run_stage("Running TPR/D", TPR, model)
		ExperimentReporter(model, output_dir="./").write()
		timing(start)
	else:
		print("Skipping TPR/D.")
	result, start = run_stage("Diagnosis", Diagnostics, model)
	DiagnosticsReporter(model, output_dir="./").write_and_plot()
	timing(start)


	# PRINT GUIDELINES / plots meanings Alberto



	total = time.time() - start_total
	if total < 60:
		print(f"\nFinished in {total:.3f} seconds")
	else:
		print(f"\nFinished in {total/60:.3f} minutes")

if __name__ == "__main__":
	parser = argparse.ArgumentParser()
	parser.add_argument("input")
	args = parser.parse_args()
	main()