"""
Object-based diagnostics and reporting for the refactored microkinetic workflow.

Designed for Main_refactored.py, where stages are called as Routine(model).

This module has two responsibilities:
	1. Analyse in-memory isothermal and TPR/TPD results stored in model.experiments.
	2. Build printable/exportable tables for the model state, thermodynamics,
	   kinetics, rate equations, profiles and experiment results.

No files are written and nothing is printed unless the user explicitly calls
`DiagnosticsPrinter.write_all(...)` or `DiagnosticsPrinter.print_all(...)`.
"""

from __future__ import annotations

from dataclasses import dataclass, field, fields, is_dataclass
from pathlib import Path
from typing import Any, Iterable

import csv
import math

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from scipy.signal import find_peaks

from Symbols_def import temp, constants, kb, JtoeV



@dataclass(slots=True)
class TableResult:
	"""Simple in-memory table."""
	headers: list[str]
	rows: list[list[Any]] = field(default_factory=list)
	metadata: dict[str, Any] = field(default_factory=dict)

@dataclass(slots=True)
class ReactionPathwayResult:
	"""Flux-weighted reaction-pathway edges for one temperature."""
	temperature: float
	edges: list[tuple[str, str, float]] = field(default_factory=list)
	metadata: dict[str, Any] = field(default_factory=dict)

@dataclass(slots=True)
class IRSpectrumResult:
	"""Calculated IR intensity map for a selected phase and temperature."""
	phase: str
	temperature: float
	wavenumbers: np.ndarray
	times: np.ndarray
	intensities: np.ndarray
	species: list[str] = field(default_factory=list)
	metadata: dict[str, Any] = field(default_factory=dict)

@dataclass(slots=True)
class TPRPeakResult:
	"""Peak summary for a TPR/TPD spectrum."""
	source_gas: str
	signal_gas: str
	heating_rate: float
	peak_temperature: float
	peak_rate: float
	area: float
	metadata: dict[str, Any] = field(default_factory=dict)

@dataclass(slots=True)
class DiagnosticResults:
	"""Main diagnostics container attached to model.diagnostics."""
	steady_state_net_rates: TableResult | None = None
	average_net_rates: TableResult | None = None
	apparent_activation_energy: TableResult | None = None
	apparent_activation_energies: dict[str, TableResult] = (field(default_factory=dict))
	equilibrium_control: TableResult | None = None
	drc_assessment: TableResult | None = None
	degree_of_rate_control: dict[str, TableResult] = field(default_factory=dict)
	degree_of_selectivity_control: dict[str, TableResult] = field(default_factory=dict)
	reaction_pathways: list[ReactionPathwayResult] = field(default_factory=list)
	ir_spectra: list[IRSpectrumResult] = field(default_factory=list)
	tpr_peaks: list[TPRPeakResult] = field(default_factory=list)
	model_tables: dict[str, TableResult] = field(default_factory=dict)
	errors: list[str] = field(default_factory=list)
	# Store the actual steady-state concentrations at each temperature.
	steady_states: dict[float, dict[str, float]] = field(default_factory=dict)


# --- GENERIC
def ensure_diagnostics_results(model) -> DiagnosticResults:
	if not hasattr(model, "diagnostics") or model.diagnostics is None:
		model.diagnostics = DiagnosticResults()
	return model.diagnostics

def kind(species) -> str:
	return str(getattr(species, "kind", "")).lower()

def is_molecule(species) -> bool:
	return kind(species) == "molecule"


def is_surface(species) -> bool:
	return kind(species) == "surface"

def is_adsorbate(species) -> bool:
	return kind(species) in {"adsorbate", "transitionstate", "ts"}

def species_symbol(name: str) -> sp.Symbol:
	return sp.Symbol(name)

def nsites(model, name: str) -> float:
	value = getattr(model.species[name], "nsites", None)
	return float(value) if value is not None else 1.0

def safe_str(value: Any) -> str:
	if isinstance(value, np.ndarray):
		return np.array2string(value, precision=6, threshold=20)
	if isinstance(value, (list, tuple)):
		return "[" + ", ".join(safe_str(v) for v in value) + "]"
	if isinstance(value, float):
		return f"{value:.8g}"
	return str(value)

def numeric_expr(expr, temperature: float) -> float:
	expr = sp.sympify(expr).subs(constants)
	func = sp.lambdify(temp, expr, ("numpy", "sympy"))
	return float(func(temperature))

def get_kinetics_results(model):
	if hasattr(model, "kinetics") and model.kinetics is not None:
		return model.kinetics
	try:
		from Kinetics import get_rate_constants  # type: ignore
	except Exception:
		return None
	return get_rate_constants(model)

def get_rate_equations(model):
	if hasattr(model, "equations") and model.equations is not None:
		equations = model.equations
		if isinstance(equations, tuple) and len(equations) == 4:
			return equations
		if all(hasattr(equations, attr) for attr in ("isothermal", "equation_factors", "tpd", "tpd_factors")):
			return (equations.isothermal, equations.equation_factors, equations.tpd, equations.tpd_factors,)
	try:
		from Kinetics import get_rate_equations as _get_rate_equations  # type: ignore
	except Exception:
		return None
	return _get_rate_equations(model)

def get_profile_data(model):
	if hasattr(model, "profile") and model.profile is not None:
		return model.profile
	try:
		from Kinetics import get_profile_data as _get_profile_data  # type: ignore
	except Exception:
		return None
	return _get_profile_data(model)

def dynamic_species_from_processes(model) -> list[str]:
	seen: list[str] = []
	for process in model.processes.values():
		for item in [*process.reactants, *process.products]:
			if item.species not in seen and not is_surface(model.species[item.species]):
				seen.append(item.species)
	return sorted(seen)

def surfaces_from_processes(model) -> list[str]:
	names: set[str] = set()
	for process in model.processes.values():
		for item in [*process.reactants, *process.products]:
			if is_surface(model.species[item.species]):
				names.add(item.species)
	return sorted(names)

def adsorbates_by_surface(model, dynamic_species: list[str], surfaces: list[str]) -> dict[str, list[int]]:
	result: dict[str, list[int]] = {}
	for surface_name in surfaces:
		site = getattr(model.species[surface_name], "sites", None)
		result[surface_name] = [i for i, name in enumerate(dynamic_species) if is_adsorbate(model.species[name])
								and getattr(model.species[name], "sites", None) == site]
	return result

def build_surface_expressions(model, dynamic_species: list[str], surfaces: list[str], ads_by_surface: dict[str, list[int]]):
	expressions: dict[sp.Symbol, sp.Expr] = {}
	for surface_name in surfaces:
		coverage = sp.Float(1.0)
		for idx in ads_by_surface[surface_name]:
			ads_name = dynamic_species[idx]
			coverage -= species_symbol(ads_name) * nsites(model, ads_name)
		expressions[species_symbol(surface_name)] = coverage
	return expressions

def clip_concentrations(model, dynamic_species: list[str], surfaces: list[str], ads_by_surface: dict[str, list[int]],
						gas_indices: list[int], y: np.ndarray):
	y = np.asarray(y, dtype=float).copy()
	y =  np.nan_to_num(y, nan=0.0, neginf=0.0, posinf=1.0e30,)
	for surface_name in surfaces:
		indices = [idx for idx in ads_by_surface[surface_name] if nsites(model, dynamic_species[idx]) > 0.0]
		total = sum(y[idx] * nsites(model, dynamic_species[idx]) for idx in indices)
		if total > 1.0:
			for idx in indices:
				y[idx] /= total
	for idx in gas_indices:
		y[idx] = max(y[idx], 0.0)
	return y


# --- DIAGNOSTICS
class Diagnostics:
	"""
	Analyse stored results from Isothermal and TPR.
	The class stores all derived quantities in `model.diagnostics` and returns the same container in `self.results`.
	"""
	def __init__(self, model, *, analyse_isothermal=True, analyse_tpr=None,):
		self.model = model
		self.results = ensure_diagnostics_results(model)
		if analyse_tpr is None:
			conditions = getattr(model, "conditions", None)
			analyse_tpr = bool(getattr(conditions, "run_tpr", False))
		if analyse_isothermal:
			self._safe(self.analyse_isothermal)
		if analyse_tpr:
			self._safe(self.analyse_tpr)
		else:
			self.results.tpr_peaks = []

	def _safe(self, func, *args, **kwargs):
		try:
			return func(*args, **kwargs)
		except Exception as err:
			message = f"{func.__name__}: {err}"
			self.results.errors.append(message)
			print(f"WARNING: {message}", flush=True,)
			return None

	# --- Isothermal analysis
	def analyse_isothermal(self):
		experiments = getattr(self.model, "experiments", None)
		result = getattr(experiments, "isothermal", None)
		if result is None:
			return None
		equations = get_rate_equations(self.model)
		if equations is None:
			raise ValueError("Rate equations are unavailable. Run REquations(model) before Diagnostics(model).")
		context = self.build_context(result)
		if not context["temperatures"]:
			self.results.errors.append("No successful isothermal temperatures.")
			return self.results
		self._safe(self.ir_evolution, context)	# IR calculations do not require steady-state kinetics.
		functions, derivatives = self.get_functions(context)
		rate_tables = self._safe(self.rates, context, functions,)
		if rate_tables is not None:
			(self.results.steady_state_net_rates, self.results.average_net_rates,) = rate_tables
		self.results.apparent_activation_energy = self._safe(self.apparent_activation_energy, context, functions,)
		self.results.equilibrium_control = self._safe(self.equilibrium_control,	context, functions,	derivatives,)
		self.results.drc_assessment = self._safe(self.assess_drc_validity, context, functions, derivatives,)
		self._safe(self.kinetic_control, context, functions, derivatives,)
		self._safe(self.reaction_pathways, context,	functions,)
		return self.results

	def build_context(self, isothermal_result):
		headers = list(isothermal_result.headers)
		values = np.asarray(isothermal_result.values, dtype=float)
		dynamic_species = list(isothermal_result.species)
		surfaces = list(isothermal_result.surfaces)
		gas_indices = list(isothermal_result.metadata.get("gas_indices", []))
		ads_by_surface = dict(isothermal_result.metadata.get("adsorbates_by_surface", {}))
		if not dynamic_species:
			dynamic_species = dynamic_species_from_processes(self.model)
		if not surfaces:
			surfaces = surfaces_from_processes(self.model)
		if not ads_by_surface:
			ads_by_surface = adsorbates_by_surface(self.model, dynamic_species, surfaces)
		if not gas_indices:
			gas_indices = [i for i, name in enumerate(dynamic_species) if is_molecule(self.model.species[name])]
		temp_idx = headers.index("Temperature")
		time_idx = headers.index("time") if "time" in headers else headers.index("Time")
		species_indices = [headers.index(name) for name in dynamic_species]
		temperatures = sorted(float(x) for x in np.unique(values[:, temp_idx]))
		times = sorted(float(x) for x in np.unique(values[:, time_idx]))
		concentration_by_temperature: dict[float, dict[float, np.ndarray]] = {temp_num: {} for temp_num in
																			  temperatures}
		for row in values:
			temp_num = float(row[temp_idx])
			time_value = float(row[time_idx])
			concentration_by_temperature[temp_num][time_value] = np.asarray(row[species_indices], dtype=float)

		from Experiments import (build_surface_expressions as experiment_surface_expressions)
		surface_expr = experiment_surface_expressions(self.model, dynamic_species, surfaces, ads_by_surface, smooth=True,)
		ads_indices = [i for i in range(len(dynamic_species)) if i not in gas_indices]
		return {"headers": headers, "values": values, "dynamic_species": dynamic_species, "surfaces": surfaces,
				"gas_indices": gas_indices, "ads_indices": ads_indices, "adsorbates_by_surface": ads_by_surface,
				"temperatures": temperatures, "times": times, "concentrations": concentration_by_temperature,
				"surface_expr": surface_expr,"steady_state_cache": {},}

	def get_functions(self, context):
		equations = get_rate_equations(self.model)
		if equations is None:
			raise ValueError("Rate equations are unavailable.")
		_, equation_factors, _, _ = equations
		species_names = context["dynamic_species"]
		species_syms = {name: species_symbol(name) for name in species_names}
		process_ids = list(self.model.processes.keys())
		process_index = {pid: i for i, pid in enumerate(process_ids)}
		k_syms = {pid: sp.Symbol(f"k_{pid}") for pid in process_ids}
		k_sym_list = [k_syms[pid] for pid in process_ids]
		concentration_vec = sp.Matrix([species_syms[name] for name in species_names])
		all_variables = (temp, *concentration_vec, *k_sym_list)

		if len(process_ids) % 2 != 0:
			raise ValueError("Diagnostics requires consecutive forward and backward elementary process pairs.")
		step_pairs = [(process_ids[i], process_ids[i + 1]) for i in range(0, len(process_ids) - 1, 2)]
		step_labels = [f"$r_{{{a}}} - r_{{{b}}}$" for a, b in step_pairs]
		rate_exprs: dict[str, sp.Expr] = {}
		for pid, process in self.model.processes.items():
			expr = k_syms[pid]
			for item in process.reactants:
				sym = species_syms.get(item.species)
				if sym is not None:
					expr *= sym ** item.coefficient
				else:
					expr *= context["surface_expr"][species_symbol(item.species)] ** item.coefficient
			rate_exprs[pid] = expr

		f_list = []
		for name in species_names:
			expr = sp.Integer(0)
			factors = equation_factors.get(name, [])
			for pid in process_ids:
				j = process_index[pid]
				factor = factors[j] if j < len(factors) else 0.0
				expr += factor * rate_exprs[pid]
			f_list.append(expr)
		f_vec = sp.Matrix(f_list)
		f_func = sp.lambdify(all_variables, f_vec, "numpy")
		# All participating gaseous species are candidates. Actual products are identified from their net rates.
		products = [species_names[i] for i in context["gas_indices"]]
		# Stoichiometric matrix of forward elementary steps.
		stoich_matrix = sp.Matrix([[sp.nsimplify(equation_factors[name][process_index[forward]])
		                            for forward, backward in step_pairs] for name in species_names])
		for forward, backward in step_pairs:		# Verify the forward/backward pairing.
			for name in species_names:
				nu_f = equation_factors[name][process_index[forward]]
				nu_b = equation_factors[name][process_index[backward]]
				if not np.isclose(nu_f + nu_b, 0.0,	rtol=0.0, atol=1.0e-12,):
					raise ValueError(f"Processes {forward} and {backward} are not reversible for {name}.")
		columns = list(range(len(step_pairs)))	# Separate gas and adsorbate stoichiometry.
		gas_matrix = stoich_matrix.extract(context["gas_indices"], columns,)
		ads_matrix = stoich_matrix.extract(context["ads_indices"], columns,)
		stoichi_pairs = np.asarray(gas_matrix.tolist(), dtype=float,).reshape(len(products), len(step_pairs))
		overall_vectors = []	# Eliminate accumulation of surface intermediates.
		for vector in ads_matrix.nullspace():
			reaction = gas_matrix * vector
			if any(value != 0 for value in reaction):
				overall_vectors.append(reaction)
		if overall_vectors:	# Retain linearly independent overall reactions
			overall_matrix = sp.Matrix.hstack(*overall_vectors)
			basis_vectors = overall_matrix.columnspace()
			normalised_basis = []
			for vector in basis_vectors:
				# Convert rational coefficients to primitive integer stoichiometry.
				denominators = [int(value.as_numer_denom()[1]) for value in vector]
				denominator = math.lcm(*denominators)
				integers = [int(value * denominator) for value in vector]
				divisor = math.gcd(*map(abs, integers))
				normalised_basis.append([value / divisor for value in integers])
			overall_basis = np.asarray(normalised_basis, dtype=float,).T
			overall_rank = len(basis_vectors)
		else:
			overall_basis = np.empty((len(products), 0), dtype=float,)
			overall_rank = 0
		print(f"  Independent overall chemical reactions = {overall_rank}",	flush=True,)

		kinetics = get_kinetics_results(self.model)
		if kinetics is None:
			raise ValueError("Kinetic results are unavailable. Run RConstants(model) before Diagnostics(model).")
		k_args = (temp, *concentration_vec)
		k_func = {}
		k_exprs = []
		for pid in process_ids:
			kin = kinetics.by_process[pid]
			expr = sp.sympify(kin.krate0).subs(constants)
			unresolved = expr.free_symbols.difference(k_args)
			if unresolved:
				names = ", ".join(sorted(str(symbol) for symbol in unresolved))
				raise ValueError(f"Process {pid}: unresolved symbols in krate0: {names}")
			k_exprs.append(expr)
			k_func[pid] = sp.lambdify(k_args, expr, "numpy", cse=True)
		r_forward_exprs = []
		r_backward_exprs = []
		for forward, backward in step_pairs:
			r_forward_exprs.append(rate_exprs[forward])
			r_backward_exprs.append(rate_exprs[backward])
		r_forward_vec = sp.Matrix(r_forward_exprs)
		r_backward_vec = sp.Matrix(r_backward_exprs)
		r_forward_func = sp.lambdify(all_variables, r_forward_vec, "numpy")
		r_backward_func = sp.lambdify(all_variables, r_backward_vec, "numpy")

		#beta_vec = sp.Matrix([r_backward_exprs[i] / (r_forward_exprs[i] + sp.Float("1e-300"))
		#					  for i in range(len(step_pairs))])
		#r_net_vec = sp.Matrix([r_forward_exprs[i] * (1 - beta_vec[i]) for i in range(len(step_pairs))])
		r_net_vec = sp.Matrix([r_forward_exprs[i] - r_backward_exprs[i] for i in range(len(step_pairs))])

		j_sym = f_vec.jacobian(concentration_vec)
		df_dk_sym = f_vec.jacobian(k_sym_list)
		dr_net_dk_sym = r_net_vec.jacobian(k_sym_list)
		dr_net_dtheta_sym = r_net_vec.jacobian(concentration_vec)
		dr_forward_dk_sym = r_forward_vec.jacobian(k_sym_list)
		dr_forward_dtheta_sym = r_forward_vec.jacobian(concentration_vec)
		dk_dstate = sp.Matrix(k_exprs).jacobian(concentration_vec)
		j_sym += df_dk_sym * dk_dstate
		dr_net_dtheta_sym += dr_net_dk_sym * dk_dstate
		dr_forward_dtheta_sym += dr_forward_dk_sym * dk_dstate
		derivatives = {"jacobian": sp.lambdify(all_variables, j_sym, "numpy"),
					   "df_dk": sp.lambdify(all_variables, df_dk_sym, "numpy"),
					   "dr_net_dk": sp.lambdify(all_variables, dr_net_dk_sym, "numpy"),
					   "dr_net_dtheta": sp.lambdify(all_variables, dr_net_dtheta_sym, "numpy"),
					   "dr_forward_dk": sp.lambdify(all_variables, dr_forward_dk_sym, "numpy"),
					   "dr_forward_dtheta": sp.lambdify(all_variables, dr_forward_dtheta_sym, "numpy"),}
		functions = {"process_ids": process_ids, "process_index": process_index, "k_func": k_func, "f_vec": f_vec,
					 "f_func": f_func, "rate_exprs": rate_exprs, "r_forward_func": r_forward_func,
					 "r_backward_func": r_backward_func, "step_pairs": step_pairs, "step_labels": step_labels,
					 "products": products, "stoichi_pairs": stoichi_pairs, "overall_basis": overall_basis,
					 "overall_rank": overall_rank, "jacobian": derivatives["jacobian"], "all_variables": all_variables,}
		return functions, derivatives

	def k_values(self, temperature_value: float, concentration, functions) -> np.ndarray:
		"""Evaluate and validate the elementary rate constants at the current surface state."""
		args = (temperature_value, *concentration)
		process_ids = functions["process_ids"]
		values = np.asarray([functions["k_func"][pid](*args) for pid in process_ids], dtype=float,)
		# Individual elementary rate constants must be finite and non-negative.
		invalid = (~np.isfinite(values)) | (values < 0.0)
		if np.any(invalid):
			i = int(np.flatnonzero(invalid)[0])
			raise FloatingPointError(f"Process {process_ids[i]}: invalid rate constant "
									 f"k={values[i]:.12e} at T={temperature_value:g} K. "
									 f"Concentrations={concentration}")
		return values

	def rates_at(self, temperature_value: float, concentration: np.ndarray, functions):
		k_values = self.k_values(temperature_value, concentration, functions)
		all_values = (temperature_value, *concentration, *k_values)
		r_forward = np.asarray(functions["r_forward_func"](*all_values), dtype=float).flatten()
		r_backward = np.asarray(functions["r_backward_func"](*all_values), dtype=float).flatten()
		r_net = r_forward - r_backward
		return r_forward, r_backward, r_net, k_values, all_values

	def rates(self, context, functions):
		headers = ["Temperature", *functions["step_labels"]]
		ss_table = TableResult(headers=headers)
		avg_table = TableResult(headers=headers)
		if not context["temperatures"]:
			return ss_table, avg_table
		temperatures = sorted(set([context["temperatures"][0], context["temperatures"][-1],]))
		integrate = getattr(np, "trapezoid", None)
		if integrate is None:
			integrate = np.trapz
		for T in temperatures:
			states = context["concentrations"][T]
			times = sorted(states)
			if len(times) >= 2:	# Average rates from the transient experiment.
				dt = times[-1] - times[0]
				if dt > 0.0:
					r_net_t = []
					for time_value in times:
						_, _, r_net, _, _ = self.rates_at(T, states[time_value], functions,)
						r_net_t.append(r_net)
					r_net_t = np.asarray(r_net_t, dtype=float)
					avg = integrate(r_net_t, times, axis=0) / dt
					avg_table.rows.append([T, *avg.tolist()])
			# Rates at fixed-pressure surface steady state.
			for _, steady_state in self.iter_steady_states(context, functions, temperatures=[T],):
				concentration, _, _ = steady_state
				_, _, ss, _, _ = self.rates_at(T, concentration, functions,)
				ss_table.rows.append([T, *ss.tolist()])
		return ss_table, avg_table

	def steady_state_point(self, temp_num, context,	functions, steady_state_rtol=1.0e-4,):
		names = context["dynamic_species"]
		gas = context["gas_indices"]
		ads = context["ads_indices"]
		if not gas or not ads:
			raise ValueError("Gas and adsorbed species are required.")
		states = context["concentrations"][temp_num]
		state = np.asarray(states[max(states)],	dtype=float,).copy()
		pressures = np.asarray([float(self.model.species[names[i]].pressure0) for i in gas])		# Fix gas partial pressures.
		if (not np.all(np.isfinite(pressures)) or np.any(pressures < 0.0)):
			raise ValueError("Invalid fixed pressures.")
		state[gas] = pressures
		x0 = np.maximum(state[ads], 0.0)		# Use final transient coverages as an initial guess.
		if not np.all(np.isfinite(x0)):
			raise ValueError("Invalid initial surface state.")

		def evaluate_state(x):
			concentration = state.copy()
			concentration[ads] = x
			k_values = self.k_values(temp_num, concentration, functions,)
			all_values = (temp_num,	*concentration,	*k_values,)
			rhs = np.asarray(functions["f_func"](*all_values), dtype=float,).ravel()
			if not np.all(np.isfinite(rhs)):
				raise FloatingPointError("Non-finite steady-state derivatives.")
			return concentration, k_values, rhs

		def occupied_fraction(concentration, indices):
			return sum(nsites(self.model, names[i])	* concentration[i] for i in indices)

		def valid_state(concentration, rhs):
			surface_error = np.max(np.abs(rhs[ads]))
			gas_rate_scale = max(np.max(np.abs(rhs[gas])), 1.0e-30,)
			capacity_ok = all(occupied_fraction(concentration, indices)	<= 1.0 + 1.0e-8
			                  for indices in (context["adsorbates_by_surface"].values()))
			return (capacity_ok	and np.all(concentration[ads] >= 0.0)
			        and surface_error <= steady_state_rtol * gas_rate_scale)

		concentration, k_values, rhs = evaluate_state(x0)
		scale = max(np.max(np.abs(rhs)), 1.0e-30,)
		# Avoid unnecessary optimisation if the initial state already satisfies steady state.
		if not valid_state(concentration, rhs):

			def residual(x):
				concentration, _, rhs = evaluate_state(x)
				values = list(rhs[ads] / scale)
				for indices in (context["adsorbates_by_surface"].values()):	# Penalise violation of surface capacity.
					occupied = occupied_fraction(concentration, indices)
					values.append(100.0 * max(occupied - 1.0, 0.0))
				return np.asarray(values, dtype=float)

			solution = least_squares(residual, x0, bounds=(0.0, np.inf), xtol=1.0e-10, ftol=1.0e-10,
			                         gtol=1.0e-10, max_nfev=20000,)
			concentration, k_values, rhs = evaluate_state(solution.x)
			if not valid_state(concentration, rhs):

				def fixed_pressure_jac(time_value, x):
					c, k, _ = evaluate_state(x)
					jac = np.asarray(functions["jacobian"](temp_num, *c, *k), dtype=float,)
					return jac[np.ix_(ads, ads)]

				x = x0.copy()
				for duration in (1e-7, 1e-4, 0.1, 10.0):
					calls = 0
					def fixed_pressure_rhs(time_value, x):
						nonlocal calls
						calls += 1
						# Allow additional RHS evaluations for stiff surface relaxation.
						if calls > 150000:
							raise RuntimeError("Fixed-pressure relaxation exceeded RHS evaluation limit.")
						return evaluate_state(x)[2][ads]
					try:
						relax = solve_ivp(fixed_pressure_rhs, (0.0, duration), x, method="BDF",	jac=fixed_pressure_jac,
						                  rtol=1e-8, atol=1e-12,)
					except (RuntimeError, ValueError, FloatingPointError, OverflowError,):
						break
					if not relax.success:
						break
					x = np.maximum(relax.y[:, -1], 0.0)
					concentration, k_values, rhs = evaluate_state(x)
					if valid_state(concentration, rhs):
						break
				if not valid_state(concentration, rhs):
					raise RuntimeError(f"Steady state not converged at T={temp_num:g} K. "
					                   f"Surface residual={np.max(np.abs(rhs[ads])):.3e}")
		return (concentration, k_values, (temp_num, *concentration, *k_values),)

	def iter_steady_states(self, context, functions, temperatures=None,):
		if not context["temperatures"]:
			return
		if temperatures is None:
			temperatures = sorted(set([context["temperatures"][0], context["temperatures"][-1],]))
		cache = context.setdefault("steady_state_cache", {})
		for temp_num in temperatures:
			if temp_num not in cache:
				try:
					cache[temp_num] = self.steady_state_point(temp_num,	context, functions,)
				except (ValueError,	RuntimeError, FloatingPointError, OverflowError, np.linalg.LinAlgError,) as err:
					cache[temp_num] = None
					message = (f"Steady state at T={temp_num:g} K: {err}")
					self.results.errors.append(message)
					print(f"WARNING: {message}", flush=True,)
			if cache[temp_num] is not None:
				# Retain the unperturbed steady-state concentrations used in the diagnostics.
				concentration = cache[temp_num][0]
				self.results.steady_states[float(temp_num)] = dict(
					zip(context["dynamic_species"], map(float, concentration)))
				yield temp_num, cache[temp_num]

	def apparent_activation_energy(self, context, functions, temperature_range=None, eps=1.0e-30,):
		temperatures = [T for T in context["temperatures"] if temperature_range is None
		                or temperature_range[0] <= T <= temperature_range[1]]
		gas_names = functions["products"]
		basis = functions["overall_basis"]
		rank = functions["overall_rank"]
		self.results.apparent_activation_energies = {}
		if rank == 0:
			return None
		observables = (["Overall"] if rank == 1 else gas_names)
		rate_data = {name: [] for name in observables}
		for T, steady_state in self.iter_steady_states(context, functions,	temperatures=temperatures,):
			_, _, all_values = steady_state
			r_forward = np.asarray(functions["r_forward_func"](*all_values), dtype=float,).ravel()
			r_backward = np.asarray(functions["r_backward_func"](*all_values),dtype=float,).ravel()
			gas_rates = (functions["stoichi_pairs"]	@ (r_forward - r_backward))

			# Verify that the gas rates belong to the overall stoichiometric reaction space.
			coefficients = np.linalg.lstsq(	basis, gas_rates, rcond=None)[0]
			reconstructed = basis @ coefficients
			error = np.max(np.abs(gas_rates - reconstructed))
			scale = max(np.max(np.abs(gas_rates)), eps)
			if error > 1.0e-4 * scale:
				continue
			if rank == 1:
				rate_data["Overall"].append((T, float(coefficients[0])))
			else:
				for name, rate in zip(gas_names, gas_rates):
					rate_data[name].append((T, float(rate)))

		tables = {}
		for name, entries in rate_data.items():
			if len(entries) < 3:
				continue
			data = np.asarray(entries, dtype=float)
			signed_rates = data[:, 1]
			# Do not fit opposite reaction directions within the same Arrhenius regression.
			if (np.any(signed_rates > eps) and np.any(signed_rates < -eps)):
				self.results.errors.append(f"Apparent Ea: {name} changes reaction direction.")
				continue
			if name == "Overall":
				mask = np.abs(signed_rates) > eps
			else:
				mask = signed_rates > eps
			data = data[mask]
			if len(data) < 3:
				continue
			T = data[:, 0]
			rates = np.abs(data[:, 1])
			inverse_T = 1000.0 / T
			ln_rate = np.log(rates)
			slope, intercept = np.polyfit(inverse_T, ln_rate, 1)
			predicted = slope * inverse_T + intercept
			kb_ev = float((kb * JtoeV).subs(constants))
			Ea = -1000.0 * kb_ev * slope
			ss_res = np.sum((ln_rate - predicted) ** 2)
			ss_tot = np.sum((ln_rate - np.mean(ln_rate)) ** 2)
			R2 = (1.0 - ss_res / ss_tot	if ss_tot > 0.0 else np.nan)
			tables[name] = TableResult(headers=["Temperature(K)", "Rate", "1000/T", "ln(rate)",	"ln(rate)_fit",],
			                           rows=np.column_stack([T,	rates, inverse_T, ln_rate, predicted,]).tolist(),
			                           metadata={"observable": name, "Ea_eV": float(Ea), "Ea_kJmol": float(Ea * 96.485332),
			                                     "slope": float(slope),	"intercept": float(intercept), "R2": float(R2),
			                                     "Tmin": float(T.min()), "Tmax": float(T.max()),
			                                     "reaction_direction": int(np.sign(data[0, 1])),
			                                     "gas_pressures": {gas: float(self.model.species[gas].pressure0)
			                                                       for gas in gas_names},
			                                     "stoichiometry": (dict(zip(gas_names, basis[:, 0].tolist(),))
			                                                       if rank == 1 else {}),
			                                     "rejected_temperatures": [float(value)	for value in temperatures
			                                                               if value not in T],},)
			print(f"  Apparent Ea ({name}) = {Ea:.4f} eV ({Ea * 96.485332:.2f} kJ/mol), R2 = {R2:.5f}", flush=True,)
		self.results.apparent_activation_energies = tables
		return tables.get("Overall")

	def equilibrium_control(self, context, functions, derivatives, eps: float = 1e-30):
		""" It answers: the overall rate change upon a shift of the equilibrium of step i:
			Compute Degree of Equilibrium Control (DEC)
				 DEC_i = DRC_forward_i − DRC_backward_i
			DEC ≈ 0    | step not controlling equilibrium
			DEC >> 0   | pushing equilibrium forward increases rate
			DEC << 0   | pushing backward increases rate
			DEC dominant | thermodynamic bottleneck	"""
		headers = ["Temperature", *functions["step_labels"]]
		table = TableResult(headers=headers, metadata={"observable": "Total product formation",
		                                               "pressure": "Fixed partial pressures",},)
		for temp_num, steady_state in self.iter_steady_states(context, functions):
			try:
				r_vec, sensitivity = (self.product_rate_sensitivities(context, functions, derivatives, steady_state,))
			except (np.linalg.LinAlgError, ValueError, FloatingPointError,):
				continue
			mask = (np.isfinite(r_vec) & (r_vec > eps) & np.all(np.isfinite(sensitivity), axis=1))
			if not np.any(mask):
				continue
			total_rate = np.sum(r_vec[mask])
			total_sensitivity = (np.sum(sensitivity[mask], axis=0) / total_rate)
			dec = []
			for forward, backward in functions["step_pairs"]:
				f = functions["process_index"][forward]
				b = functions["process_index"][backward]
				dec.append(total_sensitivity[f]	- total_sensitivity[b])
			table.rows.append([temp_num, *dec])
		return table

	def assess_drc_validity(self, context, functions, derivatives, *, eq_threshold=1e-3, flux_threshold=1e-6,
							rc_threshold=0.1, eps=1e-30) -> TableResult:
		"""	(1) classifies steps
			(2) evaluates whether the DRC is meaningful
			(3) identifies rate-controlling steps
		for DRC, should be in steady-state but NOT in thermodynamic equilibrium		"""
		table = TableResult(headers=["Temperature", "Step", "Classification", "FluxImportance",
									 "DistanceFromEquilibrium", "GlobalDistance", "DRCRecommended"])
		for temp_num, steady_state in self.iter_steady_states(context, functions):
			concentration, k_values, all_values = steady_state
			r_forward = np.asarray(functions["r_forward_func"](*all_values), dtype=float).flatten()
			r_backward = np.asarray(functions["r_backward_func"](*all_values), dtype=float).flatten()
			r_net = r_forward - r_backward
			distance_eq = np.abs(r_net) / (np.abs(r_forward) + eps)
			flux_importance = np.abs(r_net) / (np.sum(np.abs(r_net)) + eps)
			global_distance = float(np.sum(np.abs(r_net)) / (np.sum(np.abs(r_forward)) + eps))
			labels = []
			for i, label in enumerate(functions["step_labels"]):
				if flux_importance[i] < flux_threshold:
					classification = "dormant"
				elif distance_eq[i] < eq_threshold:
					classification = "quasi_equilibrated"
				elif flux_importance[i] > rc_threshold:
					classification = "rate_controlling"
				else:
					classification = "intermediate"
				labels.append(classification)
			recommended = not (global_distance < 1e-6 or labels.count("rate_controlling") == 0)
			for i, label in enumerate(functions["step_labels"]):
				table.rows.append([temp_num, label, labels[i], float(flux_importance[i]), float(distance_eq[i]),
								   global_distance, recommended])
		return table

	def product_rate_sensitivities(self, context, functions, derivatives, steady_state,):
		_, k_values, all_values = steady_state
		r_forward = np.asarray(functions["r_forward_func"](*all_values), dtype=float,).ravel()
		r_backward = np.asarray(functions["r_backward_func"](*all_values), dtype=float,).ravel()
		r_net = r_forward - r_backward
		S = functions["stoichi_pairs"]
		r_vec = S @ r_net		# Net gas formation and consumption rates.
		jacobian = np.asarray(derivatives["jacobian"](*all_values),	dtype=float,)
		df_dk = np.asarray(derivatives["df_dk"](*all_values), dtype=float,)
		ads = context["ads_indices"]
		jac_ads = jacobian[np.ix_(ads, ads)]
		df_ads_dlnk = (df_dk[ads, :] * k_values[None, :])		# Derivative with respect to ln(k).
		dtheta_dlnk = -np.linalg.solve(jac_ads,df_ads_dlnk,)		# Gas partial pressures remain fixed.
		dr_net_dk = np.asarray(derivatives["dr_net_dk"](*all_values), dtype=float,)
		dr_net_dtheta = np.asarray(derivatives["dr_net_dtheta"](*all_values), dtype=float,)[:, ads]
		dr_total = S @ (dr_net_dk * k_values[None, :] + dr_net_dtheta @ dtheta_dlnk)
		return r_vec, dr_total

	def kinetic_control(self, context, functions, derivatives, eps=1.0e-30,):
		products = functions["products"]
		headers = ["Temperature", *functions["step_labels"]]
		drc_data = {}
		dsc_data = {}

		for temp_num, steady_state in self.iter_steady_states(context, functions):
			try:
				r_vec, dr_total = (self.product_rate_sensitivities(context,	functions, derivatives,	steady_state,))
			except (np.linalg.LinAlgError, ValueError, FloatingPointError,) as err:
				print(f"WARNING: DRC failed at T={temp_num:g} K: {err}", flush=True,)
				continue
			mask = (np.isfinite(r_vec) & (r_vec > eps) & np.all(np.isfinite(dr_total), axis=1))		# Only consider net-produced gaseous species.
			if not np.any(mask):
				continue
			selected_products = [name for name, valid in zip(products, mask) if valid]
			rates = r_vec[mask]
			sensitivity = dr_total[mask, :]
			drc_process = sensitivity / rates[:, None]	# Degree of rate control.
			total_rate = np.sum(rates)		# Degree of selectivity control.
			dsc_process = (drc_process - np.sum(sensitivity, axis=0)[None, :] / total_rate)
			n_steps = len(functions["step_pairs"])		# Combine forward and backward sensitivities.
			drc = np.zeros((len(selected_products), n_steps))
			dsc = np.zeros_like(drc)
			for j, (forward, backward) in enumerate(functions["step_pairs"]):
				f = functions["process_index"][forward]
				b = functions["process_index"][backward]
				drc[:, j] = (drc_process[:, f] + drc_process[:, b])
				dsc[:, j] = (dsc_process[:, f] + dsc_process[:, b])
			for i, product in enumerate(selected_products):
				if product not in drc_data:
					drc_data[product] = TableResult(headers=headers)
				if product not in dsc_data:
					dsc_data[product] = TableResult(headers=headers)
				drc_data[product].rows.append([temp_num, *drc[i].tolist()])
				dsc_data[product].rows.append([temp_num, *dsc[i].tolist()])
		self.results.degree_of_rate_control = drc_data
		self.results.degree_of_selectivity_control = dsc_data

	def reaction_pathways(self, context, functions, flux_threshold: float = 1e-30):
		""" The Reaction Pathway plot shows reaction connectivity, not exact atom-by-atom transformation
		- Each node is one species appearing in your mechanism
		- It tells you which pathways dominate under the current conditions for products formation
				--> The thicker edges correspond to higher net flux (rate_forward / rate_backward)
		- Often the catalyst site node becomes a giant hub because many reactions consume/produce it.
		The plot is a flux-weighted reaction pathway map showing which species feed into which others and
		which catalytic pathways dominate under the chosen operating conditions. """
		pathways: list[ReactionPathwayResult] = []
		for temp_num, steady_state in self.iter_steady_states(context, functions):
			concentration, _, all_values = steady_state
			r_forward = np.asarray(functions["r_forward_func"](*all_values), dtype=float).flatten()
			r_backward = np.asarray(functions["r_backward_func"](*all_values), dtype=float).flatten()
			r_net = r_forward - r_backward
			edges: dict[tuple[str, str], float] = {}
			for i, (forward, backward) in enumerate(functions["step_pairs"]):
				flux = float(r_net[i])
				if abs(flux) <= flux_threshold:
					continue
				pid = forward if flux >= 0 else backward
				process = self.model.processes[pid]
				for reactant in process.reactants:
					for product in process.products:
						if reactant.species == product.species:
							continue
						key = (reactant.species, product.species)
						edges[key] = edges.get(key, 0.0) + abs(flux)
			ordered_edges = [(a, b, w) for (a, b), w in sorted(edges.items(), key=lambda item: item[1], reverse=True)]
			pathways.append(ReactionPathwayResult(temperature=temp_num, edges=ordered_edges))
		self.results.reaction_pathways = pathways

	@staticmethod
	def broaden_ir_spectrum(frequencies, intensities, wavenumbers, sigma,):
		spectrum = np.zeros_like(wavenumbers, dtype=float)
		if not frequencies or not intensities:
			return spectrum
		if len(frequencies) != len(intensities):
			raise ValueError("Inconsistent frequencies and IR intensities.")
		for nu, amplitude in zip(frequencies, intensities):
			if nu <= 0.0:
				continue
			spectrum += amplitude * np.exp(-0.5 * ((wavenumbers - nu) / sigma) ** 2)
		return spectrum

	def build_ir_interpolator(self,	species, wavenumbers, sigma,):
		reference = self.broaden_ir_spectrum(species.frequencies, species.ir_intensities, wavenumbers, sigma,)
		coverage_points = sorted([point for point in species.coverage_model
		                          if point.frequencies and point.ir_intensities], key=lambda point: point.coverage,)
		if not coverage_points:
			return lambda theta: reference
		coverages = np.asarray([point.coverage for point in coverage_points], dtype=float)
		spectra = np.asarray([self.broaden_ir_spectrum(point.frequencies, point.ir_intensities,	wavenumbers, sigma,)
		                      for point in coverage_points])
		def interpolate(theta):
			theta = float(np.clip(theta, 0.0, 1.0))
			if theta <= coverages[0]:
				return spectra[0]
			if theta >= coverages[-1]:
				return spectra[-1]
			upper = np.searchsorted(coverages, theta)
			lower = upper - 1
			fraction = ((theta - coverages[lower]) / (coverages[upper] - coverages[lower]))
			return ((1.0 - fraction) * spectra[lower] + fraction * spectra[upper])
		return interpolate

	def ir_evolution(self, context,	*, freq_min=50.0, freq_max=4500.0, points=3500,	sigma=5.0,):
		spectra = []
		temperatures = context["temperatures"]
		if not temperatures:
			return
		wavenumbers = np.linspace(freq_min, freq_max, points)
		selected = sorted(set([temperatures[0],	temperatures[len(temperatures) // 2], temperatures[-1],	]))
		names = context["dynamic_species"]
		gases = [names[i] for i in context["gas_indices"]]
		adsorbates = [name for name in names if is_adsorbate(self.model.species[name])]
		ir_available = {}
		for name in names:
			species = self.model.species[name]
			has_reference = bool(species.frequencies and species.ir_intensities)
			has_coverage = any(point.frequencies and point.ir_intensities for point in species.coverage_model)
			ir_available[name] = has_reference or has_coverage
			if not ir_available[name]:
				print(f"WARNING: No IR data available for {name}.", flush=True)
		# Construct spectral interpolators only once.
		interpolators = {name: self.build_ir_interpolator(self.model.species[name],	wavenumbers, sigma,)
		                 for name in names}
		for temp_num in selected:
			states = context["concentrations"][temp_num]
			times = np.asarray(sorted(states), dtype=float)
			for phase, phase_names in {"gas": gases, "adsorbates": adsorbates,}.items():
				# Record species excluded because no calculated IR intensities are available.
				missing_species = [name for name in phase_names if not ir_available[name]]
				phase_names = [name for name in phase_names if ir_available[name]]
				if not phase_names:
					continue
				intensity = np.zeros((len(times), len(wavenumbers)), dtype=float,)
				for i, time_value in enumerate(times):
					concentration = states[float(time_value)]
					concentration_map = dict(zip(names, concentration))
					coverage_by_site = {}		# Total occupied fraction of every surface.
					for surface_name, indices in (context["adsorbates_by_surface"].items()):
						site = self.model.species[surface_name].sites
						occupied = sum(nsites(self.model, names[idx]) * concentration[idx] for idx in indices)
						coverage_by_site[site] = float(np.clip(occupied, 0.0, 1.0))
					for name in phase_names:
						species = self.model.species[name]
						amount = max(float(concentration_map[name]), 0.0,)
						if amount == 0.0:
							continue
						theta = coverage_by_site.get(species.sites, 0.0)
						intensity[i] += (amount	* interpolators[name](theta))
				coverage_dependent = any(sum(bool(point.frequencies and point.ir_intensities)
				                    for point in self.model.species[name].coverage_model) >= 2 for name in phase_names)
				# Retain the spectral conditions for the output file.
				spectra.append(IRSpectrumResult(phase=phase, temperature=temp_num, wavenumbers=wavenumbers, times=times,
				                                intensities=intensity, species=list(phase_names),
				                                metadata={"coverage_dependent": coverage_dependent, "sigma_cm-1": sigma,
				                                          "missing_species": missing_species,},))
		self.results.ir_spectra = spectra

	# --- TPR analysis
	def analyse_tpr(self):
		experiments = getattr(self.model, "experiments", None)
		if experiments is None:
			self.results.tpr_peaks = []
			return []
		tpr_results = getattr(experiments, "tpr", None)
		if not tpr_results:
			return None

		peaks: list[TPRPeakResult] = []
		for result in tpr_results:
			temperatures = np.asarray(result.temperatures, dtype=float)
			for signal_gas, rates in result.spectra.items():
				rates = np.asarray(rates, dtype=float)
				if rates.size == 0 or np.max(rates) <= 0.0:
					continue
				maximum_rate = np.nanmax(rates)
				if (not np.isfinite(maximum_rate) or maximum_rate <= 0.0):
					continue
				peak_indices, _ = find_peaks(rates, height=0.05 * np.max(rates))
				if len(peak_indices) == 0:
					peak_indices = [int(np.argmax(rates))]
				integrate = getattr(np, "trapezoid", None)
				if integrate is None:
					integrate = np.trapz
				beta = float(result.heating_rate) / 60.0
				area = float(integrate(rates, temperatures) / beta)
				for idx in peak_indices:
					peaks.append(TPRPeakResult(source_gas=result.gas, signal_gas=signal_gas,
											   heating_rate=float(result.heating_rate),
											   peak_temperature=float(temperatures[idx]), peak_rate=float(rates[idx]),
											   area=area,))
		self.results.tpr_peaks = peaks
		return peaks

