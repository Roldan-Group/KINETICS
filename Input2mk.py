'''

	by Alberto Roldan:	04/2020
	Updated A. Roldan:  06/2026
	Reads information from outputs to generate a input file for microkinetics

- dataclass architecture
- VASP + FHI-aims support via ASE
- preserves MOLSITE, ISITES, IPRESSURE, ICOVERAGE, IACAT
- global keyword support (TEMPERATURE, TIME, PH, ELECTROCHEMICAL)
- reaction/system containers
- dipole parsing hooks and IR intensity support
'''

from __future__ import annotations
from ase.data import covalent_radii
import sys
import re
import numpy as np
import sympy as sp
from dataclasses import dataclass, field
from collections import defaultdict, Counter
from pathlib import Path
from ase.io import read
from ase.io import vasp


# --- Dataclasses
@dataclass
class GlobalSettings:
	temperature: float | None = None
	time: float | None = None
	ph: float | None = None
	electrochemical: float | None = None
	tpr_run: bool = False
	tpr_temperature: list[float] | None = None
	tpr_heating_rate: float | None = None

@dataclass
class SpeciesCoefficient:
	species: str
	coefficient: float = 1.0

@dataclass
class Process:
	id: int
	kind: str
	reactants: list[SpeciesCoefficient]
	ts: list[SpeciesCoefficient] | None
	products: list[SpeciesCoefficient]

@dataclass
class SystemDefinition:
	name: str
	system_type: str | None = None
	syspath: str | None = None
	freqpath: str | None = None
	energy: float | None = None   # thermochemistry
	frequencies: list[float] = field(default_factory=list)    # vibrational data
	vibrational_weights: list[float] = field(default_factory=list)
	ir_intensities: list[float] = field(default_factory=list)    # IR data
	degeneracy: int = 1
	symfactor: float | None = None
	linear: str | None = None
	inertia: list[float] = field(default_factory=list)
	masses: list[float] = field(default_factory=list)
	natoms_per_mass: list[int] = field(default_factory=list)
	mass: float | None = None
	volume: sp.Expr | None = None
	pressure: sp.Symbol| None = None
	area: float | None = None    # surface properties
	molsite: tuple[float, str] | None = None
	ipressure: list[float] | None = None
	icoverage: list[float] | None = None
	nsites: float | None = None
	sites: str | None = None
	maxsites: int | None = None
	model_coverage: list[str] = field(default_factory=list)
	footprint: float | None = None		# the contribution of a kinetic species to the occupied surface fraction
	atom_composition: dict[str, int] = field(default_factory=dict)
	fragment_compositions: list[dict[str, int]] | None = None

@dataclass
class CoveragePoint:
	model_coverage: float
	energy: float | None = None
	frequencies: list[float] = field(default_factory=list)    # vibrational data

@dataclass
class CoverageModel:
	species: str
	points: list[CoveragePoint]

@dataclass
class InputModel:
	globals: GlobalSettings
	processes: list[Process]
	systems: list[SystemDefinition]

@dataclass
class DisplacedGeometry:
	positions: np.ndarray
	dipole: np.ndarray | None = None
	energy: float | None = None


# --- Parser
def parse_global(line, globals_):
	key, value = remove_comment(line)
	if key == "TPR_RUN":
		globals_.tpr_run = value.strip().lower() in {"true", "t", "yes", "y", "1", ".true.",}
		return
	values = [float(v) for v in value.split()]
	if key == "TEMPERATURE":
		globals_.temperature = values
	elif key == "TIME":
		globals_.time = values
	elif key == "PH":
		globals_.ph = values
	elif key == "ELECTROCHEMICAL":
		globals_.electrochemical = values
	elif key == "TPR_TEMPERATURE":
		globals_.tpr_temperature = values
	elif key == "TPR_HEATING_RATE":
		globals_.tpr_heating_rate = float(values[0])

def parse_process(line, next_pid):
	left, value = remove_comment(line)
	tokens = left.split()
	if tokens[0].upper() != "PROCESS":
		raise ValueError(f"Not a PROCESS line:\n{line}" )
	if len(tokens) > 1:
		pid = int(tokens[1])
	else:
		pid = next_pid
		next_pid += 1
	tokens = value.strip().split(maxsplit=1)
	kind = tokens[0]
	reaction = tokens[1]
	parts = reaction.split(">")
	if len(parts) == 2:
		reactants = parse_species_process(parts[0])
		transition_states = []
		products = parse_species_process(parts[1])
	elif len(parts) == 3:
		reactants = parse_species_process(parts[0])
		transition_states = parse_species_process(parts[1])
		products = parse_species_process(parts[2])
	else:
		raise ValueError(f"PROCESS {pid}: cannot parse reaction\n{reaction}")
	return Process(id=pid, kind=kind, reactants=reactants, ts=transition_states, products=products,), next_pid

def parse_species_process(text):
	species = []
	for term in text.split("+"):
		term = term.strip()
		if not term:
			continue
		m = re.match(r'^([0-9]*\.?[0-9]+)\s+(.+)$', term)
		if m:
			coeff = float(m.group(1))
			name = m.group(2).strip()
		else:
			coeff = 1.0
			name = term
		species.append(SpeciesCoefficient(species=name, coefficient=coeff))
	return species

def parse_system(system, line):
	key, value = remove_comment(line)
	if key == "SYSPATH":
		system.syspath = value
	elif key == "FREQPATH":
		system.freqpath = value
	elif key == "SYMFACTOR":
		system.symfactor = float(value)
	elif key == "VOLUME":
		system.volume = float(value)
	elif key == "MOLSITE":
		words = value.split()
		if len(words) == 1:
			system.molsite = (1.0, words[0])
		else:
			system.molsite = (float(words[0]), words[1])
	elif key == "ISITES":
		words = value.split()
		site_words = []
		system.nsites = None
		for word in words:
			try:
				system.nsites = float(word)
			except ValueError:
				site_words.append(word)
		system.sites = " ".join(site_words) if site_words else None
	elif key == "FOOTPRINT":
		system.footprint = float(value)
		if not np.isfinite(system.footprint) or system.footprint < 0:
			raise ValueError(f"{system.name}: FOOTPRINT must be finite and non-negative.")
	elif key == "MAXSITES":
		system.maxsites = int(value)
		if system.maxsites <= 0:
			raise ValueError(f"SYSTEM = {system.name}: MAXSITES must be a positive integer.")
	elif key == "IPRESSURE":
		system.ipressure = [float(v) for v in value.split()]
	elif key == "ICOVERAGE":
		system.icoverage = [float(v) for v in value.split()]
	elif key == "MODEL_COVERAGE":
		system.model_coverage = value.split()

def parse_input(path):
	globals_ = GlobalSettings()
	process = []
	systems = []
	coverage_points = []
	next_pid = 1    # count of processes
	current = None
	with open(path) as f:
		for raw in f:
			line = raw.strip()
			if not line:
				continue
			if line.startswith("#"):
				continue
			line = line.replace("##","").strip()
			if line.startswith("TEMPERATURE"):
				parse_global(line, globals_)
			elif line.startswith("TIME"):
				parse_global(line, globals_)
			elif line.startswith("PH"):
				parse_global(line, globals_)
			elif line.startswith("ELECTROCHEMICAL"):
				parse_global(line, globals_)
			elif line.startswith("TPR_RUN"):
				parse_global(line, globals_)
			elif line.startswith("TPR_TEMPERATURE"):
				parse_global(line, globals_)
			elif line.startswith("TPR_HEATING_RATE"):
				parse_global(line, globals_)
			elif line.startswith("PROCESS"):
				new_process, next_pid = parse_process(line, next_pid)
				process.append(new_process)
			elif line.startswith("SYSTEM"):
				name = line.split("=",1)[1].strip()
				current = SystemDefinition(name=name)
			elif line.upper() == "END":
				current.system_type = determine_system_type(current)
				if current.maxsites is not None:
					if current.system_type != "Surface":
						raise ValueError(f"SYSTEM = {current.name}: MAXSITES can only be defined for surfaces.")
					if not current.sites:
						raise ValueError(f"SYSTEM = {current.name}: MAXSITES requires a surface site identity "
										 "defined through ISITES.")
				if current.footprint is not None and current.system_type != "Adsorbate":
					raise ValueError(f"{current.name}: FOOTPRINT is only valid for adsorbates.")
				systems.append(current)
				current = None
			elif current is not None:
				parse_system(current,line)
	return InputModel(globals=globals_, processes=process, systems=systems)


# --- Readers
def get_reader(path):
	text = open(path).read(10000)
	if "FHI-aims" in text:
		return FHIAimsReader()
	if "vasp" in text.lower():
		return VaspReader()
	raise RuntimeError(f"Unknown code: {path}")

class BaseReader:
	def detect(self, path: str) -> str:
		txt = Path(path).read_text(errors="ignore")[:10000]
		if "FHI-aims" in txt:
			return "FHI-aims"
		if "vasp" in txt.lower() or "OUTCAR" in txt:
			return "VASP"
		raise ValueError(f"Unknown code for {path}")


class VaspReader(BaseReader):
	def read_system(self, path: str):
		return vasp.read_vasp_out(path, index=-1)

	def read_geometries(self, outcar):
		geometries = []
		with open(outcar, errors="ignore") as fh:
			lines = fh.readlines()
		i = 0
		while i < len(lines):
			if "POSITION" in lines[i] and "TOTAL-FORCE" in lines[i]:
				i += 2
				positions = []
				while i < len(lines):
					line = re.sub(r"(?<=[\d.])(?=[+-])", " ", lines[i])
					if not line.strip():
						break
					words = line.split()
					if len(words) < 3:
						break
					try:
						positions.append([float(words[0]), float(words[1]), float(words[2]),])
					except ValueError:
						break
					i += 1
				geometries.append(np.asarray(positions))
			i += 1
		return geometries

	def extract_dipoles(self, path: str):
		dipoles = []
		current_dipole = None
		with open(path, errors="ignore") as f:
			for line in f:
				if "dipolmoment" in line:
					tail = line.lower().split("dipolmoment", 1)[1]
					nums = re.findall(r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?", tail)
					if len(nums) >= 3:
						current_dipole = np.array([float(nums[0]), float(nums[1]), float(nums[2])])
				elif "free  energy   TOTEN" in line:
					if current_dipole is not None:
						dipoles.append(current_dipole)
						current_dipole = None
		return dipoles

	def has_dipoles(self, path: str) -> bool:
		return len(self.extract_dipoles(path)) > 0

	def read_displaced_geometries(self, outcar):
		geometries = self.read_geometries(outcar)
		dipoles = self.extract_dipoles(outcar)
		if not geometries:
			print(f"No displaced geometries were found in VASP output: {outcar}")
			raise ValueError("WARNING")
		if not dipoles:
			print(f"No dipole moments were found in VASP output: {outcar}")
			raise ValueError("WARNING")
		if len(geometries) != len(dipoles):
			print("WARNING: mismatch between displaced geometries and dipoles"
				  f"\n  File       = {outcar}\n  Geometries = {len(geometries)}\n  Dipoles    = {len(dipoles)}"
				  f")\n  Using      = {min(len(geometries), len(dipoles))}", file=sys.stderr, flush=True,)
		n = min(len(geometries), len(dipoles))
		result = []
		for geom, dip in zip(geometries[:n], dipoles[:n]):
			result.append(DisplacedGeometry(positions=geom, dipole=dip))
		return result

	def read_normal_modes(self, freqfile):
		with open(freqfile, errors="ignore") as fh:
			lines = fh.readlines()
		frequencies = []
		eigenvectors = []
		pattern = re.compile(r"^\s*\d+\s+f(?:/i)?\s*=.*?([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?)\s+cm-1")
		active = False
		i = 0
		while i < len(lines):
			line = lines[i]
			if "Eigenvectors after division" in line:        # Exclude the Cartesian displacement block
				if active:
					break
				i += 1
				continue
			if ("Eigenvectors and eigenvalues of the dynamical matrix") in line:    # Read the mass-weighted dynamical matrix
				if active and frequencies:
					break
				active = True
				i += 1
				continue
			if not active:
				i += 1
				continue
			match = pattern.search(line)
			if match is None:
				i += 1
				continue
			frequency = abs(float(match.group(1)))
			if "f/i" in line:
				frequency = -frequency
			vector = []
			i += 1
			while i < len(lines):	# Skip the coordinate header
				words = lines[i].split()
				if words[-3:] == ["dx", "dy", "dz"]:
					i += 1
					break
				if pattern.search(lines[i]):
					raise ValueError("Missing eigenvector coordinate header.")
				i += 1
			while i < len(lines):	# Read atomic displacements
				line = re.sub(r"(?<=[\d.])(?=[+-])", " ", lines[i])
				words = line.split()
				if len(words) != 6:
					break
				try:
					vector.extend([float(words[-3]), float(words[-2]), float(words[-1])])
				except ValueError:
					break
				i += 1
			if not vector:
				raise ValueError("Empty vibrational eigenvector.")
			frequencies.append(frequency)
			eigenvectors.append(vector)
		if not frequencies:
			return [], np.empty((0, 0))
		dimensions = {len(vector) for vector in eigenvectors}
		if len(dimensions) != 1:
			raise ValueError("Inconsistent eigenvector dimensions.")
		return (frequencies, np.asarray(eigenvectors, dtype=float),)

	def read_frequencies(self, freqfile):
		frequencies, _ = self.read_normal_modes(freqfile)
		return frequencies

	def read_eigenvectors(self, freqfile):
		_, eigenvectors = self.read_normal_modes(freqfile)
		return eigenvectors

	def read_displacement_step(self, outcar):
		with open(outcar, errors="ignore") as fh:
			for line in fh:
				if "POTIM" in line:
					m = re.search(r"POTIM\s*=\s*([-\d.]+)", line)
					if m:
						return float(m.group(1))
		return 0.05


class FHIAimsReader(BaseReader):
	def read_system(self, path: str):
		return read(path)

	def extract_dipole(self, path: str):
		text = Path(path).read_text(errors="ignore")
		m = re.findall(r"Total dipole moment\s*:\s*([-\d.E+]+)\s+([-\d.E+]+)\s+([-\d.E+]+)", text,)
		if not m:
			return None
		return np.asarray(m[-1], dtype=float)

	def read_frequencies(self, freqfile):
		frequencies = []
		with open(freqfile) as fh:
			for line in fh:
				words = line.split()
				if (len(words) > 4 and words[0] == "Mode"):
					freq = words[4]
					if freq.endswith("i"):
						freq = -float(freq[:-1])
					else:
						freq = float(freq)
					frequencies.append(freq)
		frequencies.sort(reverse=True)
		return frequencies

# --- Writer
def write_globals(fh, globals_):
	if globals_.temperature is not None:
		fh.write("\nTEMPERATURE = " + " ".join(map(str, globals_.temperature)) + "\n")
	if globals_.time is not None:
		fh.write("TIME = " + " ".join(map(str, globals_.time)) + "\n")
	if globals_.ph is not None:
		fh.write("PH = " + " ".join(map(str, globals_.ph)) + "\n")
	if globals_.electrochemical is not None:
		fh.write("ELECTROCHEMICAL = " + " ".join(map(str, globals_.electrochemical)) + "\n")
	fh.write(f"TPR_RUN = {'yes' if globals_.tpr_run else 'no'}\n")
	if globals_.tpr_temperature is not None:
		fh.write("TPR_TEMPERATURE = " + " ".join(map(str, globals_.tpr_temperature)) + "\n")
	if globals_.tpr_heating_rate is not None:
		fh.write(f"TPR_HEATING_RATE = {globals_.tpr_heating_rate:g}\n")
	fh.write("\n")

def write_processes(fh, reactions):
	fh.write("# Reaction processes\n")
	for r in reactions:
		fh.write(f"PROCESS = {r.kind} {process_expression(r)}\n")
	fh.write("\n")

def write_composition_data(fh, system, indent=" "):

	def format_composition(composition):
		return " ".join(f"{element}:{number}" for element, number in sorted(composition.items()))

	if system.atom_composition:
		composition = format_composition(system.atom_composition)
		fh.write(f"{indent}ATOM_COMPOSITION = {composition}\n")
	if system.fragment_compositions is None:
		fragments = "UNKNOWN"
	elif not system.fragment_compositions:
		fragments = "NONE"
	else:
		fragments = " | ".join(format_composition(fragment) for fragment in system.fragment_compositions)
	fh.write(f"{indent}FRAGMENTS = {fragments}\n")

def write_system(fh, system: SystemDefinition, system_lookup: dict[str, SystemDefinition],
				 surface_lookup: dict[str, SystemDefinition]):
	fh.write(f"SYSTEM = {system.name}\n")
	fh.write(f" TYPE = {system.system_type}\n")
	write_composition_data(fh, system, indent=" ",)
	fh.write(f" SYSPATH = {system.syspath}\n")
	if system.freqpath:
		fh.write(f" FREQPATH = {system.freqpath}\n")
	if system.energy is not None:
		fh.write(f" E0 = {system.energy:.6f}\t# eV\n")
	if system.frequencies:
		fh.write(" FREQ =")
		for freq in system.frequencies:
			fh.write(f" {freq:.1f}")
		fh.write("\t# cm^-1\n")
	if system.vibrational_weights:
		if len(system.vibrational_weights) != len(system.frequencies):
			raise ValueError(f"{system.name}: Inconsistent vibrational weights.")
		if not np.allclose(system.vibrational_weights, 1.0, rtol=0.0, atol=1e-8):
			fh.write(" VIBWEIGHTS =")
			for weight in system.vibrational_weights:
				fh.write(f" {weight:.8f}")
			fh.write("\n")
	if system.ir_intensities:
		if len(system.ir_intensities) != len(system.frequencies):
			raise ValueError(f"{system.name}: Inconsistent IR intensities.")
		fh.write(" IRINTENSITY =")
		for intensity in system.ir_intensities:
			fh.write(f" {intensity:.10e}")
		fh.write("\n")
	if system.degeneracy is not None:
		fh.write(f" DEGENERATION = {system.degeneracy}\n")
	if system.system_type == "Molecule":    # ONLY for Molecules
		if system.symfactor:
			fh.write(f" SYMFACTOR = {system.symfactor:g}\n")
		if system.mass:
			fh.write(f" MASS = {system.mass}\t # in Kg\n")
		if system.volume is not None:
			fh.write(f" VOLUME = {system.volume}\t# m^3 per molecule\n")
		if system.linear:
			fh.write(f" LINEAR = {system.linear}\n")
		if system.inertia:
			fh.write(" INERTIA =")
			if system.linear == "yes":
				fh.write(f" {np.max(system.inertia):.5e}")
			else:
				for i in system.inertia:
					fh.write(f" {i:.5e}")
			fh.write("\t# kg m^2\n")
		if system.molsite:
			nsites, site = system.molsite
			fh.write(f" MOLSITE = {nsites} {site}\n")
		if system.ipressure is not None:
			fh.write(" IPRESSURE = " + " ".join(map(str, system.ipressure)) + "\t# Pa\n")
		else:
			fh.write(" IPRESSURE = 0.0\t# Pa\n")
	if system.sites:
		if system.nsites is not None:
			fh.write(f" ISITES = {system.nsites:g} {system.sites}\n")   # Adsorbates
		else:
			fh.write(f" ISITES = {system.sites}\n") # Surfaces
	if system.system_type == "Surface":
		if system.area is not None:
			fh.write(f" IACAT = {system.area:.6e}\t# m^2 per site\n")
		if system.maxsites is not None:
			fh.write(f" MAXSITES = {system.maxsites}\t\t# available adsorption sites\n")
	if system.system_type == "Adsorbate":
		if system.footprint is not None:
			fh.write(f" FOOTPRINT = {system.footprint}\n")
		if system.icoverage is not None:
			fh.write(" ICOVERAGE = " + " ".join(map(str, system.icoverage)) + "\t# ML\n")
		else:
			fh.write(" ICOVERAGE = 0.0\t# ML\n")
	if system.model_coverage:
		if system.sites not in surface_lookup:
			raise ValueError(f"SYSTEM = {system.name}: No surface defined for site type {system.sites!r}.")
		surface = surface_lookup[system.sites]
		if surface.maxsites is None:
			raise ValueError(f"SYSTEM = {surface.name}: MAXSITES is required for coverage-dependent modelling.")
		maxsites = surface.maxsites
		fh.write(" MODEL_COVERAGE\t# cov(ML) E0(eV) Frequencies(cm^-1)\n")
		coverage_names = list(dict.fromkeys([system.name] + system.model_coverage))
		for cov_name in coverage_names:
			if cov_name not in system_lookup:
				raise ValueError(f"SYSTEM = {system.name}: Unknown coverage reference {cov_name!r}.")
			cov_system = system_lookup[cov_name]
			if cov_system.sites != system.sites:
				raise ValueError(f"SYSTEM = {cov_name}: Inconsistent surface site type.")
			nsites = cov_system.nsites
			if nsites is None:
				raise ValueError(f"SYSTEM = {cov_name}: Number of occupied sites is undefined.")
			if not 0 <= nsites <= maxsites:
				raise ValueError(f"SYSTEM = {cov_name}: Invalid occupied sites ({nsites}) for MAXSITES = {maxsites}.")
			if cov_system.energy is None:
				raise ValueError(f"SYSTEM = {cov_name}: Electronic energy is undefined.")
			coverage = nsites / maxsites
			fh.write(f"  POINT = {coverage:.6f} {cov_system.energy:.8f}")
			for freq in cov_system.frequencies:
				fh.write(f" {freq:.3f}")
			fh.write(f"  # {cov_name}\n")
			write_composition_data(fh, cov_system, indent="  ",)
			weights = cov_system.vibrational_weights
			if weights:
				if len(weights) != len(cov_system.frequencies):
					raise ValueError(f"{cov_name}: Inconsistent vibrational weights.")
				if not np.allclose(weights, 1.0, rtol=0.0, atol=1e-8):
					fh.write("  WEIGHTS3D =")
					for weight in weights:
						fh.write(f" {weight:.8f}")
					fh.write("\n")
			ir = cov_system.ir_intensities
			if ir:
				if len(ir) != len(cov_system.frequencies):
					raise ValueError(f"{cov_name}: Inconsistent IR intensities.")
				fh.write("  IRINTENSITY =")
				for intensity in ir:
					fh.write(f" {intensity:.10e}")
				fh.write("\n")
		fh.write(" END_MODEL_COVERAGE\n")
	fh.write("END\n\n")

def write_mk(outfile, model):
	system_lookup = {system.name: system for system in model.systems}
	surface_lookup = {}    # Associate each site identity with its surface.
	for system in model.systems:
		if system.system_type != "Surface":
			continue
		if system.sites is None:
			continue
		if system.sites in surface_lookup:
			raise ValueError(f"Multiple surfaces defined for site type {system.sites!r}.")
		surface_lookup[system.sites] = system
	# Identify coverage reference configurations.
	coverage_references = {name for system in model.systems for name in system.model_coverage}
	# Identify species explicitly involved in reactions.
	reaction_species = {item.species for process in model.processes for item in (process.reactants
																				 + (process.ts or [])
																				 + process.products)}
	with open(outfile, "w") as fh:
		write_globals(fh, model.globals)
		write_processes(fh, model.processes)
		for system in model.systems:
			if (system.name in coverage_references and system.name not in reaction_species
					and system.system_type != "Surface"):
				continue
			write_system(fh, system, system_lookup, surface_lookup,)


# --- Frequencies and Others
def remove_comment(line):
	line = line.split("#", 1)[0].strip()
	if "=" not in line:
		raise ValueError(f"Expected KEY = VALUE, got:\n{line}")
	key, value = line.split("=", 1)
	return key.strip().upper(), value.strip()

def determine_system_type(system):
	if system.molsite is not None:
		return "Molecule"
	if system.sites is not None:
		if system.nsites is None:
			return "Surface"
		return "Adsorbate"
	return "Surface"

def species_side(species_list):
	terms = []
	for s in species_list:
		terms.append(f"{s.coefficient:g}{s.species}")
	return "+".join(terms)

def process_expression(process):
	reactants = species_side(process.reactants)
	products = species_side(process.products)
	if process.ts:
		ts = species_side(process.ts)
		return (f"{reactants} > {ts} > {products}")
	return (f"{reactants} > {products}")

def molecular_data(atoms, tol=1e-3):
	if len(atoms) == 1:        # Monatomic gas-phase species
		masses = [float(atoms.get_masses()[0])]
		natoms = [1]    # It has to be a list in agreement with other systems
		linear = False
		inertia = []
		return masses, natoms, linear, inertia
	symbols = atoms.get_chemical_symbols()
	counts = Counter(symbols)
	masses = []
	natoms = []
	for el, n in sorted(counts.items()):
		idx = symbols.index(el)
		masses.append(atoms[idx].mass)
		natoms.append(n)
	linear = 'yes'
	pos = atoms.get_positions()
	r0 = pos[1] - pos[0]
	for i in range(2, len(pos)):
		ri = pos[i] - pos[0]
		if np.linalg.norm(np.cross(r0, ri)) > tol:
			linear = 'no'
	molecule = atoms.copy()
	molecule.set_pbc(False)    # Calculate the inertia tensor of an isolated molecule.
	inertia = molecule.get_moments_of_inertia() * 1.66053906660e-47    # in kg m^2
	return masses, natoms, linear, inertia.tolist()

def surface_area(atoms, maxsites: int = 1):
	"""Calculate the surface area per adsorption site in m^2."""
	if maxsites <= 0:
		raise ValueError("MAXSITES must be greater than zero.")
	cell = atoms.get_cell()
	area_ang2 = np.linalg.norm(np.cross(cell[0], cell[1]))
	area_m2 = area_ang2 * 1.0e-20   # A^2 --> m^2
	return area_m2 / maxsites

def find_equilibrium(displacements):
	return displacements[0]

def displacement_signature(positions, reference, tol=1e-6):
	delta = positions - reference
	idx = np.argwhere(np.abs(delta) > tol)
	if len(idx) != 1:
		return None
	atom, coord = idx[0]
	sign = np.sign(delta[atom, coord])
	return atom, coord, int(sign)

def pair_displacements(displaced_geometries, equilibrium):
	pairs = defaultdict(dict)
	ref = equilibrium.positions
	for geom in displaced_geometries:
		sig = displacement_signature(geom.positions, ref)
		if sig is None:
			continue
		atom, coord, sign = sig
		key = (atom, coord)
		pairs[key][sign] = geom
	return pairs

def cartesian_dipole_derivatives(pairs, delta):
	derivatives = {}
	for key, pair in pairs.items():
		if +1 not in pair:
			continue
		if -1 not in pair:
			continue
		mu_plus = pair[+1].dipole
		mu_minus = pair[-1].dipole
		derivatives[key] = (mu_plus - mu_minus) / (2.0 * delta)
	return derivatives

def derivative_matrix(derivatives, natoms):
	result = []
	for atom in range(natoms):
		for coord in range(3):
			result.append(derivatives.get((atom,coord), np.zeros(3)))
	return np.array(result)

def mode_dipole_derivatives(derivative_matrix, eigenvectors):
	mode_derivs = []
	for mode in eigenvectors:
		dmu = np.zeros(3)
		for i in range(len(mode)):
			dmu += (mode[i] * derivative_matrix[i])
		mode_derivs.append(dmu)
	return np.array(mode_derivs)

def ir_intensities(derivative_matrix, eigenvectors):
	mode_derivs = mode_dipole_derivatives(derivative_matrix, eigenvectors)
	intensities = []
	for dmu in mode_derivs:
		intensities.append(float(np.dot(dmu,dmu)))
	return intensities

def compute_ir_intensities(freqfile, reader, eigenvectors):
	displaced = reader.read_displaced_geometries(freqfile)
	if not displaced:
		raise ValueError(f"No displaced geometries with dipole information were found in frequency file: {freqfile}")
	equilibrium = displaced[0]
	delta = reader.read_displacement_step(freqfile)
	pairs = pair_displacements(displaced[1:], equilibrium)
	if not pairs:
		raise ValueError(f"No valid +/- displacement pairs could be constructed from frequency file: {freqfile}")
	derivs = cartesian_dipole_derivatives(pairs, delta)
	if not derivs:
		raise ValueError(f"No Cartesian dipole derivatives could be constructed from frequency file: {freqfile}")
	dmu_dx = derivative_matrix(derivs, len(equilibrium.positions))
	intens = ir_intensities(dmu_dx, eigenvectors)
	return intens

def identify_mobile_atoms(eigenvectors, tolerance=1.0e-8):
	"""Identify atoms displaced during the frequency calculation."""
	modes = np.asarray(eigenvectors, dtype=float)
	if modes.size == 0:
		return np.asarray([], dtype=int)
	modes = modes.reshape(len(modes), -1, 3)
	displacement = np.linalg.norm(modes, axis=2)
	maximum_displacement = np.max(displacement, axis=0)
	return np.flatnonzero(maximum_displacement > tolerance)

def identify_molecular_fragments(atoms, eigenvectors=None, *, atom_indices=None, scale=1.15, tolerance=1.0e-8,):
	"""Identify connected molecular fragments among displaced atoms.
	Scale determines how permissive the connectivity criterion d_i+d_j	"""
	if atom_indices is None:
		if eigenvectors is None:
			raise ValueError("Eigenvectors or atom_indices must be provided.")
		mobile = identify_mobile_atoms(eigenvectors, tolerance=tolerance,)
		if len(mobile) == 0:
			return []
		modes = np.asarray(eigenvectors, dtype=float)
		if modes.reshape(len(modes), -1, 3).shape[1] != len(atoms):
			raise ValueError("Eigenvectors and atomic geometry have different dimensions.")
	else:
		mobile = np.asarray(atom_indices, dtype=int)
		if mobile.ndim != 1:
			raise ValueError("atom_indices must be one-dimensional.")
		if np.any(mobile < 0) or np.any(mobile >= len(atoms)):
			raise ValueError("atom_indices outside the atomic geometry.")
		if len(np.unique(mobile)) != len(mobile):
			raise ValueError("Duplicate atom indices.")
		if len(mobile) == 0:
			return []
	atomic_numbers = atoms.get_atomic_numbers()    # Covalent radii of the displaced atoms.
	radii = covalent_radii[atomic_numbers[mobile]]
	distances = atoms.get_all_distances(mic=True)    # Distances with periodic boundary conditions.
	distances = distances[np.ix_(mobile, mobile)]
	cutoff = scale * (radii[:, None] + radii[None, :])    # Maximum distance for covalent connectivity.
	connectivity = ((distances <= cutoff) & (distances > tolerance))
	np.fill_diagonal(connectivity, False)
	fragments = []    # Identify connected components.
	visited = set()
	for i in range(len(mobile)):
		if i in visited:
			continue
		component = []
		stack = [i]
		while stack:
			current = stack.pop()
			if current in visited:
				continue
			visited.add(current)
			component.append(current)
			neighbours = np.flatnonzero(connectivity[current])
			stack.extend(int(j) for j in neighbours if j not in visited)
		fragments.append(np.sort(mobile[component]))
	return fragments

def orthonormal_basis(vectors, tolerance=1.0e-10):
	"""Construct an orthonormal basis and determine its rank."""
	matrix = np.asarray(vectors, dtype=float).T
	if matrix.size == 0:
		return np.empty((matrix.shape[0], 0))
	norms = np.linalg.norm(matrix, axis=0)	# Normalise columns before determining their linear independence.
	valid = norms > tolerance
	matrix = matrix[:, valid]
	if matrix.shape[1] == 0:
		return np.empty((matrix.shape[0], 0))
	matrix /= norms[valid]
	U, singular_values, _ = np.linalg.svd(matrix, full_matrices=False,)
	rank = np.count_nonzero(singular_values > tolerance * singular_values[0])
	return U[:, :rank]

def unwrap_molecular_fragment(atoms, atom_indices, *, scale=1.15, tolerance=1.0e-8,):
	"""   Reconstruct a connected molecular fragment across periodic boundaries using covalent connectivity
		and minimum-image displacement vectors.  """
	atom_indices = np.asarray(atom_indices, dtype=int,)
	positions = np.asarray(atoms.get_positions(), dtype=float,)
	if len(atom_indices) <= 1:
		return positions[atom_indices].copy()
	if not np.any(atoms.get_pbc()):
		return positions[atom_indices].copy()
	atomic_numbers = atoms.get_atomic_numbers()
	radii = covalent_radii[atomic_numbers[atom_indices]]
	distances = atoms.get_all_distances(mic=True)
	distances = distances[np.ix_(atom_indices, atom_indices)]
	cutoff = scale * (radii[:, None] + radii[None, :])
	connectivity = ((distances <= cutoff) & (distances > tolerance))
	np.fill_diagonal(connectivity, False,)
	reconstructed = np.zeros((len(atom_indices), 3), dtype=float,)
	reconstructed[0] = positions[atom_indices[0]]
	visited = {0}
	stack = [0]
	while stack:
		i = stack.pop()
		neighbours = np.flatnonzero(connectivity[i])
		for j in neighbours:
			j = int(j)
			if j in visited:
				continue
			displacement = atoms.get_distance(int(atom_indices[i]), int(atom_indices[j]), mic=True, vector=True,)
			reconstructed[j] = (reconstructed[i] + displacement)
			visited.add(j)
			stack.append(j)
	if len(visited) != len(atom_indices):
		raise ValueError("Cannot reconstruct molecular fragment: the selected atoms are not connected.")
	return reconstructed

def rigid_body_basis(atoms, atom_indices=None):
	"""Construct mass-weighted translation and rotation bases."""
	natoms = len(atoms)
	if atom_indices is None:
		atom_indices = np.arange(natoms, dtype=int)
	atom_indices = np.asarray(atom_indices, dtype=int)
	if atom_indices.size == 0:
		raise ValueError("No atoms selected for mode projection.")
	if np.any(atom_indices < 0) or np.any(atom_indices >= natoms):
		raise ValueError("Invalid atom indices.")
	if len(np.unique(atom_indices)) != len(atom_indices):
		raise ValueError("Duplicate atom indices.")
	masses = np.asarray(atoms.get_masses(), dtype=float)
	positions = np.asarray(atoms.get_positions(), dtype=float)
	fragment_masses = masses[atom_indices]
	fragment_positions = unwrap_molecular_fragment(atoms, atom_indices,)
	# Centre of mass of the selected molecular fragment.
	centre_of_mass = np.average(fragment_positions,	axis=0,	weights=fragment_masses,)
	relative_positions = fragment_positions - centre_of_mass
	sqrt_masses = np.sqrt(fragment_masses)
	translations = []
	rotations = []
	for axis in np.eye(3):
		vector = np.zeros((natoms, 3), dtype=float)
		vector[atom_indices] = (sqrt_masses[:, None] * axis[None, :])
		translations.append(vector.ravel())
		vector = np.zeros((natoms, 3), dtype=float)
		vector[atom_indices] = (sqrt_masses[:, None] * np.cross(axis, relative_positions))
		rotations.append(vector.ravel())
	translation_basis = orthonormal_basis(translations)
	# Remove any numerical translational contribution from the rotational vectors.
	rotation_matrix = np.asarray(rotations).T
	rotation_matrix -= (translation_basis @ (translation_basis.T @ rotation_matrix))
	rotation_basis = orthonormal_basis(rotation_matrix.T)
	return translation_basis, rotation_basis

def project_normal_modes(atoms, eigenvectors, atom_indices=None, mass_weighted=True,):
	"""Calculate translational, rotational and remaining mode weights."""
	natoms = len(atoms)
	modes = np.asarray(eigenvectors, dtype=float)
	if modes.size == 0:
		raise ValueError("No eigenvectors available.")
	if modes.ndim == 1:
		modes = modes[None, :]
	modes = modes.reshape(len(modes), -1)
	if modes.shape[1] != 3 * natoms:
		raise ValueError(f"Eigenvector dimension = {modes.shape[1]}, expected {3 * natoms}. "
						 "Check the atom mapping in the frequency calculation.")
	if not mass_weighted:
		sqrt_masses = np.repeat(np.sqrt(freq_atoms.get_masses()), 3)
		modes = modes * sqrt_masses[None, :]
	norms = np.linalg.norm(modes, axis=1)
	if np.any(norms <= 0.0):
		raise ValueError("Zero-norm vibrational eigenvector.")
	modes = modes / norms[:, None]
	translation_basis, rotation_basis = rigid_body_basis(atoms,	atom_indices=atom_indices,)
	if atom_indices is None:	# Obtain mobile atom indices.
		atom_indices = np.arange(natoms, dtype=int)
	atom_indices = np.asarray(atom_indices, dtype=int)
	masses = np.asarray(atoms.get_masses(), dtype=float)	# Atomic masses.
	fragment_masses = masses[atom_indices]
	total_mass = np.sum(fragment_masses)
	directional_basis = np.zeros((3 * natoms, 3), dtype=float)	# Directional mass-weighted translation basis.
	for axis in range(3):
		directional_basis[3 * atom_indices + axis, axis] = (np.sqrt(fragment_masses / total_mass))
	directional_weights = (modes @ directional_basis)**2# Separate translational projections.
	translation_x = directional_weights[:, 0]
	translation_y = directional_weights[:, 1]
	translation_z = directional_weights[:, 2]
	translation_weights = np.sum(directional_weights, axis=1,)
	rotation_weights = np.sum((modes @ rotation_basis)**2,	axis=1,)
	external_weights = np.clip(translation_weights + rotation_weights, 0.0, 1.0,)
	internal_weights = 1.0 - external_weights
	return {"translation": translation_weights,
			"translation_x": translation_x, "translation_y": translation_y, "translation_z": translation_z,
			"rotation": rotation_weights, "external": external_weights, "internal": internal_weights,
			"rank": (translation_basis.shape[1]  + rotation_basis.shape[1]),}

def adsorbate_vibrational_weights(atoms, frequencies, eigenvectors, fragments=None, *, mass_weighted=True,):
	""" Calculate vibrational weights for systems containing molecular and atomic adsorbates. Atomic adsorbate
	vibrations are retained. Molecular rigid-body contributions are removed from the 3D vibrational weights.  """
	frequencies = np.asarray(frequencies, dtype=float,)
	eigenvectors = np.asarray(eigenvectors, dtype=float,)
	nmodes = len(frequencies)
	if nmodes == 0:
		return np.ones(0)
	if len(eigenvectors) != nmodes:
		raise ValueError("Frequencies and eigenvectors have different lengths.")
	if fragments is None:
		fragments = identify_molecular_fragments(atoms, eigenvectors,)
	external_weights = np.zeros(nmodes, dtype=float,)
	for indices in fragments:
		indices = np.asarray(indices, dtype=int,)
		if len(indices) < 2:		# Atomic adsorbates retain all vibrations.
			continue
		projections = project_normal_modes(atoms, eigenvectors,	atom_indices=indices, mass_weighted=mass_weighted,)
		external_weights += projections["external"]
	weights = np.clip(1.0 - external_weights, 0.0, 1.0,)
	return weights

def print_mode_projections(name, frequencies, projections):
	"""Print the rigid-body character of each normal mode."""
	print(f"\nVibrational analysis for {name}", flush=True)
	print(f"{'Mode':>5s} {'Frequency':>12s} {'Translation':>12s} {'Rotation':>12s} {'External':>12s} {'Internal':>12s}")
	for i, frequency in enumerate(frequencies):
		print(f"{i + 1:5d} {frequency:12.3f} {projections['translation'][i]:12.6f} {projections['rotation'][i]:12.6f} "
			  f"{projections['external'][i]:12.6f} {projections['internal'][i]:12.6f}")
	print(f"\nExpected external modes = {projections['rank']}\nSum of external weights = "
		  f"{np.sum(projections['external']):.6f}",	flush=True,)

def populate_composition_data(model, geometries, mobile_by_system):
	"""Determine elemental compositions and adsorbate fragments."""
	surfaces = {}
	for system in model.systems:    # Determine the elemental composition of every DFT system.
		atoms = geometries.get(system.name)
		if atoms is None:
			continue
		system.atom_composition = dict(Counter(atoms.get_chemical_symbols()))
		# Identify the composition of each reference surface.
		if (system.system_type == "Surface" and system.sites is not None):
			if system.sites in surfaces:
				raise ValueError(f"Multiple surfaces for site {system.sites!r}.")
			surfaces[system.sites] = system.atom_composition
	for system in model.systems:    # Identify the atomic and molecular fragments.
		atoms = geometries.get(system.name)
		if atoms is None:
			continue
		symbols = atoms.get_chemical_symbols()
		if system.system_type == "Surface":
			system.fragment_compositions = []
			continue
		elif system.system_type == "Molecule":
			indices = np.arange(len(atoms), dtype=int)
		elif system.system_type == "Adsorbate":
			slab = surfaces.get(system.sites)
			if slab is None:
				print(f"WARNING: {system.name}: no reference surface; fragments unknown.", flush=True,)
				continue
			excess = Counter(system.atom_composition)        # Subtract the reference surface composition.
			excess.subtract(slab)
			if any(n < 0 for n in excess.values()):
				print("WARNING: {system.name}: composition differs from reference slab; fragments unknown.",flush=True,)
				continue
			excess = {element: number for element, number in excess.items() if number > 0}
			if any(element in slab for element in excess):
				indices = mobile_by_system.get(system.name)
				if indices is None or Counter(symbols[i] for i in indices) != Counter(excess):
					system.fragment_compositions = None
					print(f"WARNING: {system.name}: shared substrate elements; fragments unknown.", flush=True)
					continue
			else:
				indices = np.asarray([i for i, element in enumerate(symbols) if element in excess], dtype=int)
		else:
			continue
		# Determine molecular connectivity among adsorbate atoms.
		fragments = identify_molecular_fragments(atoms, atom_indices=indices,)
		system.fragment_compositions = [dict(Counter(symbols[i] for i in fragment)) for fragment in fragments]

# --- Main
def main(inputfile):
	model = parse_input(inputfile)
	geometries = {}
	mobile_by_system = {}
	for system in model.systems:
		if system.syspath is None:
			continue
		reader = get_reader(system.syspath)		 # Read geometry, energies and frequencies
		if not isinstance(reader, VaspReader):
			raise NotImplementedError(f"{system.name}: Eigenvector-based vibrational "
									  "weighting is currently implemented for VASP only.")
		atoms = reader.read_system(system.syspath)
		geometries[system.name] = atoms
		system.energy = atoms.get_total_energy()
		freqfile = system.freqpath or system.syspath
		frequencies, eigenvectors = reader.read_normal_modes(freqfile)
		freq_atoms = atoms if freqfile == system.syspath else reader.read_system(freqfile)
		if frequencies:
			expected_shape = (len(frequencies), 3 * len(freq_atoms))
			if eigenvectors.shape != expected_shape:
				raise ValueError(f"{system.name}: Inconsistent frequency/eigenvector dimensions.\n"
								 f" SYSPATH          = {system.syspath}\n"
								 f" FREQPATH         = {freqfile}\n"
								 f" Energy atoms     = {len(atoms)}\n"
								 f" Frequency atoms  = {len(freq_atoms)}\n"
								 f" Eigenvector shape = {eigenvectors.shape}\n"
								 f" Expected shape    = {expected_shape}")
			if Counter(atoms.get_chemical_symbols()) != Counter(freq_atoms.get_chemical_symbols()):
				print(f"WARNING: {system.name}: Energy and frequency structures have different compositions.\n"
					  f" Using {freqfile} as an approximate vibrational reference.", flush=True,)

		if frequencies and Path(freqfile).resolve() == Path(system.syspath).resolve():
			mobile_by_system[system.name] = identify_mobile_atoms(eigenvectors)
		ir_intensities = []
		if frequencies and reader.has_dipoles(freqfile):
			# Convert mass-weighted eigenvectors
			# into Cartesian normal-coordinate displacements.
			sqrt_masses = np.repeat(np.sqrt(freq_atoms.get_masses()), 3)
			norms = np.linalg.norm(eigenvectors, axis=1)
			if np.any(norms <= 0.0):
				raise ValueError(f"{system.name}: Zero-norm eigenvector.")
			normalised_modes = (eigenvectors / norms[:, None])
			cartesian_modes = (normalised_modes / sqrt_masses[None, :])
			ir_intensities = compute_ir_intensities(freqfile,  reader, cartesian_modes,)
		elif frequencies:
			print(f"WARNING: No dipole information found for SYSTEM = {system.name}\n         FREQPATH = {freqfile}\n"
				  "         IR intensities will not be calculated.", file=sys.stderr, flush=True,)

		if system.system_type == "Molecule":	# Molecular vibrational analysis
			masses, natoms, system.linear, system.inertia = molecular_data(atoms)
			system.mass = sum(atoms.get_masses()) * 1.66053906660e-27
			if len(atoms) == 1 and len(frequencies) == 0:
				system.frequencies = []
				system.vibrational_weights = [1.0 for _ in system.frequencies]
				system.ir_intensities = []
				continue
			if len(frequencies) != 3 * len(freq_atoms):
				raise ValueError(f"{system.name}: Expected {3 * len(atoms)} normal modes, got {len(frequencies)}.")
			if len(frequencies) != len(eigenvectors):
				raise ValueError(f"{system.name}: Found {len(frequencies)} frequencies but {len(eigenvectors)} eigenvectors.")
			projections = project_normal_modes(freq_atoms, eigenvectors, mass_weighted=True,)
			n_external = projections["rank"]
			# Select the modes with the largest rigid-body character.
			external_indices = np.argsort(projections["external"])[::-1][:n_external]
			keep = np.ones(len(frequencies), dtype=bool)
			keep[external_indices] = False
			frequencies_array = np.asarray(frequencies, dtype=float)
			system.frequencies = frequencies_array[keep].tolist()
			if len(ir_intensities) == len(frequencies):
				system.ir_intensities = np.asarray(ir_intensities, dtype=float)[keep].tolist()
			else:
				system.ir_intensities = []
			system.vibrational_weights = [1.0 for _ in system.frequencies]
			#print(f"\n  SYSTEM = {system.name}\n  External modes  = {n_external}"
			#	  f"\n  Internal modes  = {np.count_nonzero(keep)}", flush=True,)
		else:
			system.frequencies = frequencies
			system.ir_intensities = np.asarray(ir_intensities, dtype=float).tolist()
			if system.system_type == "Surface":
				maxsites = (system.maxsites if system.maxsites is not None else 1)
				system.area = surface_area(atoms, maxsites)
				system.vibrational_weights = [1.0 for _ in system.frequencies]
			if system.system_type == "Adsorbate":	# Molecular connectivity and projections
				fragments = identify_molecular_fragments(freq_atoms,	eigenvectors,)
				weights = adsorbate_vibrational_weights(atoms=freq_atoms, frequencies=frequencies, eigenvectors=eigenvectors,
														fragments=fragments, mass_weighted=True,)
				system.vibrational_weights = weights.tolist()
	populate_composition_data(model, geometries, mobile_by_system)
	output = inputfile + ".mk.in"
	write_mk(output, model)
	print(f"Wrote {output}")

if __name__ == "__main__":
	main(sys.argv[1])
