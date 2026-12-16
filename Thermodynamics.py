'''
Workflow:  Partition Functions  |   Energy          |     Interpolation
									 ├── Entropy
									 ├── Enthalpy
									 └── Gibbs
'''

from dataclasses import dataclass, field
import sympy as sp
import numpy as np
from Symbols_def import temp, h, kb, hc, cov, JtoeV, constants


def positive_weighted_frequencies(freqs, weights=None):
	"""  Return positive frequencies and their corresponding non-zero vibrational weights.
		Missing weights default to unity.  """
	freqs = np.asarray(freqs, dtype=float)
	if freqs.ndim != 1:
		raise ValueError("Frequencies must be a one-dimensional array.")
	if weights is None or len(weights) == 0:
		weights = np.ones(freqs.size, dtype=float)
	else:
		weights = np.asarray(weights, dtype=float)
	if weights.shape != freqs.shape:
		raise ValueError("Frequencies and vibrational weights have different dimensions.")
	if not np.all(np.isfinite(freqs)):
		raise ValueError("Non-finite vibrational frequencies.")
	if not np.all(np.isfinite(weights)):
		raise ValueError("Non-finite vibrational weights.")
	if np.any((weights < 0.0) | (weights > 1.0)):
		raise ValueError("Vibrational weights must lie between 0 and 1.")
	mask = ((freqs > 0.0) & (weights > 0.0))
	return freqs[mask], weights[mask]


@dataclass
class ThermodynamicProperties:
	qtrans3d: sp.Expr | float = 1.0# Partition functions
	qtrans2d: sp.Expr | float = 1.0
	qrot: sp.Expr | float = 1.0
	qelec: sp.Expr | float = 1.0
	qvib3d: sp.Expr | float = 1.0
	qvib2d: sp.Expr | float = 1.0
	# Total Partition functions
	q3d: sp.Expr | float = 1.0
	q2d: sp.Expr | float = 1.0
	# Entropy contributions
	strans3d: sp.Expr | float = 0.0
	strans2d: sp.Expr | float = 0.0
	srot: sp.Expr | float = 0.0
	svib3d: sp.Expr | float = 0.0
	svib2d: sp.Expr | float = 0.0
	selec: sp.Expr | float = 0.0
	# Total entropy
	sentropy3d: sp.Expr | float = 0.0
	sentropy2d: sp.Expr | float = 0.0
	# Enthalpy contributions
	zpe3d: sp.Expr | float = 0.0
	zpe2d: sp.Expr | float = 0.0
	htrans3d: sp.Expr | float = 0.0
	htrans2d: sp.Expr | float = 0.0
	hrot: sp.Expr | float = 0.0
	hvib3d: sp.Expr | float = 0.0
	hvib2d: sp.Expr | float = 0.0
	# Heat capacities
	cp3d: sp.Expr | float = 0.0
	cp2d: sp.Expr | float = 0.0
	hthermal3d: sp.Expr | float = 0.0
	hthermal2d: sp.Expr | float = 0.0
	# Thermodynamic functions
	enthalpy3d: sp.Expr | float = 0.0
	enthalpy2d: sp.Expr | float = 0.0
	# Gibbs Energy
	gibbs3d: sp.Expr | float = 0.0
	gibbs2d: sp.Expr | float = 0.0
	# Coverage interpolation
	energy0_theta: sp.Expr | None = None
	energy_zpe: sp.Expr | float = 0.0
	energy_zpe_theta: sp.Expr | None = None
	q3d_theta: sp.Expr | None = None
	gibbs3d_theta: sp.Expr | None = None
	# Thermodynamic properties at individual DFT coverages. Each entry contains: coverage, E0, Q3D, H, S, G.
	coverage_rows: list[tuple] = field(default_factory=list)


class PartitionFunctions:
	def __init__(self, model):
		self.model = model
		self.build()

	def build(self):
		for species in self.model.species.values():
			self.build_species(species)
		return self.model

	def build_species(self, species):
		if not hasattr(species, "thermo") or species.thermo is None:
			species.thermo = ThermodynamicProperties()
		thermo = species.thermo
		kind = species.kind.lower()
		thermo.qelec = self.qelec(species)
		thermo.qvib3d = self.qvib(species.frequencies, species.vibrational_weights,)	    # Common vibrational partition function.
		thermo.qtrans3d = sp.Integer(1)    # Initialise other contributions.
		thermo.qtrans2d = sp.Integer(1)
		thermo.qrot = sp.Integer(1)
		thermo.qvib2d = sp.Integer(1)
		thermo.q2d = sp.Integer(0)
		if kind == "molecule":
			thermo.qtrans3d = self.qtrans3d(species)
			thermo.qtrans2d = self.qtrans2d(species)
			thermo.qrot = self.qrot(species)
			thermo.qvib2d = thermo.qvib3d    # Reuse the common vibrational expression.
			qinternal = (thermo.qrot * thermo.qelec	* thermo.qvib3d)
			thermo.q3d = thermo.qtrans3d * qinternal
			thermo.q2d = thermo.qtrans2d * qinternal
		elif kind in {"surface", "adsorbate"}:
			thermo.q3d = (thermo.qelec * thermo.qvib3d)
		else:
			raise ValueError(f"{species.name}: unknown species kind {species.kind}")

	@staticmethod
	def qtrans3d(species):
		''' Chorkendorff, I. & Niemantsverdriet, J. W. "Concepts of Modern Catalysis and Kinetics."
		Adsorption Journal Of The International Adsorption Society
		(Wiley, Weinheim, FRG, 2003). doi:10.1002/3527602658.
		page 88		 PER m^3'''
		return ((2 * sp.pi * species.mass * kb * temp) ** sp.Rational(3, 2)/ h**3) * species.volume

	@staticmethod
	def qtrans2d(species):
		''' Chorkendorff, I. & Niemantsverdriet, J. W. "Concepts of Modern Catalysis and Kinetics."
		Adsorption Journal Of The International Adsorption Society
		(Wiley, Weinheim, FRG, 2003). doi:10.1002/3527602658.
		page 88		  PER m^2 '''
		return (2 * sp.pi * species.mass * kb * temp / h**2) * species.area

	@staticmethod
	def qrot(species):
		''' Chorkendorff, I. & Niemantsverdriet, J. W. "Concepts of Modern Catalysis and Kinetics."
		Adsorption Journal Of The International Adsorption Society
		(Wiley, Weinheim, FRG, 2003). doi:10.1002/3527602658.		 page 90
		approximation that omits nuclear spin and assumes many states are occupied, i.e. no nuclear spin included'''
		if not species.inertia:
			return sp.Integer(1)
		inertia = np.asarray(species.inertia, dtype=float)
		if species.linear:
			moment = max(inertia)
			return (8 * sp.pi**2 * moment * kb * temp / (species.symmetry_factor * h**2))
		return (sp.sqrt(sp.pi) / species.symmetry_factor * ((8 * sp.pi**2 * kb * temp) / h**2) ** sp.Rational(3, 2)
				* sp.sqrt(np.prod(inertia)))

	@staticmethod
	def qvib(freqs, weights=None):
		''' Chorkendorff, I. & Niemantsverdriet, J. W. "Concepts of Modern Catalysis and Kinetics."
		Adsorption Journal Of The International Adsorption Society
		(Wiley, Weinheim, FRG, 2003). doi:10.1002/3527602658.		 page 89
		---> The equation used is respect the lowest occupied state, not the bottom of the potential energy curve.
		It also consider small frequencies, when h*v ~ kb*T (v=frequencies).
		The Zero Point Energy should be added to the energy as this qvib is to calculate the entropy (S),
		specific head (Cp), and pre-exponential factor of Arrhenius (A). '''
		freqs, weights = positive_weighted_frequencies(freqs, weights,)
		if freqs.size == 0:
			return sp.Integer(1)
		x_values = hc * freqs / (kb * temp)
		return sp.prod((1 - sp.exp(-x)) ** (-w) for x, w in zip(x_values, weights))

	@staticmethod
	def qelec(species):
		''' Chorkendorff, I. & Niemantsverdriet, J. W. "Concepts of Modern Catalysis and Kinetics."
		Adsorption Journal Of The International Adsorption Society
		(Wiley, Weinheim, FRG, 2003). doi:10.1002/3527602658.		 page 92
		>>> It is consider that the contribution of excited states is negligible at the working temperatures '''
		return sp.Integer(species.degeneracy)


class Energy:
	def __init__(self, model):
		self.model = model
		self.build()

	def build(self):
		print("\t... Generating entropic contribution ...", flush=True)
		Entropy(self.model)
		print("\t... Generating enthalpic contribution ...", flush=True)
		Enthalpy(self.model)
		print("\t... Generating Gibbs free energies ...", flush=True)
		self.build_gibbs()
		print("\t... Generating coverage interpolation ...", flush=True)
		Interpolation(self.model)
		print("\t... Thermodynamic properties completed.", flush=True)
		return self.model

	def build_gibbs(self):
		for species in self.model.species.values():
			thermo = species.thermo
			thermo.gibbs3d = thermo.enthalpy3d - temp * thermo.sentropy3d
			if species.kind.lower() == "molecule":
				thermo.gibbs2d = (thermo.enthalpy2d - temp * thermo.sentropy2d)
			else:
				thermo.gibbs2d = sp.Integer(0)

class Entropy:
	''' Chorkendorff, I. & Niemantsverdriet, J. W. "Concepts of Modern Catalysis and Kinetics."
	Adsorption Journal Of The International Adsorption Society
	(Wiley, Weinheim, FRG, 2003). doi:10.1002/3527602658.
	page 88 :: S = kb*ln(Q)+kb*T*diff(ln(Q), T)'''
	def __init__(self, model):
		self.model = model
		self.build()
	def build(self):
		for species in self.model.species.values():
			thermo = species.thermo
			kind = species.kind.lower()
			thermo.selec = self.electronic_entropy(species)
			# Common vibrational entropy.
			thermo.svib3d = self.vibrational_entropy(species.frequencies, species.vibrational_weights,)
			thermo.strans3d = sp.Integer(0)       # Initialise contributions.
			thermo.strans2d = sp.Integer(0)
			thermo.srot = sp.Integer(0)
			thermo.svib2d = sp.Integer(0)
			thermo.sentropy2d = sp.Integer(0)
			if kind == "molecule":
				thermo.strans3d = (self.translational_entropy_3d(species))
				thermo.strans2d = (self.translational_entropy_2d(species))
				thermo.srot = (self.rotational_entropy(species))
				thermo.svib2d = thermo.svib3d
			elif kind not in {"surface", "adsorbate"}:
				raise ValueError(f"{species.name}: unknown species kind {species.kind!r}")
			thermo.sentropy3d = (thermo.strans3d + thermo.srot + thermo.svib3d + thermo.selec)
			if kind == "molecule":
				thermo.sentropy2d = (thermo.strans2d + thermo.srot + thermo.svib2d + thermo.selec)

	@staticmethod
	def vibrational_entropy(freqs, weights=None):
		'''re-Formulation from explicit derivatives::
		 https://wiki.fysik.dtu.dk/ase/ase/thermochemistry/thermochemistry.html
		 harmonic oscillator '''
		freqs, weights = positive_weighted_frequencies(freqs, weights,)
		if freqs.size == 0:
			return sp.Integer(0)
		x_values = hc * freqs / (kb * temp)
		return kb * sp.Add(*[w * (x * sp.exp(-x) / (1 - sp.exp(-x)) - sp.log(1 - sp.exp(-x)))
							 for x, w in zip(x_values, weights)]) * JtoeV

	@staticmethod
	def translational_entropy_3d(species):
		'''re-Formulation from explicit derivatives::
		https://wiki.fysik.dtu.dk/ase/ase/thermochemistry/thermochemistry.html
		(Note that the translational component also includes components from the Stirling approximation)
		the Sackur-Tetrode equation for ideal gases'''
		q = species.thermo.qtrans3d
		return kb * (sp.log(q) + sp.Rational(5, 2)) * JtoeV

	@staticmethod
	def translational_entropy_2d(species):
		'''re-Formulation from explicit derivatives::
		 https://wiki.fysik.dtu.dk/ase/ase/thermochemistry/thermochemistry.html
		 (Note that the translational component also includes components from the Stirling approximation)'''
		q = species.thermo.qtrans2d
		return kb * (sp.log(q) + 1) * JtoeV

	@staticmethod
	def rotational_entropy(species):
		'''re-Formulation from explicit derivatives::
		https://wiki.fysik.dtu.dk/ase/ase/thermochemistry/thermochemistry.html'''
		if not species.inertia:
			return sp.Integer(0)
		qrot = species.thermo.qrot
		if species.linear:
			return (kb * (sp.log(qrot) + 1) * JtoeV)
		return (kb * (sp.log(qrot) + sp.Rational(3, 2)) * JtoeV)

	@staticmethod
	def electronic_entropy(species):
		'''re-Formulation from explicit derivatives::
		 https://wiki.fysik.dtu.dk/ase/ase/thermochemistry/thermochemistry.html'''
		return kb * sp.log(species.degeneracy) * JtoeV


class Enthalpy:
	""" C.J. Cramer. Essentials of Computational Chemistry, Second Edition. Wiley, 2004.
	and Raymand Chang, "PHYSICAL CHEMISTRY for Chemical and Biological Science", ISBN: 1-891389-06-8,
		page 91 :: H=[dCp/dT](T1,T2)    	H =  E + ZPE + integral(Cp, 0 --> T) """
	def __init__(self, model):
		self.model = model
		self.build()

	def build(self):
		for species in self.model.species.values():
			self.build_species(species)

	def build_species(self, species):
		thermo = species.thermo
		kind = species.kind.lower()
		freqs = species.frequencies
		weights = species.vibrational_weights
		thermo.zpe3d = self.zero_point_energy(freqs, weights,)	# Common vibrational contributions.
		thermo.energy_zpe = (species.energy0 + thermo.zpe3d)
		thermo.hvib3d = self.hvib(freqs, weights,)
		thermo.zpe2d = sp.Integer(0)		# Initialise contributions.
		thermo.hvib2d = sp.Integer(0)
		thermo.htrans3d = sp.Integer(0)
		thermo.htrans2d = sp.Integer(0)
		thermo.hrot = sp.Integer(0)
		thermo.hthermal2d = sp.Integer(0)
		thermo.enthalpy2d = sp.Integer(0)
		if kind == "molecule":
			thermo.htrans3d = self.htrans3d()
			thermo.htrans2d = self.htrans2d()
			thermo.hrot = self.hrot(species)
			thermo.zpe2d = thermo.zpe3d        # Shared internal vibrations.
			thermo.hvib2d = thermo.hvib3d
		thermo.cp3d = self.heat_capacity_3d(species)		# Heat capacities.
		thermo.cp2d = self.heat_capacity_2d(species)
		thermo.hthermal3d = (thermo.htrans3d + thermo.hrot + thermo.hvib3d)    # Total thermal contribution.
		thermo.enthalpy3d = (species.energy0 + thermo.zpe3d + thermo.hthermal3d)
		if kind == "molecule":    # 2D thermodynamics exclusively for molecules.
			thermo.hthermal2d = (thermo.htrans2d + thermo.hrot + thermo.hvib2d)
			thermo.enthalpy2d = (species.energy0 + thermo.zpe2d + thermo.hthermal2d)

	@staticmethod
	def zero_point_energy(freqs, weights=None):
		freqs, weights = positive_weighted_frequencies(freqs, weights,)
		if freqs.size == 0:
			return sp.Integer(0)
		return (sp.Rational(1, 2) * hc * np.dot(freqs, weights) * JtoeV)

	@staticmethod
	def hvib(freqs, weights=None):
		freqs, weights = positive_weighted_frequencies(freqs, weights,)
		total = sp.Integer(0)
		for freq, weight in zip(freqs, weights):
			x = hc * freq / (kb * temp)
			total += (weight * hc * freq * sp.exp(-x) / (1 - sp.exp(-x)))
		return total * JtoeV

	@staticmethod
	def htrans3d():
		return sp.Rational(5, 2) * kb * temp * JtoeV

	@staticmethod
	def htrans2d():
		return kb * temp * JtoeV

	@staticmethod
	def hrot(species):
		if not species.inertia:
			return sp.Integer(0)
		if species.linear:
			return kb * temp * JtoeV
		return sp.Rational(3, 2) * kb * temp * JtoeV

	@staticmethod
	def heat_capacity_3d(species):
		'''Hans Kuhn, Horst-Dieter Försterling, David Hennessey Waldeck, "Principles of Physical Chemistry"
		ISBN: 9780470089644, page 551 :: Cp=T*[dS/dT](N,P)
		Also, Cp = Cp_trans + Cp_rot + Cp_vib
		Later on to calculate H[T], Cp has to be integrated, which is very demanding in resources.
		For that reason, it is done by steps'''
		kind = species.kind.lower()
		cp = Enthalpy.vibrational_cp(species.frequencies, species.vibrational_weights,)
		if kind == "molecule":
			cp += Enthalpy.translational_cp_3d()
			cp += Enthalpy.rotational_cp(species)
		elif kind not in {"surface", "adsorbate"}:
			raise ValueError(f"{species.name}: unknown species kind {species.kind!r}")
		return cp

	@staticmethod
	def heat_capacity_2d(species):
		'''Hans Kuhn, Horst-Dieter Försterling, David Hennessey Waldeck, "Principles of Physical Chemistry"
			ISBN: 9780470089644, page 551 :: Cp=T*[dS/dT](N,P)  Also, Cp = Cp_trans + Cp_rot + Cp_vib
			Later on to calculate H[T], Cp has to be integrated, which is very demanding in resources.
			For that reason, it is done by steps
			Heat capacity of a molecular species constrained to two-dimensional translation '''
		kind = species.kind.lower()
		if kind == "molecule":
			return (species.thermo.cp3d - Enthalpy.translational_cp_3d() + Enthalpy.translational_cp_2d())
		elif kind in {"surface", "adsorbate"}:
			return sp.Integer(0)
		else:
			raise ValueError(f"{species.name}: unknown species kind {species.kind!r}")

	@staticmethod
	def translational_cp_3d():
		return sp.Rational(5, 2) * kb * JtoeV

	@staticmethod
	def translational_cp_2d():
		return kb * JtoeV

	@staticmethod
	def rotational_cp(species):
		if not species.inertia:
			return sp.Integer(0)
		if species.linear:
			return kb * JtoeV
		return sp.Rational(3, 2) * kb * JtoeV

	@staticmethod
	def vibrational_cp(freqs, weights=None):
		freqs, weights = positive_weighted_frequencies(freqs, weights,)
		if freqs.size == 0:
			return sp.Integer(0)
		x_values = hc * freqs / (kb * temp)
		return kb * sp.Add(*[w * x**2 * sp.exp(-x) / (1 - sp.exp(-x))**2 for x, w in zip(x_values, weights)]) * JtoeV

class Interpolation:
	def __init__(self, model):
		self.model = model
		self.build()

	def build(self):
		for species in self.model.species.values():
			#print(f"\t   Processing {species.name}: {len(species.coverage_model)} coverage points", flush=True,)
			self.build_species(species)
			#print(f"\t\t   Completed {species.name}", flush=True)

	def build_species(self, species):
		thermo = species.thermo
		thermo.coverage_rows.clear()
		if not species.coverage_model:
			thermo.energy0_theta = sp.sympify(species.energy0)
			thermo.energy_zpe_theta = thermo.energy_zpe
			thermo.q3d_theta = thermo.q3d
			thermo.gibbs3d_theta = thermo.gibbs3d
			return
		points = sorted(species.coverage_model, key=lambda point: point.coverage,)
		theta_values = []
		q3d_values = []
		gibbs3d_values = []
		for point in points:
			theta_values.append(point.coverage)
			q3d, enthalpy, entropy, gibbs3d = self.build_point(species, point,)
			q3d_values.append(q3d)
			gibbs3d_values.append(gibbs3d)
			thermo.coverage_rows.append((point.coverage, point.energy0,	q3d, enthalpy, entropy,	gibbs3d,))
		thermo.energy0_theta = self.interpolate(theta_values, [point.energy0 for point in points])
		thermo.energy_zpe_theta = self.interpolate(theta_values, [point.energy0 + Enthalpy.zero_point_energy(
			point.frequencies, point.vibrational_weights,) for point in points],)
		thermo.q3d_theta = sp.exp(self.interpolate(theta_values, [sp.log(q) for q in q3d_values], ))
		thermo.gibbs3d_theta = self.interpolate(theta_values, gibbs3d_values)

	@staticmethod
	def build_point(species, point):
		freqs = point.frequencies
		weights = point.vibrational_weights
		q3d = (species.thermo.qelec * PartitionFunctions.qvib(freqs, weights))
		enthalpy = (point.energy0 + Enthalpy.zero_point_energy(freqs, weights) + Enthalpy.hvib(freqs, weights))
		entropy = (species.thermo.selec + Entropy.vibrational_entropy(freqs, weights))
		gibbs = enthalpy - temp * entropy
		return q3d, enthalpy, entropy, gibbs

	@staticmethod
	def interpolate(theta_values, values, degree=2):
		"""Symbolic polynomial regression with numerical coverage weights."""
		theta_values = np.asarray(theta_values, dtype=float)
		if len(theta_values) != len(values):
			raise ValueError("Inconsistent coverage and property arrays.")
		if len(theta_values) == 0:
			raise ValueError("No coverage points provided.")
		if not np.all(np.isfinite(theta_values)):
			raise ValueError("Non-finite coverage points.")
		if len(np.unique(theta_values)) != len(theta_values):
			raise ValueError("Duplicate coverage points.")
		if len(theta_values) == 1:
			return sp.sympify(values[0])
		degree = min(degree, len(theta_values) - 1)	# Reduce polynomial degree when insufficient data are available.
		matrix = np.vander(theta_values, N=degree + 1, increasing=True,)	# Construct the Vandermonde matrix.
		weights = np.linalg.pinv(matrix)	# Numerical least-squares weights.
		coefficients = []	# Construct symbolic polynomial coefficients.
		for row in weights:
			coefficient = sp.Add(*(sp.Float(float(weight)) * sp.sympify(value) for weight, value in zip(row, values)))
			coefficients.append(coefficient)
		# Construct the symbolic coverage-dependent polynomial.
		return sp.Add(*(coefficient * cov ** power for power, coefficient in enumerate(coefficients)))


