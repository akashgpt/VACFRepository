"""Reference-fluid tests of the Fortran 2PT-MF core: Lennard-Jones argon (exact entropy known) and a pure-MgSiO3 melt (published value).

Conceptually: the core turns a velocity autocorrelation (VACF) into an entropy.  Each fixture in ``tests/fixtures`` is the thinned VACF
handoff (plus N, T, V, masses) of one fluid, so the core can be rebuilt and rerun in seconds without any trajectory.  Three kinds of check:

* regression: the core's total entropy on the stored fixture equals the recorded number (any change of the core's numbers shows here);
* physics: the LJ entropy is compared with the Johnson-Zollweg-Gubbins (JZG) equation of state (``tests/lj_eos_jzg.py``, itself checked
  here against the 48 values printed in Lin, Blanco & Goddard 2003 Table III), and the MgSiO3 value with Gilmore & Stixrude 2026;
* sum rule and ideal-gas reference: the spectrum integrates to 1 per degree of freedom, and the core's ideal-gas term equals an
  independent Sackur-Tetrode evaluation.

Provenance, thinning and expected numbers are in ``tests/fixtures/REFERENCE_FLUIDS.md`` and in ``FIXTURES`` below.  Tests that build the
core need ``gfortran`` and are skipped without it (the equation-of-state and fixture-integrity tests always run).

Gas-like LJ state (rho* = 0.05, T* = 1.8): the memory-function tail match has NO root there (the Broyden solve does not converge), so
the recorded 14.243 is NOT a memory-function result: it is the core's Lorentzian-limit value (Lin's gas model with the closed-form gas
weight), taken from the last iterate of an unconverged solve in a print-only rebuild.  It is asserted as a regression number and to lie
ABOVE the exact entropy (a hard-sphere gas cannot carry the LJ attraction; Lin's own 2PT is high too).  The stock core produces no
accepted number there; that is asserted separately.  A code change that makes the tail match converge or fail loudly must update both
tests knowingly (see tests/fixtures/REFERENCE_FLUIDS.md).
"""

import gzip
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "tests"))
import lj_eos_jzg as eos  # noqa: E402  (test helper: JZG equation of state)
from build_fortran_handoff import build_adapter  # noqa: E402
from run_fortran_handoff import run_core  # noqa: E402

_trapezoid = getattr(np, "trapezoid", None) or np.trapz  # NumPy >= 2.0 renamed trapz (alias removed in 2.4)
FIXTURE_DIR = HERE / "tests" / "fixtures"
UPSTREAM = HERE.parent  # VACFRepository root holding main.f, P1, const.inc and the Fortran sources
HAS_GFORTRAN = shutil.which("gfortran") is not None
CORE_COLUMNS = ("gas2", "gasm", "solid", "solid_over_1mfg", "fgas_unwtd_mean", "solidpure", "ideal", "minus_excess", "total", "total_J_g_K")

# Recorded on 2026-11-10 (gfortran, flags of the core makefile; Stellar, ALCHEMY_env Python).  "total"/"ideal" in k_B/atom as printed by
# the core (5 decimals); "fg" = UNWEIGHTED mean of the species gas fractions (core column fgas_unwtd_mean; f_g itself for one
# species); "exact" = JZG at the run's own T and V (LJ only).  See REFERENCE_FLUIDS.md.
FIXTURES = {
	"gas": {"file": "lj_gas_rho0.05_T1.8.handoff.gz"},
	"dense": {"file": "lj_dense_rho0.70_T1.8.handoff.gz"},
	"liquid": {"file": "lj_liquid_rho0.85_T0.9.handoff.gz"},
	"mgsio3": {"file": "mgsio3_gs26_4000K.handoff.gz"},
}
EXPECTED = {
	"gas": {"total": 14.24302, "fg": 0.93408},  # NOT a memory-function value: Lorentzian-limit number from an unconverged tail solve, print-only rebuild
	"dense": {"total": 9.58541, "fg": 0.49858},
	"liquid": {"total": 6.89686, "fg": 0.29322},
	"mgsio3": {"total": 11.13547, "fg": 0.26903},
}
REGRESSION_TOLERANCE = 2.e-4  # k_B/atom; the core prints 5 decimals, gfortran/libm differences are far below this

# Lin, Blanco & Goddard 2003 Table III, "MBWR EOS" rows (journal p. 11799), fluid states; columns T* = 1.8, 1.4, 1.1, 0.9 for rho* = 0.05, 0.40, 0.70, 0.85
LIN_RHOS, LIN_TEMPS = (0.05, 0.40, 0.70, 0.85), (1.8, 1.4, 1.1, 0.9)
LIN_P = ((0.083, 0.061, 0.043, 0.031), (0.541, 0.205, -0.038, -0.181), (2.482, 1.291, 0.345, -0.315), (6.050, 4.100, 2.521, 1.372))
LIN_E = ((2.351, 1.715, 1.213, 0.847), (0.101, -0.656, -1.324, -1.928), (-1.717, -2.544, -3.169, -3.608), (-2.402, -3.340, -4.051, -4.570))
LIN_S = ((14.071, 13.671, 13.267, 12.900), (11.138, 10.662, 10.122, 9.513), (9.510, 8.990, 8.487, 8.046), (8.582, 7.992, 7.420, 6.899))

# Argon mapping of Lin et al. 2003 (Sec. III): eps = 0.238 kcal/mol, sigma = 3.405 A
EPS_EV, SIGMA_ANGSTROM, MASS_AMU, KB_EV = 0.238 * 0.0433641153087705, 3.405, 39.948, 8.617333262e-5
H_SI, KB_SI, NA_SI = 6.62607015e-34, 1.380649e-23, 6.02214076e23  # CODATA 2018 (exact SI)
C_CM_S = 2.99792458e10


def read_fixture(key: str) -> str:
	"""Return the decompressed handoff text of one fixture.

	Args:
		key: Key of ``FIXTURES``.

	Returns:
		The ``VACF_HANDOFF_V1`` text.
	"""
	return gzip.decompress((FIXTURE_DIR / FIXTURES[key]["file"]).read_bytes()).decode()


def handoff_metadata(text: str) -> dict:
	"""Parse temperature, volume and species of a handoff.

	Args:
		text: Handoff text.

	Returns:
		Dict with T (K), V (A^3), species list of (label, count, mass in g/mol) and the lag count and spacing (fs).
	"""
	lines = text.splitlines()
	nspecies, atoms, lags, spacing, temperature, volume = lines[1].split()
	species = [(row.split()[0], int(row.split()[1]), float(row.split()[2])) for row in lines[2:2 + int(nspecies)]]
	return {"T": float(temperature), "V": float(volume), "species": species, "lags": int(lags), "spacing_fs": float(spacing), "atoms": int(atoms)}


def ideal_entropy_independent(meta: dict) -> float:
	"""Sackur-Tetrode entropy per atom (k_B) of the ideal mixture of the handoff's species, with CODATA 2018 constants.

	Args:
		meta: Output of ``handoff_metadata``.

	Returns:
		sum_s x_s [5/2 + ln(V / (N_s Lambda_s^3))].
	"""
	total = sum(count for _, count, _ in meta["species"])
	result = 0.
	for _, count, mass in meta["species"]:
		wavelength = H_SI / math.sqrt(2. * math.pi * mass * 1.e-3 / NA_SI * KB_SI * meta["T"])
		result += count / total * (2.5 + math.log(meta["V"] * 1.e-30 / (count * wavelength**3)))
	return result


def lj_exact_entropy(meta: dict) -> float:
	"""Exact total entropy per atom (k_B) of the full LJ fluid at the handoff's own T and V (argon mapping of Lin et al.).

	Args:
		meta: Output of ``handoff_metadata`` of a one-species LJ fixture.

	Returns:
		JZG equation-of-state entropy.
	"""
	t_star = KB_EV * meta["T"] / EPS_EV
	rho_star = meta["atoms"] * SIGMA_ANGSTROM**3 / meta["V"]
	return eos.ideal_gas_entropy(t_star, rho_star, SIGMA_ANGSTROM, EPS_EV / KB_EV, MASS_AMU) + eos.lj_properties(t_star, rho_star)["s_ex"]


def relax_legacy_pauses(build_dir: Path, report: dict) -> None:
	"""Recompile a build with every ``pause`` of broydn.f turned into a print (the print-only route the 2PT pipelines use).

	Args:
		build_dir: Build directory made by ``build_adapter``.
		report: Its dependency report (holds the compile command).
	"""
	source = (build_dir / "broydn.f").read_text()
	patched, count = re.subn(r"pause '", "print *,'", source)
	if count != 3:
		raise ValueError("Upstream broydn.f changed: expected exactly three legacy pauses")
	(build_dir / "broydn.f").write_text(patched)
	subprocess.run(report["compile_command"], cwd=build_dir, check=True, capture_output=True)


def entropy_row(build_dir: Path) -> dict:
	"""Read the core's final system entropy row (k_B/atom).

	Args:
		build_dir: Build directory after a run.

	Returns:
		Dict keyed by ``CORE_COLUMNS``.
	"""
	lines = (build_dir / "vacfout").read_text().splitlines()
	header = next(index for index, line in enumerate(lines) if "Entropy (Nk)" in line)
	return dict(zip(CORE_COLUMNS, (float(value) for value in lines[header + 1].split())))


def sum_rule(build_dir: Path, column: int) -> float:
	"""Integral of the core's VDOS over frequency, per degree of freedom (1 for a normalized VACF).

	Args:
		build_dir: Build directory after a run.
		column: 1-based species column of ``vdos.txt`` (column 0 is the frequency in cm^-1).

	Returns:
		trapezoid( 4 z_raw df ) with df in fs^-1.
	"""
	table = np.loadtxt(build_dir / "vdos.txt")
	return float(_trapezoid(4. * table[:, column], table[:, 0] * C_CM_S * 1.e-15))


class EquationOfStateTests(unittest.TestCase):
	"""The JZG helper must reproduce the MBWR values printed by Lin et al. (needs no compiler)."""

	def test_matches_lin_table_iii(self) -> None:
		"""48 printed P*, E*, S* values (3 decimals) are reproduced to 2e-3 (measured worst 7e-4)."""
		for i, rho in enumerate(LIN_RHOS):
			for j, temperature in enumerate(LIN_TEMPS):
				point = eos.lj_properties(temperature, rho)
				entropy = eos.ideal_gas_entropy(temperature, rho) + point["s_ex"]
				for ours, printed, name in ((point["p"], LIN_P[i][j], "P"), (point["e_tot"], LIN_E[i][j], "E"), (entropy, LIN_S[i][j], "S")):
					self.assertAlmostEqual(ours, printed, delta=2.e-3, msg=f"{name}* at rho*={rho}, T*={temperature}")


class FixtureIntegrityTests(unittest.TestCase):
	"""Fixture headers are what the manifest says (needs no compiler; the bytes themselves are guarded by git and the regression test)."""

	def test_headers(self) -> None:
		"""Species, atom counts and the rewritten lag/spacing are what the manifest says; each fixture stays below 100 kB."""
		expected = {"gas": (1, 2048, 2500, 64.), "dense": (1, 2048, 2000, 40.), "liquid": (1, 2048, 500, 8.), "mgsio3": (3, 6860, 500, 2.)}
		for key, (nspecies, atoms, lags, spacing) in expected.items():
			meta = handoff_metadata(read_fixture(key))
			self.assertEqual((len(meta["species"]), meta["atoms"], meta["lags"], meta["spacing_fs"]), (nspecies, atoms, lags, spacing), key)
			self.assertLess((FIXTURE_DIR / FIXTURES[key]["file"]).stat().st_size, 100000, key)


@unittest.skipUnless(HAS_GFORTRAN, "gfortran not available: the core cannot be built")
class CoreReferenceFluidTests(unittest.TestCase):
	"""Build the core once per fixture, run it, and check regression, physics, sum rule and ideal-gas term."""

	@classmethod
	def setUpClass(cls) -> None:
		"""Build and run all four fixtures (gas also with the legacy pause relaxed) in one private temporary directory."""
		cls.temporary = tempfile.TemporaryDirectory(prefix="reference_fluids_test_", dir=HERE)
		cls.runs = {}
		for key in FIXTURES:
			build = Path(cls.temporary.name) / key
			meta, stock = cls.build_and_run(key, build)
			run = {"build": build, "meta": meta, "stock": stock}
			if key == "gas":  # the stock core stops with a legacy PAUSE here: keep that receipt, then run a fresh print-only build
				build = Path(cls.temporary.name) / "gas_print_only"
				_, run["relaxed"] = cls.build_and_run(key, build, relax=True)
				run["build"] = build
			run["row"] = entropy_row(run["build"]) if "Entropy (Nk)" in (run["build"] / "vacfout").read_text() else None
			cls.runs[key] = run

	@staticmethod
	def build_and_run(key: str, build: Path, relax: bool = False) -> tuple[dict, dict]:
		"""Build the core from one fixture in a fresh directory and run it once (the core refuses to overwrite its outputs).

		Args:
			key: Key of ``FIXTURES``.
			build: New build directory.
			relax: Turn the legacy pauses of broydn.f into prints before running.

		Returns:
			The handoff metadata and the ``run_core`` receipt.
		"""
		handoff = build.parent / f"{build.name}.txt"
		handoff.write_text(read_fixture(key))
		report = build_adapter(UPSTREAM, handoff, build, damping_fs=None)
		if relax:
			relax_legacy_pauses(build, report)
		return handoff_metadata(handoff.read_text()), run_core(build, 300.)

	@classmethod
	def tearDownClass(cls) -> None:
		"""Remove only this class's temporary directory."""
		cls.temporary.cleanup()

	def completed(self, key: str) -> dict:
		"""Return the run receipt that produced the recorded entropy (stock run, or the print-only rerun for the gas state)."""
		run = self.runs[key]
		return run.get("relaxed", run["stock"])

	def test_cores_finish_with_finite_entropy(self) -> None:
		"""Exit 0, no PAUSE, finite VDOS and entropy row for every fixture (the stock gas run is excluded, see its own test)."""
		for key in FIXTURES:
			receipt = self.completed(key)
			self.assertEqual(receipt["returncode"], 0, key)
			self.assertFalse(receipt["legacy_pause_seen"], key)
			self.assertTrue(receipt["finite_vdos"] and receipt["finite_entropy"], key)

	def test_regression_total_entropy(self) -> None:
		"""Core total entropy and unweighted mean gas fraction equal the recorded values (tolerance 2e-4 k_B/atom; 1e-4 on f_g)."""
		for key, expected in EXPECTED.items():
			row = self.runs[key]["row"]
			self.assertAlmostEqual(row["total"], expected["total"], delta=REGRESSION_TOLERANCE, msg=key)
			self.assertAlmostEqual(row["fgas_unwtd_mean"], expected["fg"], delta=1.e-4, msg=key)

	def test_lj_liquid_and_dense_agree_with_exact_entropy(self) -> None:
		"""Memory-function entropy minus JZG: liquid within +-0.03 (measured -0.001), dense in [+0.04, +0.11] (measured +0.076).

		The LJ model is classical while the core weights the solid part quantum-mechanically (a ~0.03 effect), so the window is not tighter.
		"""
		liquid = self.runs["liquid"]["row"]["total"] - lj_exact_entropy(self.runs["liquid"]["meta"])
		dense = self.runs["dense"]["row"]["total"] - lj_exact_entropy(self.runs["dense"]["meta"])
		self.assertAlmostEqual(liquid, 0., delta=0.03)
		self.assertGreater(dense, 0.04)
		self.assertLess(dense, 0.11)

	def test_gas_like_recorded_value_lies_above_exact_entropy(self) -> None:
		"""The recorded gas-like value (14.243, see the module docstring) is ABOVE exact by +0.172 (window [+0.12, +0.22]).

		This is a statement about the Lorentzian-limit value the core returns when its tail match has no root, not about the memory-function
		route.  A hard-sphere gas cannot carry the LJ attraction (exact excess entropy -0.113); Lin's own 2PT numbers are high too (+0.10 to
		+0.22).  If the code changes what it returns at this state, update this test knowingly.
		"""
		difference = self.runs["gas"]["row"]["total"] - lj_exact_entropy(self.runs["gas"]["meta"])
		self.assertGreater(difference, 0.12)
		self.assertLess(difference, 0.22)

	def test_stock_core_gives_no_accepted_number_at_the_gas_like_state(self) -> None:
		"""Known limitation: the unmodified core does not converge its tail match at the gas-like state and yields no accepted entropy.

		Keyed on the outcome (run not accepted, no finite entropy row), not on the legacy PAUSE text, so a warning added to the Fortran
		source does not break it.  If the stock core starts to return a number here (converged or with a printed warning), this test
		fails: record the new behavior and revisit the gas fixture and ``relax_legacy_pauses``.
		"""
		stock = self.runs["gas"]["stock"]
		self.assertFalse(stock["accepted"])
		self.assertFalse(stock["finite_entropy"])

	def test_spectrum_sum_rule(self) -> None:
		"""Every species' VDOS integrates to 1 per degree of freedom (measured worst 4.2e-4, dense state thinned 5x; tolerance 1e-3)."""
		for key, run in self.runs.items():
			for column in range(1, len(run["meta"]["species"]) + 1):
				self.assertAlmostEqual(sum_rule(run["build"], column), 1., delta=1.e-3, msg=f"{key} species {column}")

	def test_ideal_gas_term_is_sackur_tetrode(self) -> None:
		"""The core's ideal-gas entropy equals an independent Sackur-Tetrode (CODATA 2018) evaluation to 1e-4 (CODATA 2004 differs by 2e-6)."""
		for key, run in self.runs.items():
			self.assertAlmostEqual(run["row"]["ideal"], ideal_entropy_independent(run["meta"]), delta=1.e-4, msg=key)

	def test_mgsio3_agrees_with_gilmore_stixrude(self) -> None:
		"""Pure MgSiO3 at 4000 K, 12.63 A^3/atom, 1 ps cutoff: ion entropy within the published error of Gilmore & Stixrude 2026.

		Their Extended Data Table 2 (PBEsol, 135 atoms) gives 11.03 +- 0.24 k_B/atom; our i21-MLP leaf gives 11.13 (full-resolution 1 ps
		value 11.132, plateau 11.119-11.145 over 0.5-4 ps).  This checks the three-species route, not the MLP.
		"""
		self.assertAlmostEqual(self.runs["mgsio3"]["row"]["total"], 11.03, delta=0.24)


if __name__ == "__main__":
	unittest.main(verbosity=2)
