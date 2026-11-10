"""Controls for the per-species cutoff/damping handling of the handoff builder."""

import math
from pathlib import Path
import tempfile
import unittest

from build_fortran_handoff import apply_species_damping, build_adapter, read_cutoff_trailer


def handoff_text(trailer: str = "") -> str:
	"""Build a small two-species handoff: 8 lag intervals of 0.5 fs (so the core damping time is 4 fs).

	Args:
		trailer: Optional last line (the frontend's plateau-mode cutoff trailer).

	Returns:
		Handoff file text; the species H and N carry distinct decaying VACFs.
	"""
	lines = ["VACF_HANDOFF_V1", "2 4 8 0.5 300 1000", "H 2 1.0 1.0 1.0 1.0 1.0", "N 2 14.0 1.0 1.0 1.0 1.0"]
	for index in range(9):
		total = [1. / (1 + index), 1. / (1 + 2 * index)]
		axes = [value for species in total for value in (species, 0.5 * species, 0.25 * species)]
		lines.append(" ".join([f"{0.5 * index:.17g}", *(f"{value:.17g}" for value in total + axes)]))
	return "\n".join(lines + ([trailer] if trailer else [])) + "\n"


class CutoffDampingTests(unittest.TestCase):
	"""Per-species damping must equal a direct Gaussian and leave fixed handoffs alone."""

	def setUp(self) -> None:
		"""Write a fixed and a plateau-style handoff into a private temporary directory."""
		self.temporary = tempfile.TemporaryDirectory(prefix="builder_test_", dir=Path(__file__).parent)
		self.directory = Path(self.temporary.name)
		self.fixed = self.directory / "fixed.txt"
		self.fixed.write_text(handoff_text())
		self.plateau = self.directory / "plateau.txt"
		self.plateau.write_text(handoff_text("# CUTOFF_FS H=2 N=4"))

	def tearDown(self) -> None:
		"""Remove only this test's temporary directory."""
		self.temporary.cleanup()

	def test_trailer_is_read_only_when_present(self) -> None:
		"""A fixed-cutoff handoff has no trailer; a plateau one yields the per-species fs values."""
		self.assertIsNone(read_cutoff_trailer(self.fixed))
		self.assertEqual(read_cutoff_trailer(self.plateau), {"H": 2., "N": 4.})

	def test_species_damping_equals_direct_gaussian(self) -> None:
		"""Pre-multiplied VACF times the core's exp(-ln10 (t/D)^2) equals exp(-ln10 (t/c_s)^2); a cutoff equal to D changes nothing."""
		text = apply_species_damping(self.plateau, {"H": 2., "N": 4.}, 4.)
		original = handoff_text("# CUTOFF_FS H=2 N=4").splitlines()
		for new, old in zip(text.splitlines()[4:13], original[4:13]):
			time = float(old.split()[0])
			self.assertEqual(new.split()[0], old.split()[0])  # time column text untouched
			new_values, old_values = [float(v) for v in new.split()[1:]], [float(v) for v in old.split()[1:]]
			core = math.exp(-math.log(10.) * (time / 4.)**2)
			# columns: total H, total N, then (x, y, z) of H and of N
			for column, cutoff in ((0, 2.), (2, 2.), (3, 2.), (4, 2.), (1, 4.), (5, 4.), (6, 4.), (7, 4.)):
				self.assertAlmostEqual(new_values[column] * core, old_values[column] * math.exp(-math.log(10.) * (time / cutoff)**2), delta=1.e-15)
			self.assertEqual(new_values[1], old_values[1])  # N has cutoff = D: factor exactly 1
		self.assertEqual(text.splitlines()[-1], "# CUTOFF_FS H=2 N=4")

	def test_tiny_values_are_zeroed_and_bad_trailers_rejected(self) -> None:
		"""A species cut far below D is zero beyond ~1e-250 (no denormals in the core); mismatched trailers fail."""
		text = apply_species_damping(self.plateau, {"H": 0.1, "N": 4.}, 4.)
		self.assertEqual(float(text.splitlines()[12].split()[1]), 0.)
		with self.assertRaises(ValueError):
			apply_species_damping(self.plateau, {"H": 2., "X": 4.}, 4.)
		with self.assertRaises(ValueError):
			apply_species_damping(self.plateau, {"H": 5., "N": 4.}, 4.)

	def test_damping_argument_rules(self) -> None:
		"""A handoff with per-species cutoffs refuses a second, explicit damping."""
		with self.assertRaises(ValueError):
			build_adapter(self.directory / "no_upstream", self.plateau, self.directory / "build", damping_fs=500.)


if __name__ == "__main__":
	unittest.main(verbosity=2)
