"""Artifact-validation controls for the isolated legacy core runner."""

from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from run_fortran_handoff import finite_table_complete, run_core


class CoreRunnerTests(unittest.TestCase):
	"""Reject incomplete and misleading legacy-core process outcomes."""

	def setUp(self) -> None:
		"""Create a complete small handoff/build fixture for each control."""
		self.temporary = tempfile.TemporaryDirectory(prefix="core_runner_test_", dir=Path(__file__).parent)
		self.build_dir = Path(self.temporary.name) / "build"
		self.build_dir.mkdir()
		(self.build_dir / "main_handoff").write_text("fixture")
		(self.build_dir / "P1").write_text("logical, parameter :: solid = .FALSE.\n")
		(self.build_dir / "core_handoff.txt").write_text("VACF_HANDOFF_V1\n1 2 8 0.1 1000 1000\n")
		self.write_complete_outputs()

	def tearDown(self) -> None:
		"""Remove only this test-owned temporary build directory."""
		self.temporary.cleanup()

	def write_complete_outputs(self) -> None:
		"""Write exactly four finite frequency rows and a final entropy row."""
		rows = "\n".join(f"{float(index)} 1.0" for index in range(4)) + "\n"
		(self.build_dir / "vdos.txt").write_text(rows)
		(self.build_dir / "vgas.txt").write_text(rows)
		(self.build_dir / "vacfout").write_text("Entropy (Nk)\n0 0 0 0 0 0 0 0 0 0\n")

	def run_with(self, completed: subprocess.CompletedProcess | None = None,
		timeout: subprocess.TimeoutExpired | None = None) -> dict:
		"""Execute the runner with a deterministic subprocess result.

		Args:
			completed: Normal mocked subprocess result.
			timeout: Mocked timeout result, if applicable.

		Returns:
			The runner receipt.
		"""
		if timeout is not None:
			with patch("run_fortran_handoff.subprocess.run", side_effect=timeout):
				return run_core(self.build_dir, 1.)
		with patch("run_fortran_handoff.subprocess.run", return_value=completed):
			return run_core(self.build_dir, 1.)

	def test_rejects_nonzero_exit_despite_finite_artifacts(self) -> None:
		"""A nonzero process result never becomes an accepted entropy result."""
		report = self.run_with(completed=subprocess.CompletedProcess([], 7, "", ""))
		self.assertTrue(report["finite_vdos"])
		self.assertTrue(report["finite_entropy"])
		self.assertFalse(report["accepted"])

	def test_rejects_nan_in_late_vdos_row(self) -> None:
		"""One good leading spectral row cannot hide a later nonfinite row."""
		(self.build_dir / "vdos.txt").write_text("0 1\n1 1\n2 1\n3 nan\n")
		self.assertFalse(finite_table_complete(self.build_dir / "vdos.txt", 2, 4))
		report = self.run_with(completed=subprocess.CompletedProcess([], 0, "", ""))
		self.assertFalse(report["finite_vdos"])
		self.assertFalse(report["accepted"])

	def test_timeout_bytes_are_diagnostic_not_a_type_error(self) -> None:
		"""Timed-out byte output remains safely inspectable for legacy markers."""
		error = subprocess.TimeoutExpired([], 1., output=b"partial output", stderr=b"partial error")
		report = self.run_with(timeout=error)
		self.assertTrue(report["timed_out"])
		self.assertEqual(report["stdout"], "partial output")
		self.assertEqual(report["stderr"], "partial error")
		self.assertFalse(report["accepted"])

	def test_rejects_legacy_pause_even_with_zero_exit(self) -> None:
		"""A PAUSE marker invalidates otherwise complete-looking output."""
		report = self.run_with(completed=subprocess.CompletedProcess([], 0, "PAUSE legacy root", ""))
		self.assertTrue(report["legacy_pause_seen"])
		self.assertFalse(report["accepted"])

	def test_labels_tail_match_fallback_per_species(self) -> None:
		"""A species without a tail-match root is reported as a Lorentzian-limit fallback, never as memory function."""
		(self.build_dir / "core_handoff.txt").write_text("VACF_HANDOFF_V1\n2 2 8 0.1 1000 1000\nMg 1 24.3 1 1 1 1\nSi 1 28.1 1 1 1 1\n")
		stdout = ("TAILMATCH species  1 Mg Bg_fs-2   2.97e-02 residual_rel   8.9E-07 maxits  0\n"
			"WARNING_TAILMATCH_NO_ROOT species  2 Si cutoff_fs 4000.000 Bg_fs-2 4.95e+04 : no tail-match root\n"
			"TAILMATCH species  2 Si Bg_fs-2   4.95e+04 residual_rel   1.6E-01 maxits  1\n")
		report = self.run_with(completed=subprocess.CompletedProcess([], 0, stdout, ""))
		self.assertEqual(report["tailmatch"]["Mg"]["status"], "memory_function")
		self.assertEqual(report["tailmatch"]["Si"]["status"], "lorentzian_limit_fallback")
		self.assertAlmostEqual(report["tailmatch"]["Si"]["residual_rel"], 0.16)
		self.assertEqual(report["fallback_species"], ["Si"])


if __name__ == "__main__":
	unittest.main(verbosity=2)
