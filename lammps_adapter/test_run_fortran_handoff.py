"""Artifact-validation controls for the isolated legacy core runner."""

from contextlib import redirect_stderr, redirect_stdout
import io
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from run_fortran_handoff import finite_table_complete, main, run_core


def floating_point_note(*flags: str) -> str:
	"""Return the end-of-run note the gfortran runtime writes to stderr, naming the given flags."""
	return "Note: The following floating-point exceptions are signalling: " + " ".join(flags) + "\n"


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

	def run_command(self, completed: subprocess.CompletedProcess) -> tuple[int, str, str]:
		"""Execute the command-line entry point with a deterministic subprocess result.

		Args:
			completed: Mocked subprocess result.

		Returns:
			Exit status (0 when the command returns normally), printed stdout and printed stderr.
		"""
		status, out, err = 0, io.StringIO(), io.StringIO()
		arguments = ["run_fortran_handoff.py", "--build-dir", str(self.build_dir)]
		with patch("run_fortran_handoff.subprocess.run", return_value=completed), patch("sys.argv", arguments), \
				redirect_stdout(out), redirect_stderr(err):
			try:
				main()
			except SystemExit as error:
				status = error.code
		return status, out.getvalue(), err.getvalue()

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

	def test_no_note_is_accepted_without_notes(self) -> None:
		"""A clean run is accepted with no flags, no failed checks and no soft notes, and prints no note line."""
		completed = subprocess.CompletedProcess([], 0, "", "")
		report = self.run_with(completed=completed)
		self.assertTrue(report["accepted"])
		self.assertFalse(report["floating_point_exception_seen"])
		self.assertEqual(report["floating_point_flags"], [])
		self.assertEqual(report["failed_checks"], [])
		self.assertEqual(report["soft_notes"], [])
		status, out, _ = self.run_command(completed)
		self.assertEqual(status, 0)
		self.assertNotIn("Note (soft check", out)

	def test_underflow_and_denormal_note_is_soft(self) -> None:
		"""An underflow and denormal note with complete finite output is accepted, exits 0 and is reported as a soft check."""
		completed = subprocess.CompletedProcess([], 0, "", floating_point_note("IEEE_UNDERFLOW_FLAG", "IEEE_DENORMAL"))
		report = self.run_with(completed=completed)
		self.assertTrue(report["accepted"])
		self.assertTrue(report["floating_point_exception_seen"])  # the field keeps its meaning: any note
		self.assertEqual(report["floating_point_flags"], ["IEEE_DENORMAL", "IEEE_UNDERFLOW_FLAG"])
		self.assertEqual(report["failed_checks"], [])
		self.assertEqual(report["soft_notes"], ["IEEE_DENORMAL was raised.", "IEEE_UNDERFLOW_FLAG was raised."])
		self.assertEqual(json.loads((self.build_dir / "run_report.json").read_text())["soft_notes"], report["soft_notes"])
		status, out, err = self.run_command(completed)
		self.assertEqual(status, 0)
		self.assertEqual(err, "")
		lines = out.splitlines()
		self.assertIn("Note (soft check, run accepted): IEEE_DENORMAL was raised.", lines)
		self.assertIn("Note (soft check, run accepted): IEEE_UNDERFLOW_FLAG was raised.", lines)

	def test_flag_classification(self) -> None:
		"""Soft: underflow and denormal. Hard: invalid, divide by zero, overflow, inexact. Written literally, not read from the module."""
		soft = ["IEEE_UNDERFLOW_FLAG", "IEEE_DENORMAL"]
		hard = ["IEEE_INVALID_FLAG", "IEEE_DIVIDE_BY_ZERO", "IEEE_OVERFLOW_FLAG", "IEEE_INEXACT_FLAG"]
		for flag in soft:
			with self.subTest(flag=flag):
				report = self.run_with(completed=subprocess.CompletedProcess([], 0, "", floating_point_note(flag)))
				self.assertTrue(report["accepted"])
				self.assertEqual(report["soft_notes"], [f"{flag} was raised."])
		for flag in hard:
			with self.subTest(flag=flag):
				report = self.run_with(completed=subprocess.CompletedProcess([], 0, "", floating_point_note(flag)))
				self.assertFalse(report["accepted"])
				self.assertEqual(report["failed_checks"], [f"hard floating-point flag ({flag})"])
				self.assertEqual(report["soft_notes"], [])

	def test_hard_flag_stops_and_names_the_flag(self) -> None:
		"""An invalid-operation note blocks acceptance even beside a soft flag, and the stop line names the flag but not the soft one."""
		completed = subprocess.CompletedProcess([], 0, "", floating_point_note("IEEE_INVALID_FLAG", "IEEE_UNDERFLOW_FLAG"))
		report = self.run_with(completed=completed)
		self.assertFalse(report["accepted"])
		self.assertEqual(report["floating_point_flags"], ["IEEE_INVALID_FLAG", "IEEE_UNDERFLOW_FLAG"])
		self.assertEqual(report["failed_checks"], ["hard floating-point flag (IEEE_INVALID_FLAG)"])
		self.assertEqual(report["soft_notes"], ["IEEE_UNDERFLOW_FLAG was raised."])
		status, out, err = self.run_command(completed)
		self.assertEqual(status, 2)
		self.assertEqual(err, "Stopped: not accepted. Failed checks: hard floating-point flag (IEEE_INVALID_FLAG). Inspect run_report.json.\n")
		self.assertNotIn("Note (soft check", out)  # the run is not accepted, so no line says it is

	def test_note_without_flag_names_stays_a_blocker(self) -> None:
		"""A note whose flag names cannot be read is not classified as soft."""
		report = self.run_with(completed=subprocess.CompletedProcess([], 0, "", "Note: The following floating-point exceptions are signalling:\n"))
		self.assertFalse(report["accepted"])
		self.assertEqual(report["failed_checks"], ["hard floating-point flag (unreadable note)"])

	def test_stop_line_names_a_failed_finiteness_check(self) -> None:
		"""A nonfinite table makes the stop line name that table, not a general message."""
		(self.build_dir / "vdos.txt").write_text("0 1\n1 1\n2 1\n3 nan\n")
		status, _, err = self.run_command(subprocess.CompletedProcess([], 0, "", ""))
		self.assertEqual(status, 2)
		self.assertEqual(err, "Stopped: not accepted. Failed checks: VDOS table incomplete or not finite. Inspect run_report.json.\n")

	def test_each_hard_check_has_its_own_name(self) -> None:
		"""Every other hard check fails under its own fixed name, and several failures are all named."""
		ok = subprocess.CompletedProcess([], 0, "", "")
		(self.build_dir / "vgas.txt").write_text("0 1\n1 1\n2 nan\n3 1\n")
		self.assertEqual(self.run_with(completed=ok)["failed_checks"], ["gas VDOS table incomplete or not finite"])
		(self.build_dir / "P1").write_text("logical, parameter :: solid = .TRUE.\n")  # the solid branch needs no gas VDOS
		self.assertTrue(self.run_with(completed=ok)["accepted"])
		self.write_complete_outputs()
		(self.build_dir / "P1").write_text("logical, parameter :: solid = .FALSE.\n")
		(self.build_dir / "vacfout").write_text("Entropy (Nk)\n0 0 0 nan 0 0 0 0 0 0\n")
		self.assertEqual(self.run_with(completed=ok)["failed_checks"], ["no finite entropy row"])
		self.write_complete_outputs()
		self.assertEqual(self.run_with(completed=subprocess.CompletedProcess([], 7, "", ""))["failed_checks"], ["return code not 0"])
		self.assertEqual(self.run_with(completed=subprocess.CompletedProcess([], 0, "PAUSE", ""))["failed_checks"], ["legacy PAUSE"])
		self.assertEqual(self.run_with(timeout=subprocess.TimeoutExpired([], 1.))["failed_checks"], ["timeout"])
		both = subprocess.CompletedProcess([], 7, "PAUSE", floating_point_note("IEEE_OVERFLOW_FLAG", "IEEE_DENORMAL"))
		self.assertEqual(self.run_with(completed=both)["failed_checks"],
			["return code not 0", "legacy PAUSE", "hard floating-point flag (IEEE_OVERFLOW_FLAG)"])


if __name__ == "__main__":
	unittest.main(verbosity=2)
