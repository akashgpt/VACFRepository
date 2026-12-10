#!/usr/bin/env python3
"""Run an isolated handoff core and validate the produced entropy artifact.

The legacy Fortran code can execute a PAUSE and still report a zero shell exit
status when standard input is closed.  This runner therefore treats finite,
complete output as the success criterion instead of trusting return code alone.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import re
import subprocess

# Flags of the gfortran end-of-run note that do not block acceptance. Underflow and denormal mark results below
# about 2.2e-308 (spectrum tails in the runs examined), too small to change a sum of normal-sized terms.
# Every other flag is hard.
# This is the only place that classifies flags.
SOFT_FLAGS = frozenset({"IEEE_UNDERFLOW_FLAG", "IEEE_DENORMAL"})


def handoff_dimensions(path: Path) -> tuple[int, int]:
	"""Read the species count and expected original VDOS row count.

	Args:
		path: Validated ``VACF_HANDOFF_V1`` input copied into a build directory.

	Returns:
		Species count and the original ``nfreq=lag//2`` output row count.
	"""
	if not path.is_file():
		raise ValueError("Missing core_handoff.txt")
	lines = path.read_text().splitlines()
	if len(lines) < 2 or lines[0].strip() != "VACF_HANDOFF_V1":
		raise ValueError("Unknown core handoff format")
	fields = lines[1].split()
	if len(fields) != 6:
		raise ValueError("Malformed core handoff dimensions")
	species, lag = int(fields[0]), int(fields[2])
	if species < 1 or lag < 8:
		raise ValueError("Invalid core handoff dimensions")
	return species, lag // 2


def finite_table_complete(path: Path, minimum_columns: int, expected_rows: int) -> bool:
	"""Require the complete finite, increasing-frequency legacy output table.

	Args:
		path: Output file produced by the isolated legacy executable.
		minimum_columns: Required frequency plus per-species numeric columns.
		expected_rows: Exact row count derived from the supplied handoff lag count.

	Returns:
		Whether every nonblank row is finite, sufficiently wide, and complete.
	"""
	if not path.is_file() or expected_rows < 1:
		return False
	rows = []
	for line in path.read_text().splitlines():
		if not line.split():
			continue
		try:
			values = [float(value) for value in line.split()]
		except ValueError:
			return False
		if len(values) < minimum_columns or not all(math.isfinite(value) for value in values):
			return False
		rows.append(values)
	if len(rows) != expected_rows or rows[0][0] != 0.:
		return False
	return all(right[0] > left[0] for left, right in zip(rows, rows[1:]))


def text_output(value: str | bytes | None) -> str:
	"""Normalize subprocess output from completed and timed-out executions.

	Args:
		value: Text, bytes, or absent subprocess output.

	Returns:
		Loss-tolerant text suitable for diagnostic marker inspection.
	"""
	if isinstance(value, bytes):
		return value.decode(errors="replace")
	return value or ""


def floating_point_flags(text: str) -> list[str]:
	"""Read the flag names from the gfortran end-of-run floating-point note.

	The runtime prints one line such as
	``Note: The following floating-point exceptions are signalling: IEEE_UNDERFLOW_FLAG IEEE_DENORMAL``.

	Args:
		text: Captured core stdout and stderr.

	Returns:
		Sorted flag names of the note, without repeats. Empty when there is no note or it names no flag.
	"""
	names = set()
	for line in text.splitlines():
		start = line.lower().find("floating-point exceptions")
		if start >= 0:
			names.update(re.findall(r"IEEE_\w+", line[start:]))
	return sorted(names)


def failed_checks(report: dict) -> list[str]:
	"""Name the hard acceptance checks that failed, in a fixed order.

	A run is accepted exactly when this list is empty. Soft floating-point flags (``SOFT_FLAGS``) are not checks.

	Args:
		report: Receipt fields of one run, as built by ``run_core``.

	Returns:
		Short names of the failed hard checks, with the flag names after the floating-point check.
	"""
	hard_flags = [name for name in report["floating_point_flags"] if name not in SOFT_FLAGS]
	if report["floating_point_exception_seen"] and not report["floating_point_flags"]:
		hard_flags = ["unreadable note"]  # a note without flag names cannot be classified, so it blocks as before
	checks = [
		# a timed-out run has no return code, so it is not also counted as a return-code failure
		("return code not 0", not report["timed_out"] and report["returncode"] != 0),
		("timeout", report["timed_out"]),
		("VDOS table incomplete or not finite", not report["finite_vdos"]),
		# the solid branch writes no gas VDOS
		("gas VDOS table incomplete or not finite", not report["solid_branch_smoke_only"] and not report["finite_gas_vdos"]),
		("no finite entropy row", not report["finite_entropy"]),
		("legacy PAUSE", report["legacy_pause_seen"]),
		(f"hard floating-point flag ({', '.join(hard_flags)})", bool(hard_flags)),
	]
	return [name for name, failed in checks if failed]


def finite_entropy_row(path: Path) -> bool:
	"""Return whether the original final entropy table was written finitely.

	Args:
		path: The ``vacfout`` file from the isolated core run.

	Returns:
		Whether the Entropy (Nk) header and its finite 10-column data row exist.
	"""
	if not path.is_file():
		return False
	lines = path.read_text().splitlines()
	try:
		header_index = next(index for index, line in enumerate(lines) if "Entropy (Nk)" in line)
	except StopIteration:
		return False
	for line in lines[header_index + 1:]:
		try:
			values = [float(value) for value in line.split()]
		except ValueError:
			continue
		return len(values) >= 10 and all(math.isfinite(value) for value in values)
	return False


def tailmatch_status(stdout: str, handoff: Path) -> dict:
	"""Per-species status of the memory-function tail match, read from the core's own stdout lines.

	The core prints ``TAILMATCH species <j> <El> Bg_fs-2 <B> residual_rel <r> maxits <0|1>`` after every tail match
	(residual |F|/z(f_match) recomputed at the B actually returned) and ``WARNING_TAILMATCH_NO_ROOT species <j> ...``
	when broydn stopped at MAXITS.  A species with no root is scored in the Lorentzian (Lin 2003) limit, which is a
	different gas model, so it is labelled ``lorentzian_limit_fallback`` and never ``memory_function``.

	Args:
		stdout: Captured core stdout.
		handoff: The build's ``core_handoff.txt`` (species names, in core order).

	Returns:
		{species: {"status", "residual_rel", "Bg_fs2"}}; ``not_reached`` for a species the run never matched
		(e.g. the stock core stopped at a legacy PAUSE first).
	"""
	lines = handoff.read_text().splitlines()
	count = int(lines[1].split()[0])
	names = [lines[2 + index].split()[0] if len(lines) > 2 + index and lines[2 + index].split() else str(index + 1) for index in range(count)]
	status = {name: {"status": "not_reached", "residual_rel": None, "Bg_fs2": None} for name in names}
	for line in stdout.splitlines():
		tokens = line.split()
		if len(tokens) >= 9 and tokens[0] == "TAILMATCH" and tokens[1] == "species":
			index = int(tokens[2]) - 1
			status[names[index]] = {"status": "lorentzian_limit_fallback" if tokens[-1] == "1" else "memory_function",
				"residual_rel": float(tokens[7]), "Bg_fs2": float(tokens[5])}
	for line in stdout.splitlines():  # the warning alone also marks the fallback (older cores print no TAILMATCH line)
		tokens = line.split()
		if len(tokens) >= 3 and tokens[0] == "WARNING_TAILMATCH_NO_ROOT":
			status[names[int(tokens[2]) - 1]]["status"] = "lorentzian_limit_fallback"
	return status


def run_core(build_dir: Path, timeout_seconds: float = 120.) -> dict:
	"""Run one fresh build directory with stdin closed and inspect artifacts.

	Args:
		build_dir: New isolated build directory containing ``main_handoff``.
		timeout_seconds: Positive wall-time limit for the local small-fixture run.

	Returns:
		Measured process and artifact status suitable for a durable test receipt.

	Raises:
		ValueError: Missing binary or invalid timeout.
	"""
	if not math.isfinite(timeout_seconds) or timeout_seconds <= 0:
		raise ValueError("A finite positive timeout is required")
	build_dir = build_dir.resolve()
	executable = build_dir / "main_handoff"
	if not executable.is_file():
		raise ValueError("No compiled main_handoff executable in build directory")
	try:
		completed = subprocess.run([str(executable)], cwd=build_dir, input="", text=True,
			capture_output=True, timeout=timeout_seconds, check=False)
		return_code = completed.returncode
		stdout = text_output(completed.stdout)
		stderr = text_output(completed.stderr)
		timed_out = False
	except subprocess.TimeoutExpired as error:
		return_code = None
		stdout = text_output(error.stdout)
		stderr = text_output(error.stderr)
		timed_out = True
	vacfout = build_dir / "vacfout"
	species, expected_rows = handoff_dimensions(build_dir / "core_handoff.txt")
	p1_text = (build_dir / "P1").read_text().upper().replace(" ", "")
	solid_branch = "SOLID=.TRUE." in p1_text
	report = {
		"returncode": return_code,
		"timed_out": timed_out,
		"legacy_pause_seen": "PAUSE" in stdout or "PAUSE" in stderr,
		"floating_point_exception_seen": "floating-point exceptions" in (stdout + stderr).lower(),
		"floating_point_flags": floating_point_flags(stdout + stderr),
		"solid_branch_smoke_only": solid_branch,
		"expected_vdos_rows": expected_rows,
		"finite_vdos": finite_table_complete(build_dir / "vdos.txt", species + 1, expected_rows),
		"finite_gas_vdos": finite_table_complete(build_dir / "vgas.txt", species + 1, expected_rows),
		"finite_entropy": finite_entropy_row(vacfout),
		"tailmatch": tailmatch_status(stdout, build_dir / "core_handoff.txt"),
		"stdout": stdout,
		"stderr": stderr,
	}
	report["failed_checks"] = failed_checks(report)
	report["accepted"] = not report["failed_checks"]
	# One entry per soft flag seen: reported whether or not the run is accepted, never blocking.
	report["soft_notes"] = [f"{name} was raised." for name in report["floating_point_flags"] if name in SOFT_FLAGS]
	# A Lorentzian-limit species makes the total a mixed-model value: name it next to the verdict, never hide it.
	report["fallback_species"] = [name for name, item in report["tailmatch"].items() if item["status"] == "lorentzian_limit_fallback"]
	(build_dir / "run_report.json").write_text(json.dumps(report, indent=2) + "\n")
	return report


def main() -> None:
	"""Run a fresh isolated core directory and print its measured receipt."""
	parser = argparse.ArgumentParser(description=__doc__)
	parser.add_argument("--build-dir", type=Path, required=True)
	parser.add_argument("--timeout-seconds", type=float, default=120.)
	arguments = parser.parse_args()
	try:
		report = run_core(arguments.build_dir, arguments.timeout_seconds)
	except (ValueError, OSError) as error:
		parser.exit(2, f"Stopped: {error}\n")
	print(json.dumps(report, indent=2))
	if report["fallback_species"]:
		print("WARNING: no tail-match root for " + ", ".join(report["fallback_species"])
			+ "; the entropy is a Lorentzian-limit (Lin 2003) value for these species, not a memory-function value.")
	if not report["accepted"]:
		parser.exit(2, "Stopped: not accepted. Failed checks: " + ", ".join(report["failed_checks"]) + ". Inspect run_report.json.\n")
	for note in report["soft_notes"]:
		print("Note (soft check, run accepted): " + note)


if __name__ == "__main__":
	main()
