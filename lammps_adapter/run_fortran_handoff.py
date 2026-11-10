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
import subprocess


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
		"solid_branch_smoke_only": solid_branch,
		"expected_vdos_rows": expected_rows,
		"finite_vdos": finite_table_complete(build_dir / "vdos.txt", species + 1, expected_rows),
		"finite_gas_vdos": finite_table_complete(build_dir / "vgas.txt", species + 1, expected_rows),
		"finite_entropy": finite_entropy_row(vacfout),
		"stdout": stdout,
		"stderr": stderr,
	}
	report["accepted"] = bool(return_code == 0 and not timed_out and report["finite_vdos"]
		and (solid_branch or report["finite_gas_vdos"]) and report["finite_entropy"]
		and not report["legacy_pause_seen"] and not report["floating_point_exception_seen"])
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
	if not report["accepted"]:
		parser.exit(2, "Stopped: no complete finite entropy artifact; inspect run_report.json.\n")


if __name__ == "__main__":
	main()
