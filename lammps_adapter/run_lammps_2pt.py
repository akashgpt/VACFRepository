#!/usr/bin/env python3
"""Run the LAMMPS route (front end, core build, core run) from one settings file, P1_MLMD.

Conceptually: P1_MLMD holds the settings of one run as plain ``name = value`` lines. This script turns
them into the command lines of the three existing scripts and runs those in order, so the result is the
same as running the three commands by hand. It adds no numerical code. An omitted optional setting is
not passed on, so the default of the script that owns it applies.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
import shlex
import subprocess
import sys


ADAPTER = Path(__file__).resolve().parent
REPOSITORY = ADAPTER.parent
RECORD_NAME = "run_lammps_2pt_commands.txt"

# Settings without a default. The path settings resolve against the folder of the settings file.
REQUIRED = ("dump", "data", "output", "build", "units", "timestep_fs")
PATHS = ("dump", "data", "output", "build")
# Optional settings: name -> (step, command-line option of that step's script).
# Steps: 0 = lammps_vacf.py, 1 = build_fortran_handoff.py, 2 = run_fortran_handoff.py.
OPTIONAL = {
	"type_elements": (0, "--type-elements"),
	"start_frame": (0, "--start-frame"),
	"max_lag_fs": (0, "--max-lag-fs"),
	"cutoff_mode": (0, "--cutoff-mode"),
	"plateau_tolerance": (0, "--plateau-tolerance"),
	"plateau_hold_fs": (0, "--plateau-hold-fs"),
	"block_frames": (0, "--block-frames"),
	"dampfactor": (1, "--damping-fs"),
	"compiler": (1, "--compiler"),
	"solid": (1, "--solid"),
	"timeout_seconds": (2, "--timeout-seconds"),
}


def is_positive_number(text: str) -> bool:
	"""Return whether a setting value reads as a finite positive float, as the build and run steps require.

	Args:
		text: One value token from the settings file.

	Returns:
		True if ``float(text)`` succeeds and is finite and above zero.
	"""
	try:
		value = float(text)
	except ValueError:
		return False
	return math.isfinite(value) and value > 0


def read_settings(path: Path, content: bytes | None = None) -> dict[str, list[str]]:
	"""Read and check a P1_MLMD settings file.

	Args:
		path: The settings file. Lines starting with ``C `` (or a lone ``C``) and blank lines are comments.
		content: The file's bytes if already read (so the parsed settings and a saved copy come from one read).

	Returns:
		Setting name mapped to its value tokens. Path settings are made absolute against the file's folder.

	Raises:
		ValueError: A malformed line, an unknown or repeated name, a missing value or required setting,
			or a value the later steps would refuse only after the long first step.
	"""
	settings: dict[str, list[str]] = {}
	if content is None:
		content = path.read_bytes()
	for number, raw in enumerate(content.decode().splitlines(), start=1):
		line = raw.strip()
		if not line or line == "C" or line.startswith("C "):
			continue
		name, equals, value = line.partition("=")
		name = name.strip()
		where = f"{path.name} line {number}"
		if not equals:
			raise ValueError(f"{where}: expected 'name = value', found: {line}")
		if name not in REQUIRED and name not in OPTIONAL:
			raise ValueError(f"{where}: unknown setting '{name}'")
		if name in settings:
			raise ValueError(f"{where}: setting '{name}' given twice")
		tokens = value.split()
		if not tokens:
			raise ValueError(f"{where}: no value for '{name}'")
		if len(tokens) > 1 and name != "dump":
			raise ValueError(f"{where}: '{name}' takes one value")
		settings[name] = tokens
	missing = [name for name in REQUIRED if name not in settings]
	if missing:
		raise ValueError(f"{path.name}: missing required setting(s): {', '.join(missing)}")
	# Checked here because the build and run steps would refuse these only after the (long) first step.
	if "solid" in settings and settings["solid"][0].upper() not in (".TRUE.", ".FALSE."):
		raise ValueError(f"{path.name}: solid must be .TRUE. or .FALSE.")
	if "dampfactor" in settings:
		damping = settings["dampfactor"][0]
		if damping != "cutoff" and not is_positive_number(damping):
			raise ValueError(f"{path.name}: dampfactor must be a positive time in fs or 'cutoff'")
		if damping != "cutoff" and settings.get("cutoff_mode") == ["plateau"]:
			raise ValueError(f"{path.name}: a numeric dampfactor is not allowed in plateau mode "
				"(each species is damped at its own cutoff)")
	if "timeout_seconds" in settings and not is_positive_number(settings["timeout_seconds"][0]):
		raise ValueError(f"{path.name}: timeout_seconds must be a positive number")
	base = path.resolve().parent
	for name in PATHS:
		settings[name] = [str(base / value) for value in settings[name]]
	return settings


def build_commands(settings: dict[str, list[str]]) -> list[list[str]]:
	"""Translate settings into the command lines of the three existing scripts.

	Args:
		settings: Checked settings from ``read_settings``.

	Returns:
		Three argument lists: front end, core build, core run.
	"""
	python = [sys.executable, "-B"]
	output = settings["output"][0]
	build = settings["build"][0]
	commands = [
		[*python, str(ADAPTER / "lammps_vacf.py"), "--dump", *settings["dump"], "--data", settings["data"][0],
			"--output", output, "--units", settings["units"][0], "--timestep-fs", settings["timestep_fs"][0]],
		[*python, str(ADAPTER / "build_fortran_handoff.py"), "--upstream", str(REPOSITORY),
			"--handoff", str(Path(output) / "core_handoff.txt"), "--build-dir", build],
		[*python, str(ADAPTER / "run_fortran_handoff.py"), "--build-dir", build],
	]
	for name, (step, option) in OPTIONAL.items():
		if name not in settings:
			continue  # not passed: the owning script's default applies
		if name == "solid":
			if settings[name][0].upper() == ".TRUE.":
				commands[step].append(option)
		else:
			commands[step] += [option, settings[name][0]]
	return commands


def run(settings_path: Path) -> int:
	"""Run the three steps in order and stop at the first failure.

	Args:
		settings_path: The P1_MLMD file of this run.

	Returns:
		Exit status of the first failing step, or of the core run (0 accepted, 2 not accepted).

	Raises:
		ValueError: Invalid settings, or output/build folders that exist already or coincide.
	"""
	# One read: the saved copy is exactly the text the settings were parsed from.
	content = settings_path.read_bytes()
	settings = read_settings(settings_path, content)
	output = Path(settings["output"][0])
	build = Path(settings["build"][0])
	# The steps refuse existing folders. Checking both now avoids failing at step 2 after a long step 1.
	for name, folder in (("output", output), ("build", build)):
		if folder.exists():
			raise ValueError(f"the {name} folder already exists: {folder}")
	if output.resolve() == build.resolve():
		raise ValueError("output and build must be different folders")
	commands = build_commands(settings)
	record = output / RECORD_NAME
	for index, command in enumerate(commands):
		line = shlex.join(command)
		print(f"run_lammps_2pt: step {index + 1} of 3: {line}", flush=True)
		if index > 0:
			with record.open("a") as stream:
				stream.write(line + "\n")
		status = subprocess.run(command, check=False).returncode
		if status != 0:
			return status
		if index == 0:
			# The output folder exists only after step 1: record the settings and the first command there.
			(output / "P1_MLMD").write_bytes(content)
			record.write_text(line + "\n")
	return 0


def main() -> None:
	"""Parse the settings path, run the route and exit with its status."""
	parser = argparse.ArgumentParser(description=__doc__)
	parser.add_argument("settings", type=Path, help="P1_MLMD settings file of this run")
	arguments = parser.parse_args()
	try:
		status = run(arguments.settings)
	except (ValueError, OSError) as error:
		parser.exit(2, f"Stopped: {error}\n")
	sys.exit(status)


if __name__ == "__main__":
	main()
