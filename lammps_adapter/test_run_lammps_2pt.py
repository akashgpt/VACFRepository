"""Controls for run_lammps_2pt.py: settings parsing, command construction, and identity with the three commands run by hand."""

from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np

from run_lammps_2pt import ADAPTER, OPTIONAL, RECORD_NAME, REPOSITORY, REQUIRED, build_commands, read_settings, run

HAS_GFORTRAN = shutil.which("gfortran") is not None
REQUIRED_TEXT = "dump = a.dump b.dump\ndata = conf.lmp\noutput = cache\nbuild = core\nunits = real\ntimestep_fs = 1\n"


def synthetic_dump(path: Path, frames: int = 400) -> None:
	"""Write a small real-units dump: two elements, three atoms each, Ornstein-Uhlenbeck velocities.

	Args:
		path: Dump file to create.
		frames: Number of frames, one MD step (1 fs) apart.
	"""
	rng = np.random.default_rng(5)
	decay = np.exp(-1. / 20.)  # velocity memory of 20 fs
	velocity = rng.normal(scale=0.01, size=(6, 3))
	lines = []
	for step in range(frames):
		lines += ["ITEM: TIMESTEP", str(step), "ITEM: NUMBER OF ATOMS", "6",
			"ITEM: BOX BOUNDS pp pp pp", "0 20", "0 20", "0 20", "ITEM: ATOMS id type vx vy vz"]
		lines += [f"{atom + 1} {1 if atom < 3 else 2} " + " ".join(f"{value:.10g}" for value in velocity[atom]) for atom in range(6)]
		velocity = decay * velocity + np.sqrt(1. - decay**2) * rng.normal(scale=0.01, size=(6, 3))
	path.write_text("\n".join(lines) + "\n")


class SettingsTests(unittest.TestCase):
	"""Parsing rules of P1_MLMD and the command lines built from it."""

	def setUp(self) -> None:
		"""Keep all test writes inside one temporary directory beside this file."""
		self.temporary = tempfile.TemporaryDirectory(prefix="run2pt_test_", dir=Path(__file__).parent)
		self.directory = Path(self.temporary.name)

	def tearDown(self) -> None:
		"""Remove only this test's own temporary directory."""
		self.temporary.cleanup()

	def write(self, text: str, name: str = "P1_MLMD") -> Path:
		"""Write a settings file into the temporary directory and return its path."""
		path = self.directory / name
		path.write_text(text)
		return path

	def test_required_only_passes_no_optional_option(self) -> None:
		"""Omitted optional settings are not passed, so each script keeps its own default."""
		commands = build_commands(read_settings(self.write("C comment line\n\n" + REQUIRED_TEXT)))
		self.assertEqual(commands[0][2:], [str(ADAPTER / "lammps_vacf.py"), "--dump", str(self.directory / "a.dump"),
			str(self.directory / "b.dump"), "--data", str(self.directory / "conf.lmp"), "--output", str(self.directory / "cache"),
			"--units", "real", "--timestep-fs", "1"])
		self.assertEqual(commands[1][2:], [str(ADAPTER / "build_fortran_handoff.py"), "--upstream", str(REPOSITORY),
			"--handoff", str(self.directory / "cache" / "core_handoff.txt"), "--build-dir", str(self.directory / "core")])
		self.assertEqual(commands[2][2:], [str(ADAPTER / "run_fortran_handoff.py"), "--build-dir", str(self.directory / "core")])
		self.assertTrue(all(command[:2] == [sys.executable, "-B"] for command in commands))

	def test_paths_resolve_against_the_settings_folder(self) -> None:
		"""Relative paths follow the settings file, absolute paths stay as given."""
		(self.directory / "run").mkdir()
		absolute = str(self.directory / "elsewhere" / "conf.lmp")
		settings = read_settings(self.write(REQUIRED_TEXT.replace("conf.lmp", absolute), "run/P1_MLMD"))
		self.assertEqual(settings["dump"], [str(self.directory / "run" / "a.dump"), str(self.directory / "run" / "b.dump")])
		self.assertEqual(settings["data"], [absolute])
		self.assertEqual(settings["build"], [str(self.directory / "run" / "core")])

	def test_every_optional_setting_maps_to_its_option(self) -> None:
		"""Each optional setting reaches its own step with its own option (written out here, not taken from OPTIONAL)."""
		# name -> (value, step, option). Steps: 0 front end, 1 build, 2 core run.
		expected = {"type_elements": ("1=He,2=Ar", 0, "--type-elements"), "start_frame": ("3", 0, "--start-frame"),
			"max_lag_fs": ("64", 0, "--max-lag-fs"), "cutoff_mode": ("fixed", 0, "--cutoff-mode"),
			"plateau_tolerance": ("0.02", 0, "--plateau-tolerance"), "plateau_hold_fs": ("100", 0, "--plateau-hold-fs"),
			"block_frames": ("200", 0, "--block-frames"), "dampfactor": ("64", 1, "--damping-fs"),
			"compiler": ("gfortran", 1, "--compiler"), "solid": (".TRUE.", 1, "--solid"),
			"timeout_seconds": ("60", 2, "--timeout-seconds")}
		self.assertEqual(set(expected), set(OPTIONAL))
		text = REQUIRED_TEXT + "".join(f"{name} = {value}\n" for name, (value, _, _) in expected.items())
		commands = build_commands(read_settings(self.write(text)))
		for name, (value, step, option) in expected.items():
			for other in range(3):
				self.assertEqual(option in commands[other], other == step, f"{name}: {option} in step {other + 1}")
			if name != "solid":
				self.assertEqual(commands[step][commands[step].index(option) + 1], value, name)
		false_solid = build_commands(read_settings(self.write(REQUIRED_TEXT + "solid = .false.\n")))
		self.assertNotIn("--solid", false_solid[1])

	def test_unknown_name_is_an_error_naming_the_line(self) -> None:
		"""A misspelled name is refused with its line number."""
		with self.assertRaisesRegex(ValueError, "line 7: unknown setting 'dampingfactor'"):
			read_settings(self.write(REQUIRED_TEXT + "dampingfactor = 500\n"))

	def test_missing_required_and_malformed_lines_are_errors(self) -> None:
		"""Missing required settings, empty values, repeated names and lines without '=' are refused."""
		with self.assertRaisesRegex(ValueError, "missing required setting\\(s\\): timestep_fs"):
			read_settings(self.write(REQUIRED_TEXT.replace("timestep_fs = 1\n", "")))
		with self.assertRaisesRegex(ValueError, "line 6: no value for 'timestep_fs'"):
			read_settings(self.write(REQUIRED_TEXT.replace("timestep_fs = 1", "timestep_fs =")))
		with self.assertRaisesRegex(ValueError, "line 7: setting 'units' given twice"):
			read_settings(self.write(REQUIRED_TEXT + "units = metal\n"))
		with self.assertRaisesRegex(ValueError, "line 7: expected 'name = value'"):
			read_settings(self.write(REQUIRED_TEXT + "solid\n"))
		with self.assertRaisesRegex(ValueError, "'units' takes one value"):
			read_settings(self.write(REQUIRED_TEXT.replace("units = real", "units = real metal")))

	def test_values_later_steps_would_refuse_fail_first(self) -> None:
		"""Numeric damping in plateau mode, a bad damping value and a bad solid flag stop before step 1."""
		with self.assertRaisesRegex(ValueError, "not allowed in plateau mode"):
			read_settings(self.write(REQUIRED_TEXT + "cutoff_mode = plateau\ndampfactor = 500\n"))
		read_settings(self.write(REQUIRED_TEXT + "cutoff_mode = plateau\ndampfactor = cutoff\n"))
		for value in ("long", "0", "-5", "nan", "inf"):
			with self.assertRaisesRegex(ValueError, "dampfactor must be a positive time"):
				read_settings(self.write(REQUIRED_TEXT + f"dampfactor = {value}\n"))
			with self.assertRaisesRegex(ValueError, "timeout_seconds must be a positive number"):
				read_settings(self.write(REQUIRED_TEXT + f"timeout_seconds = {value}\n"))
		with self.assertRaisesRegex(ValueError, "solid must be"):
			read_settings(self.write(REQUIRED_TEXT + "solid = yes\n"))

	def test_template_lists_every_setting_and_needs_the_required_ones(self) -> None:
		"""The tracked template names every setting and is refused until the required values are filled in."""
		template = (ADAPTER / "P1_MLMD").read_text()
		for name in (*REQUIRED, *OPTIONAL):
			self.assertRegex(template, f"(?m)^(C )?{name} =", name)
		with self.assertRaisesRegex(ValueError, "no value for 'dump'"):
			read_settings(ADAPTER / "P1_MLMD")


class FailurePathTests(unittest.TestCase):
	"""Refusals of run() and a failure at step 2, which needs no compiler."""

	def setUp(self) -> None:
		"""Write a synthetic dump and data file into a temporary directory beside this file."""
		self.temporary = tempfile.TemporaryDirectory(prefix="run2pt_test_", dir=Path(__file__).parent)
		self.directory = Path(self.temporary.name)
		synthetic_dump(self.directory / "run.dump")
		(self.directory / "conf.lmp").write_text("fixture\n\nMasses\n\n1 4.002602 # He\n2 39.948 # Ar\n")

	def tearDown(self) -> None:
		"""Remove only this test's own temporary directory."""
		self.temporary.cleanup()

	def settings(self, output: str, build: str, extra: str = "") -> Path:
		"""Write a settings file for the synthetic dump and return its path."""
		path = self.directory / "P1_MLMD"
		path.write_text(f"dump = run.dump\ndata = conf.lmp\noutput = {output}\nbuild = {build}\nunits = real\n"
			f"timestep_fs = 1\nmax_lag_fs = 64\n{extra}")
		return path

	def test_existing_or_identical_folders_are_refused_before_step_1(self) -> None:
		"""An existing folder is named with its path, and one folder for both is refused."""
		(self.directory / "cache").mkdir()
		with self.assertRaisesRegex(ValueError, "the output folder already exists: .*cache"):
			run(self.settings("cache", "core"))
		(self.directory / "core").mkdir()
		with self.assertRaisesRegex(ValueError, "the build folder already exists: .*core"):
			run(self.settings("new_cache", "core"))
		with self.assertRaisesRegex(ValueError, "must be different folders"):
			run(self.settings("same", "same"))
		self.assertFalse((self.directory / "new_cache").exists())
		self.assertFalse((self.directory / "same").exists())

	def test_step_2_failure_stops_with_its_status_and_a_two_line_record(self) -> None:
		"""A missing compiler stops the build: status 2, step 3 never starts, the settings copy is saved."""
		settings = self.settings("cache", "core", "compiler = no_such_fortran_compiler\n")
		result = subprocess.run([sys.executable, "-B", str(ADAPTER / "run_lammps_2pt.py"), str(settings)],
			capture_output=True, text=True, check=False)
		self.assertEqual(result.returncode, 2, result.stderr)
		self.assertIn("Fortran compiler not found", result.stderr)
		record = (self.directory / "cache" / RECORD_NAME).read_text().splitlines()
		self.assertEqual(len(record), 2)
		self.assertIn("build_fortran_handoff.py", record[1])
		self.assertEqual((self.directory / "cache" / "P1_MLMD").read_bytes(), settings.read_bytes())
		self.assertFalse((self.directory / "core").exists())


@unittest.skipUnless(HAS_GFORTRAN, "gfortran not available: the core cannot be built")
class EndToEndTests(unittest.TestCase):
	"""Runs through the script against the same three commands run by hand."""

	def setUp(self) -> None:
		"""Write a synthetic dump and data file into a temporary directory beside this file."""
		self.temporary = tempfile.TemporaryDirectory(prefix="run2pt_test_", dir=Path(__file__).parent)
		self.directory = Path(self.temporary.name)
		synthetic_dump(self.directory / "run.dump")
		(self.directory / "conf.lmp").write_text("fixture\n\nMasses\n\n1 4.002602 # He\n2 39.948 # Ar\n")

	def tearDown(self) -> None:
		"""Remove only this test's own temporary directory."""
		self.temporary.cleanup()

	def compare(self, label: str, solid: bool) -> int:
		"""Run the three commands by hand and the script on the same settings, and compare every output byte.

		Args:
			label: Folder-name prefix of this variant.
			solid: Whether to use the solid branch (``--solid`` / ``solid = .TRUE.``).

		Returns:
			The common exit status of the last step.
		"""
		python = [sys.executable, "-B"]
		hand_cache, hand_core = self.directory / f"{label}_hand_cache", self.directory / f"{label}_hand_core"
		hand = [
			[*python, str(ADAPTER / "lammps_vacf.py"), "--dump", str(self.directory / "run.dump"), "--data",
				str(self.directory / "conf.lmp"), "--output", str(hand_cache), "--units", "real", "--timestep-fs", "1",
				"--max-lag-fs", "64"],
			[*python, str(ADAPTER / "build_fortran_handoff.py"), "--upstream", str(REPOSITORY), "--handoff",
				str(hand_cache / "core_handoff.txt"), "--build-dir", str(hand_core), "--damping-fs", "64", *(["--solid"] if solid else [])],
			[*python, str(ADAPTER / "run_fortran_handoff.py"), "--build-dir", str(hand_core)],
		]
		for index, command in enumerate(hand):
			hand_status = subprocess.run(command, capture_output=True, text=True, check=False).returncode
			if index < 2:
				self.assertEqual(hand_status, 0, f"hand step {index + 1}")
		settings = self.directory / f"{label}_P1_MLMD"
		settings.write_text(f"dump = run.dump\ndata = conf.lmp\noutput = {label}_script_cache\nbuild = {label}_script_core\n"
			f"units = real\ntimestep_fs = 1\nmax_lag_fs = 64\ndampfactor = 64\nsolid = {'.TRUE.' if solid else '.FALSE.'}\n")
		script = subprocess.run([*python, str(ADAPTER / "run_lammps_2pt.py"), str(settings)], capture_output=True, text=True, check=False)
		self.assertEqual(script.returncode, hand_status, script.stderr)
		for hand_folder, script_folder, extra in ((hand_cache, self.directory / f"{label}_script_cache", {"P1_MLMD", RECORD_NAME}),
				(hand_core, self.directory / f"{label}_script_core", set())):
			hand_files = sorted(path.name for path in hand_folder.iterdir())
			script_files = sorted(path.name for path in script_folder.iterdir())
			self.assertEqual(sorted(set(script_files) - extra), hand_files)
			self.assertTrue(extra.issubset(script_files))
			for name in hand_files:
				self.assertEqual((hand_folder / name).read_bytes(), (script_folder / name).read_bytes(), f"{script_folder.name}/{name}")
		self.assertEqual(len((self.directory / f"{label}_script_cache" / RECORD_NAME).read_text().splitlines()), 3)
		self.assertEqual((self.directory / f"{label}_script_cache" / "P1_MLMD").read_text(), settings.read_text())
		return hand_status

	def test_fluid_route_matches_the_three_commands(self) -> None:
		"""Fluid route: same exit status and bytes both ways (on 2026-12-07 this synthetic gas had no tail-match root, status 2)."""
		self.compare("fluid", solid=False)

	def test_solid_branch_matches_the_three_commands(self) -> None:
		"""Solid branch: same exit status and bytes both ways, for a run the runner accepts."""
		status = self.compare("solid", solid=True)
		self.assertEqual(status, 0, "precondition of this variant: it is meant to cover an accepted run")


if __name__ == "__main__":
	unittest.main(verbosity=2)
