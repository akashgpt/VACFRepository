"""Independent-formula synthetic tests for the LAMMPS VACF frontend."""

import gzip
from pathlib import Path
import tempfile
import unittest

import numpy as np

from lammps_vacf import analyze_cache, diagnostic_vdos, fft_vacf, ingest_dump, ingest_dumps, plateau_cutoffs_fs, read_dump, read_masses

_trapezoid = getattr(np, "trapezoid", None) or np.trapz  # NumPy >= 2.0 renamed trapz (alias removed in 2.4)


def brute_force_vacf(velocities: np.ndarray, groups: list[list[int]], masses: np.ndarray,
		max_lag: int, block_frames: int | None = None) -> np.ndarray:
	"""Calculate the defining pair-sum estimator without FFT machinery."""
	frame_count = len(velocities)
	com = np.sum(velocities * masses[None, :, None], axis=(0, 1)) / (frame_count * masses.sum())
	corrected = velocities - com
	block_frames = frame_count if block_frames is None else block_frames
	pairs = np.zeros((max_lag + 1, len(groups), 3))
	origins = np.zeros(max_lag + 1)
	for begin in range(0, frame_count, block_frames):
		end = min(begin + block_frames, frame_count)
		for lag in range(min(max_lag + 1, end - begin)):
			origins[lag] += end - begin - lag
			for species, group in enumerate(groups):
				for time in range(begin, end - lag):
					for atom in group:
						pairs[lag, species] += corrected[time, atom] * corrected[time + lag, atom]
	return pairs / origins[:, None, None] / np.array([len(group) for group in groups])[None, :, None]


def dump_text(steps: list[int], velocities: np.ndarray, units: str = "real",
		change: str = "", triclinic: bool = False) -> str:
	"""Build small unsorted-ID fixtures, including explicit negative controls."""
	lines = []
	for frame, step in enumerate(steps):
		lines += ["ITEM: TIMESTEP", str(step), "ITEM: NUMBER OF ATOMS", "3"]
		if triclinic:
			lines += ["ITEM: BOX BOUNDS xy xz yz pp pp pp", "0 13 2", "0 11 1", "0 10 1"]
		else:
			lines += ["ITEM: BOX BOUNDS pp pp pp", f"0 {11 if change == 'box' and frame == 1 else 10}", "0 10", "0 10"]
		lines += ["ITEM: ATOMS id type xs ys zs vx vy vz"]
		for atom in (2, 0, 1):
			atom_id = atom + 1
			if change == "duplicate" and atom == 2:
				atom_id = 1
			type_number = 1 if atom == 0 else 2
			if change == "type" and frame == 1 and atom == 1:
				type_number = 1
			velocity = velocities[frame, atom] * (1000. if units == "metal" else 1.)
			if change == "nan" and frame == 1 and atom == 1:
				velocity = np.array([np.nan, 1., 1.])
			lines += [f"{atom_id} {type_number} 0.2 0.3 0.4 " + " ".join(str(value) for value in velocity)]
	return "\n".join(lines) + "\n"


class FrontendTests(unittest.TestCase):
	"""Verify estimator equality, file-format contracts and failure controls."""

	def setUp(self) -> None:
		"""Keep all test writes inside a temporary directory next to this file."""
		self.temporary = tempfile.TemporaryDirectory(prefix="vacf_test_", dir=Path(__file__).parent)
		self.directory = Path(self.temporary.name)
		self.data = self.directory / "conf.lmp"
		self.data.write_text("fixture\n\nMasses\n\n1 14.0067 # N\n2 1.00794 # H\n\nAtoms # atomic\n\n1 1 0 0 0\n")
		self.velocities = np.random.default_rng(17).normal(scale=0.002, size=(19, 3, 3))
		self.masses = np.array([14.0067, 1.00794, 1.00794])

	def tearDown(self) -> None:
		"""Remove only this test's own temporary fixture directory."""
		self.temporary.cleanup()

	def test_fft_matches_definition(self) -> None:
		"""Test all lags/axes, unequal masses and atom chunk boundaries."""
		for chunk_size in (1, 2, 5):
			result = fft_vacf(self.velocities, [[0], [1, 2]], self.masses, 8, atom_chunk_size=chunk_size)
			expected = brute_force_vacf(self.velocities, [[0], [1, 2]], self.masses, 8)
			np.testing.assert_allclose(result["raw_axis"], expected, rtol=2.e-13, atol=1.e-20)
			np.testing.assert_allclose(result["vacf"][0], 1.)
			np.testing.assert_array_equal(result["origins"], np.arange(19, 10, -1))

	def test_blocks_match_definition_with_short_tail(self) -> None:
		"""Partial final blocks add only their actual available origins."""
		result = fft_vacf(self.velocities, [[0], [1, 2]], self.masses, 5, block_frames=8)
		expected = brute_force_vacf(self.velocities, [[0], [1, 2]], self.masses, 5, block_frames=8)
		np.testing.assert_allclose(result["raw_axis"], expected, rtol=2.e-13, atol=1.e-20)
		np.testing.assert_array_equal(result["origins"], [19, 16, 13, 10, 8, 6])

	def test_global_boost_and_start_frame(self) -> None:
		"""Constant COM boosts vanish; equilibration cutoff is explicit."""
		base = fft_vacf(self.velocities[3:], [[0], [1, 2]], self.masses, 5)
		boosted = fft_vacf(self.velocities + [0.04, -0.05, 0.02], [[0], [1, 2]], self.masses, 5, start_frame=3)
		np.testing.assert_allclose(base["raw_axis"], boosted["raw_axis"], rtol=3.e-13, atol=1.e-20)
		np.testing.assert_allclose(base["temperature_K"], boosted["temperature_K"], rtol=3.e-13)

	def test_real_metal_parity_and_handoff(self) -> None:
		"""Unit conversion, ID sorting, species ordering and handoff agree."""
		for units in ("metal", "real"):
			dump = self.directory / f"{units}.dump"
			dump.write_text(dump_text(list(range(0, 38, 2)), self.velocities, units))
			output = self.directory / units
			metadata = ingest_dump(dump, self.data, output, units, 0.1, write_xdatcar=True)
			self.assertEqual(metadata["frame_spacing_fs"], 0.2)
			cached = np.memmap(output / "velocities.bin", dtype=np.float64, mode="r", shape=(19, 3, 3))
			np.testing.assert_allclose(cached, self.velocities, rtol=2.e-15, atol=1.e-18)
			analysis = analyze_cache(output, 1., atom_chunk_size=1)
			self.assertFalse(analysis["entropy_computed"])
			self.assertEqual((output / "core_handoff.txt").read_text().splitlines()[0], "VACF_HANDOFF_V1")
			self.assertIn("H N ", (output / "XDATCAR").read_text())
			with self.assertRaises(FileExistsError):
				ingest_dump(dump, self.data, output, units, 0.1)

	def test_parser_failure_controls(self) -> None:
		"""Reject ID/type/cell/time/nonfinite/truncation failures on artifacts."""
		controls = [("duplicate", [0, 1]), ("type", [0, 1]), ("box", [0, 1]),
			("nan", [0, 1]), ("", [0, 0]), ("", [0, 2, 3]), ("", [2, 1])]
		for index, (change, steps) in enumerate(controls):
			dump = self.directory / f"control_{index}.dump"
			dump.write_text(dump_text(steps, self.velocities, change=change))
			output = self.directory / f"control_{index}"
			with self.assertRaises(ValueError):
				ingest_dump(dump, self.data, output, "real", 0.1)
			self.assertFalse((output / "trajectory.json").exists())
		dump = self.directory / "truncated.dump"
		dump.write_text(dump_text([0, 1], self.velocities)[:-30])
		with self.assertRaises(ValueError):
			list(read_dump(dump, "real"))

	def test_restricted_triclinic_geometry(self) -> None:
		"""Check LAMMPS bound-to-cell conversion including tilt factors."""
		dump = self.directory / "triclinic.dump"
		dump.write_text(dump_text([0, 1], self.velocities, triclinic=True))
		frame = next(read_dump(dump, "real"))
		np.testing.assert_array_equal(frame.cell, [[10, 2, 1], [0, 10, 1], [0, 0, 10]])
		np.testing.assert_allclose(frame.scaled_positions, np.tile([0.2, 0.3, 0.4], (3, 1)))

	def test_labels_are_required(self) -> None:
		"""Do not guess an element from its numeric type index."""
		self.data.write_text("fixture\nMasses\n1 14.0067\n2 1.00794\n")
		with self.assertRaises(ValueError):
			read_masses(self.data)
		self.assertEqual(read_masses(self.data, "1=N,2=H")[1], ("N", 14.0067))

	def test_cosine_transform_gaussian(self) -> None:
		"""Known Gaussian transform and normalized VDOS sum-rule control."""
		spacing = 0.1
		time = np.arange(1001) * spacing
		vacf = np.exp(-0.5 * (time / 5.)**2)[:, None]
		frequency, density = diagnostic_vdos(vacf, spacing, None)
		expected = np.sqrt(np.pi / 2.) * 5. * np.exp(-0.5 * (2. * np.pi * frequency / 1000. * 5.)**2)
		np.testing.assert_allclose(density[:, 0], expected, atol=2.e-14)
		self.assertAlmostEqual(float(4. * _trapezoid(density[:, 0], frequency / 1000.)), 1., places=12)
		with self.assertRaises(ValueError):
			diagnostic_vdos(vacf, float("nan"), None)
		with self.assertRaises(ValueError):
			diagnostic_vdos(vacf, spacing, float("nan"))

	def test_actual_gzip_time_units_element_fixture(self) -> None:
		"""Parse the exact staged LAMMPS gzip/TIME/UNITS/element capability dump."""
		fixture_root = Path(__file__).parent / "tests" / "fixtures"
		output = self.directory / "capability"
		metadata = ingest_dump(fixture_root / "capability.dump.gz", fixture_root / "capability.end.lmp",
			output, "metal", 0.1, "1=H,2=N", write_xdatcar=True)
		self.assertEqual(metadata["frames"], 5)
		self.assertEqual(metadata["first_time_fs"], 0.)
		self.assertEqual(metadata["species"], ["H", "N"])
		self.assertEqual(metadata["dump_files"][0]["frames_written"], 5)
		self.assertEqual((output / "XDATCAR").read_text().count("Direct configuration="), 5)

	def test_multiblock_gzip_seams_are_exact_or_rejected(self) -> None:
		"""Drop only exact first-frame gzip seam repeats; reject later-wins overlaps."""
		velocities = np.random.default_rng(91).normal(scale=0.002, size=(9, 3, 3))
		blocks = []
		for index, frame_indices in enumerate(((0, 1, 2), (2, 3, 4), (4, 5, 6), (6, 7, 8))):
			path = self.directory / f"block_{index}.dump.gz"
			with gzip.open(path, "wt") as stream:
				stream.write(dump_text(list(frame_indices), velocities[list(frame_indices)]))
			blocks.append(path)
		output = self.directory / "merged"
		metadata = ingest_dumps(blocks, self.data, output, "real", 0.1)
		self.assertEqual(metadata["frames"], 9)
		self.assertEqual([record["dropped_exact_boundary_duplicate"] for record in metadata["dump_files"]],
			[False, True, True, True])
		cached = np.memmap(output / "velocities.bin", dtype=np.float64, mode="r", shape=(9, 3, 3))
		np.testing.assert_allclose(cached, velocities, rtol=0., atol=0.)
		bad_first = self.directory / "bad_first.dump.gz"
		bad_second = self.directory / "bad_second.dump.gz"
		with gzip.open(bad_first, "wt") as stream:
			stream.write(dump_text([0, 1], velocities[:2]))
		mismatched = velocities[1:3].copy()
		mismatched[0, 0, 0] += 1.e-6
		with gzip.open(bad_second, "wt") as stream:
			stream.write(dump_text([1, 2], mismatched))
		with self.assertRaises(ValueError):
			ingest_dumps([bad_first, bad_second], self.data, self.directory / "bad_merged", "real", 0.1)


	def test_plateau_cutoff_matches_analytic_exponential(self) -> None:
		"""For C(t) = exp(-t/tau) the settled time follows from I(t) = tau (1 - exp(-t/tau)); non-settling VACFs get the cap."""
		spacing, tau, hold, tolerance = 1., 100., 200., 0.01
		time = np.arange(1001) * spacing
		vacf = np.column_stack((np.exp(-time / tau), np.ones_like(time)))
		cutoffs = plateau_cutoffs_fs(vacf, spacing, 1000., tolerance, hold)
		# exp(-tp/tau) (1 - exp(-hold/tau)) = tolerance (1 - exp(-tp/tau))
		x = tolerance / (1. - np.exp(-hold / tau) + tolerance)
		self.assertAlmostEqual(cutoffs[0], -tau * np.log(x), delta=2.)
		self.assertEqual(cutoffs[1], 1000.)  # a growing integral never settles: capped
		self.assertLessEqual(float(cutoffs.max()), 1000.)
		with self.assertRaises(ValueError):
			plateau_cutoffs_fs(vacf, spacing, 2000., tolerance, hold)  # VACF shorter than the cap
		with self.assertRaises(ValueError):
			plateau_cutoffs_fs(vacf, spacing, 1000., 0., hold)

	def test_cutoff_modes_and_handoff_provenance(self) -> None:
		"""Fixed mode writes the historical handoff (no trailer); plateau mode adds the per-species trailer."""
		dump = self.directory / "modes.dump"
		dump.write_text(dump_text(list(range(0, 38, 2)), self.velocities, "metal"))
		fixed, plateau = self.directory / "fixed", self.directory / "plateau"
		for output in (fixed, plateau):
			ingest_dump(dump, self.data, output, "metal", 0.1)
		analysis = analyze_cache(fixed, 2.)  # spacing 0.2 fs: 10 lag intervals
		lines = (fixed / "core_handoff.txt").read_text().splitlines()
		self.assertEqual(lines[1].split()[2], "10")
		self.assertEqual(len(lines), 2 + 2 + 11)
		self.assertEqual((analysis["cutoff_mode"], analysis["cutoff_fs"]), ("fixed", {"H": 2., "N": 2.}))
		analysis = analyze_cache(plateau, 2., cutoff_mode="plateau", plateau_hold_fs=0.4)
		lines = (plateau / "core_handoff.txt").read_text().splitlines()
		self.assertTrue(lines[-1].startswith("# CUTOFF_FS H="))
		self.assertEqual(len(lines), 2 + 2 + (int(lines[1].split()[2]) + 1) + 1)
		self.assertEqual(analysis["cutoff_mode"], "plateau")
		self.assertEqual(int(lines[1].split()[2]), analysis["handoff_max_lag_frames"])
		self.assertLessEqual(max(analysis["cutoff_fs"].values()), 2. + 1.e-12)
		with self.assertRaises(ValueError):
			analyze_cache(self.directory / "plateau", 2., cutoff_mode="bogus")


if __name__ == "__main__":
	unittest.main(verbosity=2)
