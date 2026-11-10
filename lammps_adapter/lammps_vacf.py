#!/usr/bin/env python3
"""Validate LAMMPS velocities and compute the upstream multi-origin atomic VACF.

This is a trajectory frontend, not a new entropy model. Molecular rotational,
symmetry, and electronic entropy are not supplied by this atomic VACF.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
from typing import Iterator, TextIO

import numpy as np


@dataclass
class Frame:
	"""One ID-sorted, periodic LAMMPS custom-dump frame."""
	step: int
	ids: np.ndarray
	types: np.ndarray
	cell: np.ndarray
	origin: np.ndarray
	velocities: np.ndarray
	scaled_positions: np.ndarray | None
	time_fs: float | None = None


def read_masses(data_file: Path, type_elements: str = "") -> dict[int, tuple[str, float]]:
	"""Read actual simulation masses and labels from a LAMMPS data file.

	Args:
		data_file: conf.lmp/read_data file containing a Masses section.
		type_elements: Optional explicit mapping, for example ``1=N,2=H``.

	Returns:
		Type number mapped to element label and mass in g/mol.

	Raises:
		ValueError: Missing masses, labels, or invalid entries.
	"""
	labels = {}
	if type_elements:
		for entry in type_elements.split(","):
			type_number, element = entry.split("=")
			labels[int(type_number)] = element.strip()
	masses = {}
	section = ""
	for line in data_file.read_text().splitlines():
		body, _, comment = line.partition("#")
		fields = body.split()
		if not fields:
			continue
		if fields == ["Masses"]:
			section = "Masses"
			continue
		if fields == ["Atom", "Type", "Labels"]:
			section = "Labels"
			continue
		if not fields[0].isdigit():
			section = ""
			continue
		if section == "Labels":
			labels.setdefault(int(fields[0]), fields[1])
		elif section == "Masses":
			type_number, mass = int(fields[0]), float(fields[1])
			if type_number in masses or not math.isfinite(mass) or mass <= 0:
				raise ValueError("Duplicate or invalid mass in Masses section")
			masses[type_number] = mass
			if comment.split():
				labels.setdefault(type_number, comment.split()[0])
	if not masses:
		raise ValueError("No Masses section found in data file")
	for type_number in masses:
		if not re.fullmatch(r"[A-Z][a-z]?", labels.get(type_number, "")):
			raise ValueError(f"Type {type_number}: supply element with --type-elements")
	return {number: (labels[number], mass) for number, mass in masses.items()}


def required_line(stream: TextIO) -> str:
	"""Read one mandatory line, rejecting an incomplete frame."""
	line = stream.readline()
	if not line:
		raise ValueError("Truncated dump frame")
	return line.strip()


def read_dump(dump_file: Path, units: str, type_labels: dict[int, str] | None = None) -> Iterator[Frame]:
	"""Yield frames from orthogonal or restricted-triclinic periodic dumps.

	Args:
		dump_file: Custom dump with id, type, vx, vy, and vz columns.
		units: ``metal`` (Å/ps) or ``real`` (Å/fs), converted to Å/fs.
		type_labels: Optional conf-derived labels to check an element column.

	Yields:
		Frames sorted by immutable atom ID; coordinates are optional.

	Raises:
		ValueError: Invalid headers, IDs, geometry, or nonfinite values.
	"""
	if units not in {"metal", "real"}:
		raise ValueError("Only explicit metal or real units are supported")
	velocity_factor = 0.001 if units == "metal" else 1.0
	time_factor = 1000. if units == "metal" else 1.
	opener = gzip.open if dump_file.suffix == ".gz" else open
	with opener(dump_file, "rt") as stream:
		while True:
			line = stream.readline()
			if not line:
				return
			time_fs = None
			while line.strip() in {"ITEM: TIME", "ITEM: UNITS"}:
				value = required_line(stream)
				if line.strip() == "ITEM: UNITS":
					if value != units:
						raise ValueError("Dump UNITS header disagrees with explicit --units")
				else:
					time_fs = float(value) * time_factor
					if not math.isfinite(time_fs):
						raise ValueError("Nonfinite TIME header")
				line = required_line(stream)
			if line.strip() != "ITEM: TIMESTEP":
				raise ValueError("Expected ITEM: TIMESTEP")
			step = int(required_line(stream))
			if required_line(stream) != "ITEM: NUMBER OF ATOMS":
				raise ValueError("Expected ITEM: NUMBER OF ATOMS")
			atom_count = int(required_line(stream))
			if atom_count <= 0:
				raise ValueError("Empty dump frame")
			box_header = required_line(stream).split()
			if box_header[:3] != ["ITEM:", "BOX", "BOUNDS"]:
				raise ValueError("Expected BOX BOUNDS")
			triclinic = box_header[3:6] == ["xy", "xz", "yz"]
			flags = box_header[6:] if triclinic else box_header[3:]
			if flags != ["pp", "pp", "pp"]:
				raise ValueError("Require periodic orthogonal/restricted-triclinic box")
			bounds = np.array([list(map(float, required_line(stream).split())) for _ in range(3)])
			if bounds.shape != (3, 3 if triclinic else 2) or not np.isfinite(bounds).all():
				raise ValueError("Invalid BOX BOUNDS")
			xy, xz, yz = bounds[:, 2] if triclinic else (0., 0., 0.)
			origin = bounds[:, 0].copy()
			upper = bounds[:, 1].copy()
			origin[0] -= min(0., xy, xz, xy + xz)
			upper[0] -= max(0., xy, xz, xy + xz)
			origin[1] -= min(0., yz)
			upper[1] -= max(0., yz)
			lengths = upper - origin
			if np.any(lengths <= 0):
				raise ValueError("Nonpositive cell length")
			cell = np.array([[lengths[0], xy, xz], [0., lengths[1], yz], [0., 0., lengths[2]]])
			atom_header = required_line(stream).split()
			if atom_header[:2] != ["ITEM:", "ATOMS"]:
				raise ValueError("Expected ITEM: ATOMS")
			columns = atom_header[2:]
			if len(set(columns)) != len(columns) or not {"id", "type", "vx", "vy", "vz"}.issubset(columns):
				raise ValueError("Require unique id/type/vx/vy/vz columns")
			position_names = next((names for names in (("xs", "ys", "zs"), ("xu", "yu", "zu"), ("x", "y", "z")) if set(names).issubset(columns)), ())
			numeric_names = ["id", "type", "vx", "vy", "vz", *position_names]
			numeric_columns = [columns.index(name) for name in numeric_names]
			rows, elements = [], []
			for _ in range(atom_count):
				fields = required_line(stream).split()
				if len(fields) != len(columns):
					raise ValueError("Atom row does not match columns")
				rows.append([float(fields[index]) for index in numeric_columns])
				if "element" in columns:
					elements.append(fields[columns.index("element")])
			values = np.asarray(rows)
			if not np.isfinite(values).all():
				raise ValueError("Nonfinite atom value")
			ids_raw, types_raw = values[:, 0], values[:, 1]
			if np.any(ids_raw != np.floor(ids_raw)) or np.any(types_raw != np.floor(types_raw)):
				raise ValueError("IDs and types must be integers")
			ids, types = ids_raw.astype(np.int64), types_raw.astype(np.int64)
			if np.any(ids <= 0) or np.any(types <= 0) or len(set(ids)) != atom_count:
				raise ValueError("Invalid or duplicate atom ID/type")
			if elements and type_labels is not None:
				for number, element in zip(types, elements):
					if type_labels.get(int(number)) != element:
						raise ValueError("Dump element column disagrees with conf type label")
			order = np.argsort(ids)
			velocities = values[:, 2:5][order] * velocity_factor
			positions = None
			if position_names:
				positions = values[:, 5:8][order]
				if position_names[0] != "xs":
					positions = np.linalg.solve(cell, (positions - origin).T).T
				positions %= 1.0
			yield Frame(step, ids[order], types[order], cell, origin, velocities, positions, time_fs)


def sha256_file(path: Path) -> str:
	"""Return the SHA-256 digest of one read-only trajectory input.

	Args:
		path: Existing input file to identify in handoff metadata.

	Returns:
		Lowercase hexadecimal SHA-256 digest.
	"""
	digest = hashlib.sha256()
	with path.open("rb") as stream:
		for chunk in iter(lambda: stream.read(1024 * 1024), b""):
			digest.update(chunk)
	return digest.hexdigest()


def frames_match_at_seam(previous: Frame, current: Frame) -> bool:
	"""Check whether two repeated-timestep frames are exactly one physical frame.

	Args:
		previous: Last retained frame from the preceding dump block.
		current: First candidate frame from the next dump block.

	Returns:
		Whether all fields that define a trajectory point are exactly equal.
	"""
	return (previous.step == current.step and previous.time_fs == current.time_fs
		and np.array_equal(previous.ids, current.ids) and np.array_equal(previous.types, current.types)
		and np.array_equal(previous.cell, current.cell) and np.array_equal(previous.origin, current.origin)
		and np.array_equal(previous.velocities, current.velocities)
		and ((previous.scaled_positions is None and current.scaled_positions is None)
			or (previous.scaled_positions is not None and current.scaled_positions is not None
				and np.array_equal(previous.scaled_positions, current.scaled_positions))))


def ingest_dumps(dump_files: list[Path], data_file: Path, output_dir: Path, units: str,
		timestep_fs: float, type_elements: str = "", write_xdatcar: bool = False) -> dict:
	"""Stream one or more validated LAMMPS dumps; optionally export positions.

	Args:
		dump_files: Ordered LAMMPS custom dump blocks, each read-only.
		data_file: Simulation mass/type-label metadata, read-only.
		output_dir: New directory; existing directories are never overwritten.
		units: Explicit LAMMPS metal or real unit convention.
		timestep_fs: Integration timestep in fs, not dump frame spacing.
		type_elements: Explicit type-to-element override if conf lacks labels.
		write_xdatcar: Export grouped, wrapped fractional positions.

	Returns:
		Metadata for a float64 (frame, atom, Cartesian axis) velocity memmap.

	Raises:
		ValueError: Empty/repeated inputs, inconsistent blocks, or an invalid seam.
	"""
	if not math.isfinite(timestep_fs) or timestep_fs <= 0:
		raise ValueError("Positive integration timestep in fs required")
	if not dump_files:
		raise ValueError("Supply at least one dump block")
	if len({path.resolve() for path in dump_files}) != len(dump_files):
		raise ValueError("A dump block was supplied more than once")
	mass_map = read_masses(data_file, type_elements)
	output_dir.mkdir(parents=True, exist_ok=False)
	first = None
	previous = None
	stride = None
	frame_count = 0
	input_records = []
	xdatcar = (output_dir / "XDATCAR").open("x") if write_xdatcar else None
	try:
		with (output_dir / "velocities.bin").open("xb") as binary:
			for file_index, dump_file in enumerate(dump_files):
				frames_read = 0
				frames_written = 0
				dropped_boundary_duplicate = False
				for frame in read_dump(dump_file, units, {number: value[0] for number, value in mass_map.items()}):
					frames_read += 1
					if first is None:
						first = frame
						if not set(frame.types).issubset(mass_map):
							raise ValueError("Dump type absent from conf Masses section")
						# Species are atomic elements; multiple equal-mass types are merged.
						labels = sorted({mass_map[int(number)][0] for number in frame.types})
						atom_labels = [mass_map[int(number)][0] for number in frame.types]
						groups = [np.flatnonzero(np.array(atom_labels) == label) for label in labels]
						masses = [mass_map[int(number)][1] for number in frame.types]
						for group in groups:
							if len({masses[index] for index in group}) != 1:
								raise ValueError("Same element has unequal masses; isotope/mass-rescaled mixing is unsupported")
						grouped = np.concatenate(groups)
						if xdatcar:
							xdatcar.write("LAMMPS direct-velocity frontend; positions only\n1.0\n")
							for vector in frame.cell.T:
								xdatcar.write(" ".join(f"{value:.17g}" for value in vector) + "\n")
							xdatcar.write(" ".join(labels) + " \n" + " ".join(str(len(group)) for group in groups) + "\n")
					elif not (np.array_equal(frame.ids, first.ids) and np.array_equal(frame.types, first.types)):
						raise ValueError("Atom IDs/types changed between frames")
					elif not (np.array_equal(frame.cell, first.cell) and np.array_equal(frame.origin, first.origin)):
						raise ValueError("Box/origin changed; require fixed-volume entropy production")
					if (frame.time_fs is None) != (first.time_fs is None):
						raise ValueError("TIME header appeared/disappeared between frames")
					if frame.time_fs is not None:
						expected_time = first.time_fs + (frame.step - first.step) * timestep_fs
						# Only %.16g time-text and floating-arithmetic roundoff is allowed.
						roundoff = 16. * (math.ulp(frame.time_fs) + math.ulp(expected_time) + math.ulp(first.time_fs))
						if abs(frame.time_fs - expected_time) > roundoff:
							raise ValueError("TIME header disagrees with timesteps/integration timestep")
					if previous is not None and frame.step == previous.step:
						if file_index == 0 or frames_read != 1 or dropped_boundary_duplicate or not frames_match_at_seam(previous, frame):
							raise ValueError("Only one exactly matching first-frame seam duplicate may be dropped")
						dropped_boundary_duplicate = True
						continue
					if previous is not None:
						difference = frame.step - previous.step
						if difference <= 0 or (stride is not None and difference != stride):
							raise ValueError("Reversed, overlapping, or irregular timestep seam")
						stride = difference
					frame.velocities.tofile(binary)
					frame_count += 1
					frames_written += 1
					previous = frame
					if xdatcar:
						if frame.scaled_positions is None:
							raise ValueError("XDATCAR export requires position columns")
						xdatcar.write(f"Direct configuration= {frame_count}\n")
						for position in frame.scaled_positions[grouped]:
							xdatcar.write(" ".join(f"{value:.17g}" for value in position) + "\n")
				if frames_read == 0:
					raise ValueError("Empty dump block")
				input_records.append({"path": str(dump_file.resolve()), "sha256": sha256_file(dump_file),
					"frames_read": frames_read, "frames_written": frames_written,
					"dropped_exact_boundary_duplicate": dropped_boundary_duplicate})
	finally:
		if xdatcar:
			xdatcar.close()
	if first is None or frame_count < 2:
		raise ValueError("At least two complete frames required")
	metadata = {"dump_files": input_records, "data_file": str(data_file.resolve()),
		"units": units, "timestep_fs": timestep_fs, "frame_spacing_fs": timestep_fs * stride,
		"first_step": first.step, "last_step": previous.step, "frames": frame_count,
		"first_time_fs": first.time_fs,
		"ids": first.ids.tolist(), "types": first.types.tolist(), "masses_g_mol": masses,
		"species": labels, "species_indices": [group.tolist() for group in groups],
		"cell_columns_angstrom": first.cell.tolist(), "volume_angstrom3": float(np.linalg.det(first.cell)),
		"velocity_unit": "angstrom/fs", "complete": True}
	(output_dir / "trajectory.json").write_text(json.dumps(metadata, indent=2) + "\n")
	return metadata


def ingest_dump(dump_file: Path, data_file: Path, output_dir: Path, units: str,
		timestep_fs: float, type_elements: str = "", write_xdatcar: bool = False) -> dict:
	"""Ingest one dump through the multi-block validation path.

	Args:
		dump_file: One read-only LAMMPS custom dump.
		data_file: Simulation mass/type-label metadata, read-only.
		output_dir: New output directory.
		units: Explicit metal or real LAMMPS unit convention.
		timestep_fs: Integration timestep in fs.
		type_elements: Optional explicit type-to-element mapping.
		write_xdatcar: Export grouped fractional coordinates if present.

	Returns:
		Validated cache metadata.
	"""
	return ingest_dumps([dump_file], data_file, output_dir, units, timestep_fs, type_elements, write_xdatcar)


def fft_vacf(velocities: np.ndarray, species_indices: list[list[int]], masses: np.ndarray,
		max_lag: int, start_frame: int = 0, block_frames: int | None = None,
		atom_chunk_size: int = 16) -> dict[str, np.ndarray]:
	"""Compute exactly the upstream atom/time-origin averaged VACF via FFT.

	For each species and Cartesian direction, divide the linear pair sum by
	N_species times the number of available origins. Subtract one mass-weighted
	COM velocity averaged over the whole selected trajectory, as upstream does.
	Blocks prohibit cross-block origins and supply independent block diagnostics.

	Args:
		velocities: Float64 Å/fs array or disk memmap, shape (frame, atom, 3).
		species_indices: Atom indices for each elemental species.
		masses: Actual per-atom simulation masses, in g/mol.
		max_lag: Maximum lag in stored frames; zero lag is included.
		start_frame: Explicit equilibration cutoff; no upstream ratio heuristic.
		block_frames: Optional nonoverlapping block size; final partial block kept.
		atom_chunk_size: FFT atom tile size, a memory/performance control only.

	Returns:
		Raw and normalized Cartesian/total VACFs, origin counts and block VACFs.
	"""
	frame_count, atom_count, axes = velocities.shape
	selected_count = frame_count - start_frame
	if axes != 3 or atom_count < 2 or not 0 <= start_frame < frame_count - 1:
		raise ValueError("Require >=2 atoms and >=2 selected frames")
	if masses.shape != (atom_count,) or not np.isfinite(masses).all() or np.any(masses <= 0):
		raise ValueError("Invalid per-atom masses")
	if atom_chunk_size < 1 or max_lag < 1:
		raise ValueError("Positive lag and atom chunk size required")
	covered = [index for group in species_indices for index in group]
	if sorted(covered) != list(range(atom_count)) or any(not group for group in species_indices):
		raise ValueError("Species groups must partition every atom exactly once")
	block_frames = selected_count if block_frames is None else block_frames
	if block_frames <= max_lag or selected_count <= max_lag:
		raise ValueError("Selected trajectory and blocks must exceed maximum lag")
	com_sum = np.zeros(3)
	for begin in range(start_frame, frame_count, block_frames):
		end = min(begin + block_frames, frame_count)
		for atom_begin in range(0, atom_count, atom_chunk_size):
			atom_end = min(atom_begin + atom_chunk_size, atom_count)
			chunk = np.asarray(velocities[begin:end, atom_begin:atom_end, :])
			if not np.isfinite(chunk).all():
				raise ValueError("Nonfinite cached velocity")
			com_sum += np.einsum("tac,a->c", chunk, masses[atom_begin:atom_end])
	com = com_sum / (selected_count * masses.sum())
	pair_sum = np.zeros((max_lag + 1, len(species_indices), 3))
	origins = np.zeros(max_lag + 1, dtype=np.int64)
	blocks = []
	kinetic_sum = 0.
	for begin in range(start_frame, frame_count, block_frames):
		end = min(begin + block_frames, frame_count)
		length = end - begin
		block_lag = min(max_lag, length - 1)
		fft_length = 1 << (2 * length - 1).bit_length()
		block_pairs = np.zeros_like(pair_sum)
		for species, group in enumerate(species_indices):
			for atom_begin in range(0, len(group), atom_chunk_size):
				indices = group[atom_begin:atom_begin + atom_chunk_size]
				for axis in range(3):
					chunk = np.array(velocities[begin:end, indices, axis], dtype=float) - com[axis]
					kinetic_sum += float(np.einsum("ta,a,ta->", chunk, masses[indices], chunk))
					transformed = np.fft.rfft(chunk, n=fft_length, axis=0)
					power = np.sum(transformed.real**2 + transformed.imag**2, axis=1)
					block_pairs[:block_lag + 1, species, axis] += np.fft.irfft(power, n=fft_length)[:block_lag + 1]
		available = np.maximum(length - np.arange(max_lag + 1), 0)
		origins += available
		pair_sum += block_pairs
		block_raw = np.full_like(pair_sum, np.nan)
		for species, group in enumerate(species_indices):
			block_raw[:block_lag + 1, species] = block_pairs[:block_lag + 1, species] / (available[:block_lag + 1, None] * len(group))
		blocks.append(block_raw)
	raw_axis = pair_sum / origins[:, None, None] / np.array([len(group) for group in species_indices])[None, :, None]
	raw = raw_axis.sum(axis=2)
	if np.any(raw_axis[0] <= 0):
		raise ValueError("Zero Cartesian kinetic variance; normalized directional VACF undefined")
	# 1 (g/mol)*(Å/fs)^2 = 10^7/Rgas kelvin; free atoms with COM removed.
	temperature = kinetic_sum * 1.e7 / (8.314472 * (3 * atom_count - 3) * selected_count)
	return {"raw": raw, "raw_axis": raw_axis, "vacf": raw / raw[0],
		"vacf_axis": raw_axis / raw_axis[0], "origins": origins,
		"block_raw_axis": np.array(blocks), "com_angstrom_fs": com,
		"temperature_K": np.array(temperature)}


def diagnostic_vdos(vacf: np.ndarray, spacing_fs: float, damping_fs: float | None) -> tuple[np.ndarray, np.ndarray]:
	"""Cosine-transform the VACF with trapezoidal endpoints (diagnostic only).

	Args:
		vacf: Normalized lag-first VACF, any trailing species/axis dimensions.
		spacing_fs: Stored-frame separation in fs.
		damping_fs: Optional Gaussian damping reaches 0.1 at this lag in fs.

	Returns:
		Frequency in THz and F(nu) in fs. Integral 4F dnu should approach one.
	"""
	if not math.isfinite(spacing_fs) or spacing_fs <= 0 or (damping_fs is not None and (not math.isfinite(damping_fs) or damping_fs <= 0)):
		raise ValueError("Positive frame spacing and damping times required")
	lag_count = vacf.shape[0]
	weighted = np.array(vacf, dtype=float)
	if damping_fs is not None:
		damping = np.exp(-math.log(10.) * (np.arange(lag_count) * spacing_fs / damping_fs)**2)
		weighted *= damping.reshape((-1,) + (1,) * (vacf.ndim - 1))
	weighted[0] *= 0.5
	weighted[-1] *= 0.5
	fft_length = 1 << (4 * (lag_count - 1)).bit_length()
	density = np.fft.rfft(weighted, n=fft_length, axis=0).real * spacing_fs
	return np.fft.rfftfreq(fft_length, spacing_fs) * 1000., density


def plateau_cutoffs_fs(vacf: np.ndarray, spacing_fs: float, cap_fs: float,
		tolerance: float = 0.01, hold_fs: float = 500.) -> np.ndarray:
	"""Choose a VACF cutoff per species from the plateau of the running VACF integral.

	Conceptually: the self-diffusion coefficient is the long-time limit of the running integral
	I(t) = int_0^t C(t') dt' of the normalized VACF, and the zero-frequency VDOS that fixes the
	2PT-MF gas fraction is proportional to it. A cutoff shorter than the time I(t) needs to settle
	truncates the diffusive tail and biases D low. The cutoff of a species is therefore the first
	lag t_p after which I stays within ``tolerance`` (relative to I(t_p)) for ``hold_fs``; if I
	never settles inside the cap, the cap is used.

	Args:
		vacf: Normalized total VACF, shape (lags, species), lag 0 included, frame spacing ``spacing_fs``.
		spacing_fs: Frame spacing in fs.
		cap_fs: Upper limit of every cutoff in fs; the VACF must reach it.
		tolerance: Allowed relative drift of the running integral.
		hold_fs: Time in fs over which the integral must stay within the tolerance.

	Returns:
		Cutoff in fs per species, a whole number of frames, at most ``cap_fs``.

	Raises:
		ValueError: Nonpositive inputs or a VACF shorter than the cap.
	"""
	if not (spacing_fs > 0 and cap_fs > 0 and hold_fs > 0 and tolerance > 0):
		raise ValueError("Positive spacing, cap, hold time and tolerance required")
	cap = int(round(cap_fs / spacing_fs))
	hold = max(1, int(round(hold_fs / spacing_fs)))
	if vacf.shape[0] < cap + 1:
		raise ValueError("VACF is shorter than the cutoff cap")
	cutoffs = []
	for species in range(vacf.shape[1]):
		curve = vacf[:cap + 1, species]
		integral = np.concatenate(([0.], np.cumsum(0.5 * (curve[1:] + curve[:-1]) * spacing_fs)))
		cutoff = cap
		if cap >= hold:
			# Row i holds I(t_i .. t_i + hold); settled when the whole row stays within tolerance of I(t_i).
			windows = np.lib.stride_tricks.sliding_window_view(integral, hold + 1)
			start = integral[:cap - hold + 1]
			settled = np.flatnonzero(np.max(np.abs(windows - start[:, None]), axis=1) <= tolerance * np.abs(start))
			if settled.size:
				cutoff = int(settled[0])
		cutoffs.append(min(max(cutoff, 8), cap) * spacing_fs)  # the core needs >= 8 lag intervals (never beyond the cap)
	return np.array(cutoffs)


DEFAULT_CUTOFF_FS = 500.  # long-standing VACF cutoff (0.5 ps) of the fixed mode and of the Gaussian damping


def analyze_cache(output_dir: Path, max_lag_fs: float | None = None, start_frame: int = 0,
		block_frames: int | None = None, atom_chunk_size: int = 16,
		damping_fs: float | None = None, cutoff_mode: str = "fixed",
		plateau_tolerance: float = 0.01, plateau_hold_fs: float = 500.) -> dict:
	"""Write VACF diagnostics and an explicit handoff for the original entropy core.

	Two cutoff modes decide the longest VACF lag handed to the core (the VACF at a given lag does not depend on the cutoff):

	* ``fixed`` (default): every species is cut at ``max_lag_fs`` (default 500 fs); the handoff is
	  exactly the historical one.
	* ``plateau``: ``max_lag_fs`` is only an upper cap (default: 1/6 of the selected window) and each species is
	  cut where its running VACF integral has settled (``plateau_cutoffs_fs``). The handoff then carries the
	  longest cutoff and a trailing ``# CUTOFF_FS`` line with the per-species values, from which the builder
	  sets the per-species Gaussian damping (0.1 at the species' cutoff).

	Args:
		output_dir: Cache directory made by ``ingest_dumps``; must not hold analysis files yet.
		max_lag_fs: Cutoff (fixed) or cutoff cap (plateau) in fs; None selects the default of the mode.
		start_frame: Explicit equilibration cutoff in frames.
		block_frames: Optional nonoverlapping block size for pair blocking.
		atom_chunk_size: FFT atom tile size (memory/performance only).
		damping_fs: Optional damping of the diagnostic Python VDOS only; the core damping is set by the builder.
		cutoff_mode: ``fixed`` or ``plateau``.
		plateau_tolerance: Plateau mode: allowed relative drift of the running integral.
		plateau_hold_fs: Plateau mode: time in fs over which the integral must stay within the tolerance.

	Returns:
		The analysis record also written to ``analysis.json``.
	"""
	metadata = json.loads((output_dir / "trajectory.json").read_text())
	spacing = metadata["frame_spacing_fs"]
	if cutoff_mode not in {"fixed", "plateau"}:
		raise ValueError("cutoff_mode must be fixed or plateau")
	if max_lag_fs is None:
		window_fs = (metadata["frames"] - start_frame) * spacing
		max_lag_fs = DEFAULT_CUTOFF_FS if cutoff_mode == "fixed" else window_fs / 6.
	if not math.isfinite(max_lag_fs) or max_lag_fs <= 0:
		raise ValueError("Positive finite maximum lag in fs required")
	max_lag = int(max_lag_fs / spacing)
	velocities = np.memmap(output_dir / "velocities.bin", mode="r", dtype=np.float64,
		shape=(metadata["frames"], len(metadata["ids"]), 3))
	results = fft_vacf(velocities, metadata["species_indices"], np.array(metadata["masses_g_mol"]),
		max_lag, start_frame, block_frames, atom_chunk_size)
	if cutoff_mode == "plateau":
		cutoffs_fs = plateau_cutoffs_fs(results["vacf"], spacing, max_lag * spacing, plateau_tolerance, plateau_hold_fs)
		handoff_lag = int(round(cutoffs_fs.max() / spacing))
	else:
		cutoffs_fs = np.full(len(metadata["species"]), max_lag * spacing)
		handoff_lag = max_lag
	for name in ("vacf.npz", "vacf.tsv", "vdos.tsv", "core_handoff.txt", "analysis.json"):
		if (output_dir / name).exists():
			raise FileExistsError(f"Refuse to overwrite {name}")
	times = np.arange(max_lag + 1) * spacing
	np.savez(output_dir / "vacf.npz", time_fs=times, **results)
	np.savetxt(output_dir / "vacf.tsv", np.column_stack((times, results["vacf"])),
		header="time_fs " + " ".join(metadata["species"]))
	frequencies, density = diagnostic_vdos(results["vacf"], spacing, damping_fs)
	np.savetxt(output_dir / "vdos.tsv", np.column_stack((frequencies, density)),
		header="frequency_THz F_fs_" + " F_fs_".join(metadata["species"]) + "; diagnostic_trapezoidal_not_upstream_NR")
	with (output_dir / "core_handoff.txt").open("x") as stream:
		stream.write("VACF_HANDOFF_V1\n")
		stream.write(f"{len(metadata['species'])} {len(metadata['ids'])} {handoff_lag} {spacing:.17g} {float(results['temperature_K']):.17g} {metadata['volume_angstrom3']:.17g}\n")
		for species, group in enumerate(metadata["species_indices"]):
			values = [len(group), metadata["masses_g_mol"][group[0]], results["raw"][0, species], *results["raw_axis"][0, species]]
			stream.write(metadata["species"][species] + " " + " ".join(f"{value:.17g}" for value in values) + "\n")
		for lag, time in enumerate(times[:handoff_lag + 1]):
			values = [time, *results["vacf"][lag], *results["vacf_axis"][lag].reshape(-1)]
			stream.write(" ".join(f"{value:.17g}" for value in values) + "\n")
		if cutoff_mode == "plateau":
			# Never read by the core (it stops after the lag rows); the builder uses it for per-species damping.
			stream.write("# CUTOFF_FS " + " ".join(f"{name}={cutoff:.17g}" for name, cutoff in zip(metadata["species"], cutoffs_fs)) + "\n")
	analysis = {"start_frame": start_frame, "max_lag_frames": max_lag, "max_lag_fs": max_lag * spacing,
		"block_frames": block_frames, "blocks": len(results["block_raw_axis"]), "damping_fs": damping_fs,
		"temperature_K": float(results["temperature_K"]), "com_angstrom_fs": results["com_angstrom_fs"].tolist(),
		"VDOS_sum_rule_4F": (2. * np.sum((density[:-1] + density[1:]) * np.diff(frequencies)[:, None] / 1000., axis=0)).tolist(),
		"entropy_computed": False, "molecular_entropy_validated": False,
		"warnings": ["Atomic elemental VACF is not a validated molecular entropy model.",
			"Temperature assumes flexible atoms, 3N-3 DOF; rigid/SHAKE systems unsupported.",
			"Python VDOS is diagnostic; original Fortran cosine integration should consume core_handoff.txt."],
		"cutoff_mode": cutoff_mode, "cutoff_fs": dict(zip(metadata["species"], cutoffs_fs.tolist())),
		"handoff_max_lag_frames": handoff_lag}
	if cutoff_mode == "plateau":
		analysis["plateau"] = {"cap_fs": max_lag * spacing, "tolerance": plateau_tolerance, "hold_fs": plateau_hold_fs}
	(output_dir / "analysis.json").write_text(json.dumps(analysis, indent=2) + "\n")
	return analysis


def main() -> None:
	"""Parse command-line options and report failures without an entropy claim."""
	parser = argparse.ArgumentParser(description=__doc__)
	parser.add_argument("--dump", type=Path, nargs="+", required=True,
		help="ordered dump block(s); an exact first-frame seam duplicate is dropped")
	parser.add_argument("--data", type=Path, required=True, help="conf.lmp with Masses/type labels")
	parser.add_argument("--output", type=Path, required=True, help="new output directory")
	parser.add_argument("--units", choices=("metal", "real"), required=True)
	parser.add_argument("--timestep-fs", type=float, required=True)
	parser.add_argument("--type-elements", default="")
	parser.add_argument("--max-lag-fs", type=float, help="VACF cutoff: longest lag kept, default 500 fs (fixed mode); "
		"in plateau mode only the upper cap of the per-species cutoffs, default 1/6 of the selected window")
	parser.add_argument("--cutoff-mode", choices=("fixed", "plateau"), default="fixed",
		help="fixed: one cutoff for all species (default); plateau: per species, where the running integral of its VACF has settled")
	parser.add_argument("--plateau-tolerance", type=float, default=0.01, help="plateau mode: allowed relative drift of the running integral")
	parser.add_argument("--plateau-hold-fs", type=float, default=500., help="plateau mode: time over which it must stay within the tolerance")
	parser.add_argument("--start-frame", type=int, default=0)
	parser.add_argument("--block-frames", type=int)
	parser.add_argument("--atom-chunk-size", type=int, default=16)
	parser.add_argument("--damping-fs", type=float)
	parser.add_argument("--xdatcar", action="store_true")
	arguments = parser.parse_args()
	try:
		ingest_dumps(arguments.dump, arguments.data, arguments.output, arguments.units,
			arguments.timestep_fs, arguments.type_elements, arguments.xdatcar)
		analysis = analyze_cache(arguments.output, arguments.max_lag_fs, arguments.start_frame,
			arguments.block_frames, arguments.atom_chunk_size, arguments.damping_fs,
			arguments.cutoff_mode, arguments.plateau_tolerance, arguments.plateau_hold_fs)
	except (ValueError, OSError) as error:
		parser.exit(2, f"Stopped: {error}\nNo entropy result produced.\n")
	print(json.dumps(analysis, indent=2))


if __name__ == "__main__":
	main()
