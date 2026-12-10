#!/usr/bin/env python3
"""Make the small VACF_HANDOFF_V1 fixtures of the reference-fluid core tests from full-resolution handoffs.

Conceptually: the front end writes, per cutoff, a handoff holding the (normalized) velocity autocorrelation of every species and the
metadata the Fortran core needs (N, T, V, masses, raw zero-lag amplitudes).  The reference-fluid tests only need that file, not the
trajectory.  To keep each fixture at or below a few hundred kB it is thinned in time (every ``stride``-th lag, spacing multiplied by
``stride``) and written with 9 significant digits, gzip-compressed with a fixed header so that the bytes are reproducible.
The core entropy of the THINNED file is what the tests record; the shift relative to the full-resolution value is printed here.

Usage: make_reference_fluid_fixtures.py --source-root DIR [--out DIR]   (DIR holds the source handoffs, see REFERENCE_FLUIDS.md)
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path

# fixture name -> (source handoff relative to --source-root, stride)
SOURCES = {
	"lj_gas_rho0.05_T1.8.handoff.gz": ("VACF_LJ_code_check_20261110/analysis/gas_rc4/scan/fullL/cut160000_damp160000/core_handoff.txt", 8),
	"lj_dense_rho0.70_T1.8.handoff.gz": ("VACF_LJ_code_check_20261110/analysis/dense_rc4/scan/full/cut80000_damp80000/core_handoff.txt", 5),
	"lj_liquid_rho0.85_T0.9.handoff.gz": ("VACF_LJ_code_check_20261110/analysis/liquid_rc4/scan/full/cut4000_damp4000/core_handoff.txt", 1),
	"mgsio3_gs26_4000K.handoff.gz": ("He_pure_endmembers_2pt_20261107/leaves/P_MgSiO3_4000_GS26/scan/full/cut1000_damp1000/core_handoff.txt", 4),
}


def thin_handoff(text: str, stride: int, digits: int = 9) -> str:
	"""Keep every ``stride``-th lag of a handoff and rewrite the header spacing and lag count.

	Args:
		text: Full handoff text (``VACF_HANDOFF_V1``).
		stride: Keep lags 0, stride, 2 stride, ...; the longest kept lag is the largest multiple of stride.
		digits: Significant digits of the VACF columns (the species lines are copied unchanged).

	Returns:
		The thinned handoff text.
	"""
	lines = text.splitlines()
	fields = lines[1].split()
	species, lag, spacing = int(fields[0]), int(fields[2]), float(fields[3])
	rows = [line for line in lines[2 + species:] if line.strip() and not line.startswith("#")][: lag + 1]
	kept = lag // stride
	out = [lines[0], f"{fields[0]} {fields[1]} {kept} {spacing * stride:.10g} {fields[4]} {fields[5]}", *lines[2:2 + species]]
	for index in range(kept + 1):
		values = rows[index * stride].split()
		out.append(" ".join([f"{index * spacing * stride:.10g}"] + [f"{float(value):.{digits}g}" for value in values[1:]]))
	return "\n".join(out) + "\n"


def write_gzip(path: Path, text: str) -> None:
	"""Write ``text`` gzip-compressed with a fixed header (no file name, mtime 0), so the bytes are reproducible."""
	with path.open("wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=9) as stream:
		stream.write(text.encode())


def main() -> None:
	"""Write all fixtures and print name and size."""
	parser = argparse.ArgumentParser(description=__doc__)
	parser.add_argument("--source-root", type=Path, required=True, help="folder that holds the source handoffs listed in SOURCES")
	parser.add_argument("--out", type=Path, default=Path(__file__).parent)
	arguments = parser.parse_args()
	for name, (relative, stride) in SOURCES.items():
		source = arguments.source_root / relative
		write_gzip(arguments.out / name, thin_handoff(source.read_text(), stride))
		print(f"{name}\t{(arguments.out / name).stat().st_size}\tstride {stride}\t{source}")


if __name__ == "__main__":
	main()
