#!/usr/bin/env python3
"""Create numerical atomic VACF handoff fixtures for bounded core smoke tests.

This file is a reproducible numerical fixture.  It is not a molecular-fluid
model, a thermodynamic result, or a replacement for a LAMMPS trajectory.  The
optional exponential gas term has an origin cusp and is a numerical stress
control, not a physically admissible finite-moment 2PT-MF gas reference.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path


RGAS_J_MOL_K = 8.314472


def write_gaussian_handoff(output: Path, lag_count: int = 512, spacing_fs: float = 0.1,
		correlation_fs: float = 5., temperature_kelvin: float = 1000.,
		volume_angstrom3: float = 10000., gas_fraction: float = 0.,
		gas_correlation_fs: float = 10., oscillator_angular_frequency_fs: float = 2.) -> None:
	"""Write a Gaussian or numerical gas-plus-oscillator VACF handoff fixture.

	Args:
		output: New handoff path; existing files are never overwritten.
		lag_count: Number of lag intervals, excluding neither the zero lag.
		spacing_fs: Uniform handoff time spacing in fs.
		correlation_fs: Gaussian correlation width in fs.
		temperature_kelvin: Positive temperature used for zero-lag raw amplitudes.
		volume_angstrom3: Positive fixed cell volume in cubic Angstrom.
		gas_fraction: Exponential stress-component weight in [0, 1), not a
			finite-moment physical gas VACF.
		gas_correlation_fs: Positive exponential correlation time in fs.
		oscillator_angular_frequency_fs: Positive Gaussian-band angular frequency.

	Raises:
		ValueError: Invalid finite positive fixture controls.
	"""
	values = (float(lag_count), spacing_fs, correlation_fs, temperature_kelvin, volume_angstrom3,
		gas_correlation_fs, oscillator_angular_frequency_fs)
	if (lag_count < 8 or not all(math.isfinite(value) and value > 0 for value in values)
			or not math.isfinite(gas_fraction) or not 0. <= gas_fraction < 1.):
		raise ValueError("Require >=8 lags and finite positive fixture controls")
	if output.exists():
		raise ValueError("Refuse to overwrite an existing handoff fixture")
	species = (("H", 1, 1.00794), ("N", 1, 14.0067))
	with output.open("x") as stream:
		stream.write("VACF_HANDOFF_V1\n")
		stream.write(f"{len(species)} 2 {lag_count} {spacing_fs:.17g} {temperature_kelvin:.17g} {volume_angstrom3:.17g}\n")
		for label, count, mass in species:
			raw_total = 3. * RGAS_J_MOL_K * temperature_kelvin * 1.e-7 / mass
			raw_axis = raw_total / 3.
			stream.write(f"{label} {count} {mass:.17g} {raw_total:.17g} {raw_axis:.17g} {raw_axis:.17g} {raw_axis:.17g}\n")
		for lag in range(lag_count + 1):
			time_fs = lag * spacing_fs
			correlation = math.exp(-0.5 * (time_fs / correlation_fs)**2)
			if gas_fraction:
				correlation = (gas_fraction * math.exp(-time_fs / gas_correlation_fs)
					+ (1. - gas_fraction) * correlation * math.cos(oscillator_angular_frequency_fs * time_fs))
			stream.write(f"{time_fs:.17g} {correlation:.17g} {correlation:.17g} "
				f"{correlation:.17g} {correlation:.17g} {correlation:.17g} {correlation:.17g} {correlation:.17g} {correlation:.17g}\n")


def main() -> None:
	"""Create one controlled Gaussian handoff fixture from CLI arguments."""
	parser = argparse.ArgumentParser(description=__doc__)
	parser.add_argument("--output", type=Path, required=True)
	parser.add_argument("--lag-count", type=int, default=512)
	parser.add_argument("--spacing-fs", type=float, default=0.1)
	parser.add_argument("--correlation-fs", type=float, default=5.)
	parser.add_argument("--temperature-kelvin", type=float, default=1000.)
	parser.add_argument("--volume-angstrom3", type=float, default=10000.)
	parser.add_argument("--gas-fraction", type=float, default=0.)
	parser.add_argument("--gas-correlation-fs", type=float, default=10.)
	parser.add_argument("--oscillator-angular-frequency-fs", type=float, default=2.)
	arguments = parser.parse_args()
	try:
		write_gaussian_handoff(arguments.output, arguments.lag_count, arguments.spacing_fs,
			arguments.correlation_fs, arguments.temperature_kelvin, arguments.volume_angstrom3,
			arguments.gas_fraction, arguments.gas_correlation_fs, arguments.oscillator_angular_frequency_fs)
	except (ValueError, OSError) as error:
		parser.exit(2, f"Stopped: {error}\n")


if __name__ == "__main__":
	main()
