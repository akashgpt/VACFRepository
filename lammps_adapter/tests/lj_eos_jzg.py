#!/usr/bin/env python3
"""Lennard-Jones (12-6) equation of state of Johnson, Zollweg & Gubbins (JZG), Mol. Phys. 78, 591 (1993), in reduced units.

Conceptually: JZG fit a 32-parameter modified Benedict-Webb-Rubin form to MD data of the *full* LJ fluid (long-range tail added
analytically).  The excess Helmholtz energy per particle, a = A_ex/(N eps), is a sum of a_i(T) rho^i / i  (i = 1..8) and
b_i(T) G_i(rho) (i = 1..6), with G_1 = (1 - F)/(2 gamma), G_i = -(F rho^(2(i-1)) - 2(i-1) G_(i-1))/(2 gamma), F = exp(-gamma rho^2),
gamma = 3.  From a(T, rho): P = rho T + rho^2 da/drho, E_ex = a - T da/dT, S_ex = -da/dT (all per particle, k_B = eps = sigma = 1).

The 32 coefficients x_1..x_32 (paper Tables 5-6 and 10) were transcribed as text from the open-source teqp header
include/teqp/models/mie/lennardjones.hpp (class LJ126Johnson1993; NIST, github.com/usnistgov/teqp) and the formulas implemented
here independently; the implementation is checked by test_core_reference_fluids.py against the 48 MBWR values (P, E, S at 16 fluid
points) printed in Lin, Blanco & Goddard, J. Chem. Phys. 119, 11792 (2003), Table III, which are an independent use of the same EOS.
Test helper only: not part of the entropy pipeline.
"""

from __future__ import annotations

import math

GAMMA = 3.0
X = [None,
	0.8623085097507421, 2.976218765822098, -8.402230115796038, 0.1054136629203555, -0.8564583828174598,
	1.582759470107601, 0.7639421948305453, 1.753173414312048, 2.798291772190376e03, -4.8394220260857657e-2,
	0.9963265197721935, -3.698000291272493e01, 2.084012299434647e01, 8.305402124717285e01, -9.574799715203068e02,
	-1.477746229234994e02, 6.398607852471505e01, 1.603993673294834e01, 6.805916615864377e01, -2.791293578795945e03,
	-6.245128304568454, -8.116836104958410e03, 1.488735559561229e01, -1.059346754655084e04, -1.131607632802822e02,
	-8.867771540418822e03, -3.986982844450543e01, -4.689270299917261e03, 2.593535277438717e02, -2.694523589434903e03,
	-7.218487631550215e02, 1.721802063863269e02]


def a_coeffs(T: float) -> tuple[list[float], list[float]]:
	"""Return a_i(T) and dT-derivative da_i/dT for i = 1..8 (index 0 unused).

	Args:
		T: Reduced temperature T* = k T / eps.

	Returns:
		(a, da): lists of length 9.
	"""
	x, r = X, math.sqrt(T)
	a = [0.0, x[1] * T + x[2] * r + x[3] + x[4] / T + x[5] / T**2,
		x[6] * T + x[7] + x[8] / T + x[9] / T**2,
		x[10] * T + x[11] + x[12] / T,
		x[13],
		x[14] / T + x[15] / T**2,
		x[16] / T,
		x[17] / T + x[18] / T**2,
		x[19] / T**2]
	da = [0.0, x[1] + 0.5 * x[2] / r - x[4] / T**2 - 2 * x[5] / T**3,
		x[6] - x[8] / T**2 - 2 * x[9] / T**3,
		x[10] - x[12] / T**2,
		0.0,
		-x[14] / T**2 - 2 * x[15] / T**3,
		-x[16] / T**2,
		-x[17] / T**2 - 2 * x[18] / T**3,
		-2 * x[19] / T**3]
	return a, da


def b_coeffs(T: float) -> tuple[list[float], list[float]]:
	"""Return b_i(T) and db_i/dT for i = 1..6 (index 0 unused).

	Args:
		T: Reduced temperature.

	Returns:
		(b, db): lists of length 7.
	"""
	x = X
	b = [0.0, x[20] / T**2 + x[21] / T**3,
		x[22] / T**2 + x[23] / T**4,
		x[24] / T**2 + x[25] / T**3,
		x[26] / T**2 + x[27] / T**4,
		x[28] / T**2 + x[29] / T**3,
		x[30] / T**2 + x[31] / T**3 + x[32] / T**4]
	db = [0.0, -2 * x[20] / T**3 - 3 * x[21] / T**4,
		-2 * x[22] / T**3 - 4 * x[23] / T**5,
		-2 * x[24] / T**3 - 3 * x[25] / T**4,
		-2 * x[26] / T**3 - 4 * x[27] / T**5,
		-2 * x[28] / T**3 - 3 * x[29] / T**4,
		-2 * x[30] / T**3 - 3 * x[31] / T**4 - 4 * x[32] / T**5]
	return b, db


def g_funcs(rho: float) -> tuple[list[float], list[float]]:
	"""Return G_i(rho) and dG_i/drho for i = 1..6 (index 0 unused).

	Args:
		rho: Reduced density rho* = N sigma^3 / V.

	Returns:
		(G, dG): lists of length 7.
	"""
	F = math.exp(-GAMMA * rho**2)
	dF = -2 * GAMMA * rho * F
	G, dG = [0.0, (1 - F) / (2 * GAMMA)], [0.0, -dF / (2 * GAMMA)]
	for i in range(2, 7):
		p = 2 * (i - 1)
		G.append(-(F * rho**p - 2 * (i - 1) * G[i - 1]) / (2 * GAMMA))
		dG.append(-(dF * rho**p + F * p * rho**(p - 1) - 2 * (i - 1) * dG[i - 1]) / (2 * GAMMA))
	return G, dG


def lj_properties(T: float, rho: float) -> dict[str, float]:
	"""Full-LJ thermodynamic properties from the JZG equation of state.

	Args:
		T: Reduced temperature T*.
		rho: Reduced density rho*.

	Returns:
		Dict with a_ex (A_ex/N eps), p (P*), e_ex (E_ex/N eps), e_tot (kinetic 3T/2 + e_ex), s_ex (S_ex/N k),
		a_tot is not returned (needs the ideal-gas reference, see ideal_gas_entropy).
	"""
	a, da = a_coeffs(T)
	b, db = b_coeffs(T)
	G, dG = g_funcs(rho)
	A = sum(a[i] * rho**i / i for i in range(1, 9)) + sum(b[i] * G[i] for i in range(1, 7))
	dA_dT = sum(da[i] * rho**i / i for i in range(1, 9)) + sum(db[i] * G[i] for i in range(1, 7))
	dA_drho = sum(a[i] * rho**(i - 1) for i in range(1, 9)) + sum(b[i] * dG[i] for i in range(1, 7))
	e_ex = A - T * dA_dT
	return {"a_ex": A, "p": rho * T + rho**2 * dA_drho, "e_ex": e_ex, "e_tot": 1.5 * T + e_ex, "s_ex": -dA_dT}


def ideal_gas_entropy(T: float, rho: float, sigma_angstrom: float = 3.405, eps_over_k: float = 119.8, mass_amu: float = 39.948) -> float:
	"""Sackur-Tetrode entropy per atom (in k_B) of a monatomic ideal gas at reduced (T*, rho*) for a given LJ-to-SI mapping.

	S_id/(N k) = 5/2 - ln(rho Lambda^3), Lambda = h / sqrt(2 pi m k T).  This is the only place the physical mapping
	(sigma, eps/k, m) enters: S* = S_ig + S_ex and S_ex depends on (T*, rho*) alone.

	Args:
		T: Reduced temperature.
		rho: Reduced density.
		sigma_angstrom: LJ sigma in Angstrom.
		eps_over_k: eps / k_B in K.
		mass_amu: Atomic mass in g/mol.

	Returns:
		Ideal-gas entropy per atom in units of k_B.
	"""
	h, kB, NA = 6.62607015e-34, 1.380649e-23, 6.02214076e23
	Lambda = h / math.sqrt(2 * math.pi * mass_amu * 1e-3 / NA * kB * T * eps_over_k)
	return 2.5 - math.log(rho / (sigma_angstrom * 1e-10) ** 3 * Lambda**3)
