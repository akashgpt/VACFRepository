# Reference-fluid fixtures of `test_core_reference_fluids.py`

Each file is a thinned `VACF_HANDOFF_V1` handoff (normalized velocity autocorrelation of every species + N, T, V, masses, raw zero-lag
amplitudes), gzip-compressed with a fixed header (the bytes are guarded by git and by the regression test, no hash list is kept). Thinning = every `stride`-th lag, 9 significant digits (`make_reference_fluid_fixtures.py`
in this folder regenerates them byte-for-byte from the source handoffs below, whose paths are on the Stellar scratch of the lab).
The tests record the core's entropy of the THINNED file, so thinning never enters the expected numbers; the last column shows the shift it caused.

| fixture | bytes | source (full-resolution handoff) | stride -> spacing, lags | T (K), V (A^3), N |
|---|---|---|---|---|
| `lj_gas_rho0.05_T1.8.handoff.gz` | 61024 | `/scratch/gpfs/BURROWS/akashgpt/qmd_data/tests/VACF_LJ_code_check_20261110/analysis/gas_rc4/scan/fullL/cut160000_damp160000/core_handoff.txt` | 8 -> 64 fs, 2500 (160 ps) | 215.5609, 1617004.754, 2048 |
| `lj_dense_rho0.70_T1.8.handoff.gz` | 52682 | `.../VACF_LJ_code_check_20261110/analysis/dense_rc4/scan/full/cut80000_damp80000/core_handoff.txt` | 5 -> 40 fs, 2000 (80 ps) | 215.5460, 115500.339, 2048 |
| `lj_liquid_rho0.85_T0.9.handoff.gz` | 12919 | `.../VACF_LJ_code_check_20261110/analysis/liquid_rc4/scan/full/cut4000_damp4000/core_handoff.txt` | 1 -> 8 fs, 500 (4 ps) | 107.7769, 95117.927, 2048 |
| `mgsio3_gs26_4000K.handoff.gz` | 35286 | `/scratch/gpfs/BURROWS/akashgpt/qmd_data/tests/He_pure_endmembers_2pt_20261107/leaves/P_MgSiO3_4000_GS26/scan/full/cut1000_damp1000/core_handoff.txt` | 4 -> 2 fs, 500 (1 ps) | 3999.6414, 86641.8, 6860 (Mg 1372, O 4116, Si 1372) |

Origin of the LJ handoffs: argon-mapped LJ fluid (eps = 0.238 kcal/mol, sigma = 3.405 A, m = 39.948 g/mol), 2048 atoms, LAMMPS NVT, truncation 4 sigma,
800 ps, velocities every 8 fs (report `VACF_LJ_code_check_20261110/README.md`); the cutoff of each fixture is the cutoff of record of that report.
Origin of the MgSiO3 handoff: pure MgSiO3, 6860 atoms, i21 MLP, NVT 50 ps at 4000 K, V = 12.63 A^3/atom (Gilmore & Stixrude 2026 state), 1 ps cutoff = the PI-rule record
of `helpful_scripts/reviews/He_MgSiO3/tests/mixing_energetics_fig_20261110/gs26_mgsio3_comparison.tsv`.

## Expected numbers (k_B/atom; core `vacfout` "Entropy (Nk)" row, gfortran, core makefile flags)
| fixture | core total (recorded) | unweighted mean gas fraction (core `fgas_unwtd_mean`; MgSiO3 atom-weighted: 0.2564) | ideal-gas term | exact (JZG) | total - exact | full-resolution value (shift by thinning) |
|---|---|---|---|---|---|---|
| gas | 14.24302 (Lorentzian limit, unconverged tail solve) | 0.93408 | 14.18327 | 14.07076 | +0.1723 | 14.2420 (+0.001) |
| dense | 9.58541 | 0.49858 | 11.54411 | 9.50945 | +0.0760 | 9.58096 (+0.0045) |
| liquid | 6.89686 | 0.29322 | 10.31029 | 6.89820 | -0.0013 | 6.89686 (0) |
| mgsio3 | 11.13547 | 0.26903 | 14.30093 | - (published: 11.03 +- 0.24) | +0.105 vs published | 11.13198 (+0.0035) |

Spectrum sum rule (integral of 4 z_raw over frequency, per degree of freedom): gas 0.99995, dense 1.00041, liquid 1.00011, MgSiO3 0.99994 / 1.00013 / 1.00019 (Mg / O / Si).
Independent Sackur-Tetrode (CODATA 2018) vs the core (CODATA 2004): differences <= 2e-6.

## Things the tests encode on purpose
* **Gas-like LJ state: the recorded 14.24302 is NOT a memory-function result.** The memory-function tail match has no root there (Broyden stops at
  `MAXITS`, 500 iterations, at every cutoff >= 15 ps), so the number is the core's Lorentzian-limit value (Lin's gas model with the closed-form gas weight)
  from the last iterate of an unconverged solve. The stock core stops with a legacy `PAUSE` and gives no accepted number; the recorded value comes from a print-only
  rebuild (the three pauses of `broydn.f` turned into prints, the route of the helium/LJ pipelines). The test asserts that this recorded value lies +0.12 to +0.22 ABOVE the exact entropy
  (measured +0.172; a hard-sphere gas cannot carry the LJ attraction; Lin's own 2PT numbers are +0.10 to +0.22 high) and, separately, that the stock core yields no accepted number there.
  Four-moment route on the same spectrum (not tested): ~14.18.
* **When the Fortran core is changed to warn or fail loudly on a failed tail match** (no number change): the stock-core test is keyed on the outcome (run not accepted, no finite
  entropy row), not on the PAUSE text, so it should survive a printed warning; if the stock core starts returning a number at the gas state it fails by design. `relax_legacy_pauses`
  (test file) requires exactly three `pause '` statements in `broydn.f`: if that file changes, update it. The convention record is in the guide (`README.md`, "What the code computes",
  "Lennard-Jones code check").
* Liquid and dense are genuine memory-function values: liquid -0.001 and dense +0.076 against the exact JZG entropy.
* The LJ model is classical, the core weights the solid part quantum-mechanically (~0.03 k_B/atom), hence the +-0.03 window at the liquid and the dense window [+0.04, +0.11].
* `floating_point_exception_seen` is flaky (depends on the thinning stride; set for the MgSiO3 fixture) so the tests assert exit code 0, no PAUSE, finite VDOS and entropy row instead of the runner's `accepted` flag.
