# LAMMPS atomic VACF adapter: validated frontend, experimental fluid core

Conceptually, the Python frontend extracts an atomic, multiple-time-origin VACF
from LAMMPS direct velocities.  The experimental Fortran driver then supplies that
VACF and its physical metadata to copied upstream cosine-transform and 2PT-MF
regions.  It is not a replacement entropy model.  The original
`VACFRepository` remains untouched.  The atomic VACF frontend is validated by
the controls below.  Fluid 2PT-MF entropy and absolute molecular entropy remain
experimental scientific gates.

## Measured frontend status

`test_lammps_vacf.py` has 10 local NumPy tests passing in `ALCHEMY_env` with
Python 3.10 or newer, measured at 0.199 s on 2026-09-15.  They cover the
independent brute-force estimator, atom tiling, short final blocks, COM boosts,
ID sorting, real and metal units, fixed orthogonal and restricted-triclinic
cells, corrupt input failures, finite-time failures, and the diagnostic
Gaussian-transform sum rule.

The packaged local LAMMPS capability fixture
`tests/fixtures/capability.dump.gz` also passed.  It has five frames and tests
gzip, `ITEM: TIME`, `ITEM: UNITS`, and string `element` fields against
`capability.end.lmp` with the explicit `1=H,2=N` map.

The frontend accepts one or more ordered `--dump` blocks.  At every seam it
checks the VACF-relevant representation: timestep and optional time, IDs,
types, fixed cell and origin, direct velocities, and wrapped periodic
positions when positions were supplied.  One duplicated first frame of a new
block is dropped only if all of those checked fields are exactly equal at the
written precision.  The earlier equal frame is retained.  A later differing
overlap, a repeated internal frame, a reversed frame, or a nonuniform seam
raises an error.  The test has four gzip blocks, three exact duplicated seams,
and nine retained frames; it separately proves that a mismatched overlap is
rejected.  The handoff metadata records the absolute path, SHA-256, read count,
written count, and duplicate decision for every input block.  Unwrapped
coordinates and image flags are not cached or compared, and no MSD path exists.

This preserves one continuous velocity series without duplicate time origins.
It does not make separate blocks statistically independent.  Use
`--block-frames` only for VACF pair blocking and calculate entropy independently
per physical time block when assessing uncertainty.

The cache uses float64 `(frame, atom, Cartesian)` velocities, 24 bytes per
atom-frame.  For example, 200000 frames and 20000 atoms require about 96 GB.
Atom tiles reduce FFT working memory but not this cache requirement.

## Units and physical boundary

The parser converts `metal` velocities from Angstrom/ps to Angstrom/fs and
uses `real` velocities as Angstrom/fs.  It checks any `ITEM: UNITS` value
against `--units`.  Type masses come from the actual LAMMPS data file; a type
label must be present there or provided with `--type-elements`.  Element groups
with unequal masses are rejected rather than silently replaced by a periodic
table mass.

The VACF is the atomic self VACF over all available origins.  A single
mass-weighted mean COM velocity is subtracted over the selected window.  No
per-frame momentum reset or group-momentum averaging is applied.  The reported
kinetic temperature is therefore after COM removal, whereas the upstream code
calculates its historical temperature before its COM subtraction.  This is an
explicit interface difference, not a numerical parity claim.

`vdos.tsv` is only a Python trapezoidal diagnostic.  It is not the upstream
Numerical Recipes transform and produces no entropy.  `core_handoff.txt`
contains the normalized total and Cartesian VACFs, unmultiplied Cartesian raw
zero lags, masses, counts, selected-window temperature, volume, and spacing.
The upstream internal Cartesian zero-lag convention is three times the stored
axis raw amplitude; normalized directional curves are unchanged.

## Isolated original-core status

`build_fortran_handoff.py` copies only required upstream sources into a new
build directory.  It now includes unchanged `hunt.f`, which the retained
entropy tail calls.  It uses the upstream GNU Makefile flags
`-ffixed-line-length-136 -fdefault-real-8 -Wall -fno-automatic -O4`, omitting
only the macOS SDK link flag and bundled macOS objects.  The generated driver
adds input metadata, direct VACF loading, and pre-root checks that zero-frequency
VDOS, the second moment, and Delta are positive and valid.  It deliberately
does not clip negative finite-frequency bins or invent a tolerance; the copied
upstream first-negative-bin moment behavior remains in force.

The copied upstream source hashes and the unchanged entropy-tail hash are in
each `dependency_report.json`.  This byte evidence applies to copied core
regions, not to the entire generated driver and not to end-to-end numerical
parity.  The driver omits only trajectory reconstruction, trajectory derivative
diagnostics, theoretical VACF and conductivity output, and damping uncertainty
diagnostics.  Its retained directional diffusion uncertainty uses the exactly
equivalent three-axis population variance rather than cancellation-prone
E[x squared] minus E[x] squared.  No Numerical Recipes routine, VDOS moment,
or entropy equation is replaced.

`run_fortran_handoff.py` closes stdin and validates artifacts rather than
trusting the legacy program exit status: a legacy `PAUSE` can otherwise return
zero.  A run needs return code zero, a complete finite VDOS table with the
exact row count derived from the handoff lag count, the analogous gas VDOS
table for fluid mode, a finite final entropy row, no `PAUSE`, and no reported
floating-point exception.  This checks output completeness and arithmetic
markers only; it is not a physical-validity test.

The current small random fixture compiles but is rejected as an invalid core
estimate.  A reproducible positive Gaussian VACF control reaches finite VDOS,
moments, Gamma, hard-sphere gas fractions, and `bfind4`; the unchanged upstream
high-frequency `bfindm` then emits `PAUSE MAXITS exceeded in broydn`.  One
bounded gas-plus-oscillator numerical stress control also reaches Gamma and gas
fractions before the same untouched solver failure.  Its exponential component
has an origin cusp and is not a physically admissible finite-moment 2PT-MF gas
reference, so it does not establish a general fluid-core failure.  The runner
rejects both return-code-zero failures.  The upstream `--solid` branch completes the controlled Gaussian
full tail with 256 complete finite VDOS rows, a finite entropy row, and no
PAUSE or floating-point exception after the diagnostic variance correction.
The reviewer measured exact zero differences in VDOS and all 10 final entropy
terms before versus after that diagnostic-only correction; only the directional
diffusion uncertainty changed from NaN to finite values.  This is a solid-core
smoke only, not a fluid result or absolute molecular entropy validation.  No
formula-level repair is authorized from these receipts.

Therefore a complete fluid entropy result and numerical original-versus-handoff
VDOS, diffusion, moments, and entropy parity are still open gates.  A controlled
original-XDATCAR reconstructed-velocity reference with matched compiler/P1
settings is required before certifying fluid entropy.  This adapter does not
decide trajectory collection: equilibrium, GPU, and I/O acceptance gates remain
separate from the validated atomic-VACF analysis path.

The core reads trajectories, physical masses, temperature, volume, and analysis
settings.  `dftint.f` is discrete Fourier-transform integration; it does not
read DFT wavefunctions, OUTCAR, INCAR, occupations, or electronic entropy.

## Minimal package commands

Use `ALCHEMY_env` with Python 3.10 or newer, NumPy, and GNU Fortran:

```bash
conda activate ALCHEMY_env
cd /projects/BURROWS/akashgpt/run_scripts/VACFRepository/lammps_adapter
python -B test_lammps_vacf.py
python -B test_run_fortran_handoff.py
```

For a new velocity cache from four sequential LAMMPS dump blocks:

```bash
python -B lammps_vacf.py \
	--dump run.0001.dump.gz run.0002.dump.gz run.0003.dump.gz run.0004.dump.gz \
	--data conf.lmp --type-elements 1=H,2=N --units metal --timestep-fs 0.1 \
	--max-lag-fs 500 --start-frame 0 --block-frames 50000 --output vacf_cache
```

`vacf_cache` must not already exist.  The command refuses an unvalidated seam
instead of choosing a later frame.  Do not use position export as a substitute
for the direct-velocity cache.

For a fresh isolated build from that cache:

```bash
python -B build_fortran_handoff.py \
	--upstream .. \
	--handoff vacf_cache/core_handoff.txt --build-dir vacf_core_build \
	--damping-fs 500 --compiler gfortran
python -B run_fortran_handoff.py --build-dir vacf_core_build
```

Both `vacf_core_build` and its upstream source tree are treated as immutable
after a run.  A failed artifact is evidence, not an entropy value.  The
`--solid` build option exists only for an upstream solid-branch smoke test and
must never be used for NH3, H2, or NH3-H2 fluid analysis.

## VACF cutoff and damping: fixed (default) or plateau

Conceptually: the cutoff is the longest VACF lag kept before the cosine transform, and the damping is a Gaussian taper
that brings the VACF to 0.1 at the damping time, so that the transform does not ring.  The self-diffusion coefficient is
D = (1/3) int C dt and fixes the zero-frequency VDOS, hence the normalized diffusivity Delta, the gas fraction and the
entropy.  A cutoff shorter than the time the running integral of C needs to settle truncates the diffusive tail (D low,
gas fraction low); a longer one costs statistics (the VACF at lag t averages over fewer independent stretches) and
changes the spectral resolution (df = 1/cutoff).  Heavy species in a He melt need ps-long cutoffs, He does not.

- `--cutoff-mode fixed` (default; unchanged behaviour): every species is cut at `--max-lag-fs` (default 500 fs; it was a
  required option before, so existing commands are unaffected).  The builder takes the damping separately:
  `build_fortran_handoff.py --damping-fs` (default 500 fs).  `--damping-fs cutoff` sets it to the handoff's own longest
  lag, which is the convention "damping = cutoff" of the cutoff scan.  Handoff, VACF and VDOS files are byte-identical to
  those of the earlier version; `analysis.json` only gains `cutoff_mode`, `cutoff_fs` (per species) and
  `handoff_max_lag_frames`.
- `--cutoff-mode plateau`: each species is cut at the first lag after which the running integral of its VACF stays within
  `--plateau-tolerance` (default 0.01) of its value for `--plateau-hold-fs` (default 500 fs); `--max-lag-fs` is only the cap
  (default 1/6 of the selected window), and a species that never settles gets the cap.  The handoff then holds the VACF
  up to the longest cutoff, with the raw VACF unchanged, and ends with a line `# CUTOFF_FS He=485.5 Mg=902 ...` that the
  core never reads.  The builder detects it, runs the core at the longest cutoff and pre-multiplies each species' VACF by
  exp(-ln10 t^2 (1/c_s^2 - 1/D^2)) in the build copy, so that the core's own Gaussian damping acts as 0.1 at each
  species' own cutoff c_s.  Do not pass `--damping-fs` with such a handoff (the builder refuses a second damping).
- Provenance of the cutoff actually used: `analysis.json` (`cutoff_mode`, `cutoff_fs`, `plateau`), the handoff trailer
  (plateau mode only; the fixed-mode handoff stays byte-identical), `dependency_report.json` of the build
  (`damping_fs`, `cutoff_fs_per_species`) and the core's own log `vacfout` (the existing line "volume, spacing, maxlag,
  damping"; plus one line `VACF cutoff=damping (fs) <species> <value>` per species in plateau mode).

```bash
# fixed, damping = cutoff (1.5 ps), e.g. for a cutoff scan
python -B lammps_vacf.py --dump ... --max-lag-fs 1500 --block-frames 12000 --output cache_1500
python -B build_fortran_handoff.py --upstream <tree> --handoff cache_1500/core_handoff.txt --build-dir build_1500 --damping-fs cutoff
# per-species cutoffs from the plateau of the running integral (cap 3 ps)
python -B lammps_vacf.py --dump ... --cutoff-mode plateau --max-lag-fs 3000 --block-frames 12000 --output cache_plateau
python -B build_fortran_handoff.py --upstream <tree> --handoff cache_plateau/core_handoff.txt --build-dir build_plateau
```

Measured on the He-MgSiO3 C8 8000 K / 10 GPa melt (18 ps window, 6 ps blocks; 2026-10-25, report
`reviews/entropy_NH3_H2_20260915/vacf_2pt_fixes_cage_cutoff_nan__20261025.md`): the core's D relative to the independent
plateau D is 0.88/0.85/0.78 (Mg/O/Si) at the 0.5 ps default, 0.99/0.98/0.98 at 3 ps and within 2 % for every species
from 4 ps (O: the plateau D is a lower bound); He is within 2 % at any cutoff.  The plateau rule above, which uses the
settling time of the undamped integral as the damping time, stays 6-7 % low for Mg/O/Si because the Gaussian already
weights lag c/2 by 0.56; the cutoff that reproduces D is a few times the settling time.  The system entropy (tail
match) moves by only 0.01 Nk/atom between 0.5 and 3 ps.

Test status 2026-11-06: `test_cosine_transform_gaussian` now uses a version-safe trapezoid (`np.trapezoid`, falling
back to `np.trapz` on NumPy 1.x; NumPy 2.4 removed `np.trapz`). All 20 tests (`test_lammps_vacf.py` 12,
`test_build_fortran_handoff.py` 4, `test_run_fortran_handoff.py` 4) pass under NumPy 1.26.4 and 2.4.2.

## Scientific limits

This is elemental atomic 2PT-MF input, not a molecular translation, rotation,
and vibration decomposition.  Absolute molecular NH3 or H2 entropy at 500 or
1000 K is not validated by a VACF pipeline.  Molecular symmetry, ammonia
inversion bookkeeping, rotational weighting, and electronic entropy need
separate validation.  The present temperature formula assumes flexible atoms
with 3N-3 degrees of freedom; rigid or SHAKE trajectories are unsupported.

Primary references:

- [Wilson and Stixrude 2021](https://doi.org/10.1016/j.gca.2021.03.015)
- [Original author code](https://github.com/stixrude/VACFRepository)
- [Desjarlais 2013](https://arxiv.org/html/1311.1840v2)
- [Molecular 2PT, Lin, Maiti, and Goddard 2010](https://doi.org/10.1021/jp103120q)
- [Molecular symmetry bookkeeping, Gilson and Irikura 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC3079527/)

## Known bias: 2PT absolute entropy of hot helium is too high (measured 2026-11-08, written 2026-11-10)

Conceptually: 2PT treats a fraction f of the atoms as a gas that roams the whole box and the rest as harmonic
oscillators. For hot, dilute, softly repulsive helium the real fluid is almost an ideal gas, with an entropy just
*below* the ideal-gas (Sackur-Tetrode, ST) value. 2PT lands *above* it, because (i) giving the gas fraction the whole
volume adds an entropy ("dilution") that the remainder never pays back, and (ii) the leftover low-frequency motion is
weighted as harmonic oscillators, which for modes far below kT/h carry more entropy than a free gas degree of freedom.
Result: S is 0.23-0.51 k_B/atom too high at the four pure-He states tested, and at 8000 K / 1 and 10 GPa it is
above the ST value, which no classical fluid can exceed. Treat 2PT absolute entropies of gas-like fluids (measured for pure He only) as upper estimates, and use thermodynamic integration (TI) along an isotherm when the absolute value matters.

### What was measured
Pure He, atomic 2PT-MF from this adapter (core b4a994a, memory-function "tail" route), k_B/atom.
Full record, scripts and logs: `/scratch/gpfs/BURROWS/akashgpt/qmd_data/tests/He_pure_endmembers_2pt_20261107/he_bias_20261108/`
(`README.md`, `results/*.tsv`, `tools/`; Stellar scratch, not mirrored to other clusters).

| state | S_ST | reference (source) | 2PT-MF tail | 2PT - ref | four-moment | Lin 2003 |
|---|---|---|---|---|---|---|
| 8000 K, 1 GPa | 14.2634 | 14.216-14.220 (ST + virial B, C: Aziz-Janzen-Moldover potential, or MLP-anchored B) | 14.451 (10 ps) | +0.23 | no root (NaN) | 14.56-14.59 (4 ps slice) |
| 8000 K, 10 GPa | 12.3568 | 12.04 (MLP isotherm); 12.145 (Militzer EOS) | 12.547 | +0.51 / +0.40 | 12.558 | 12.801 |
| 10000 K, 40 GPa | 11.9086 | 11.461 (Militzer EOS) | 11.812 | +0.35 | 11.830 | 12.170 |
| 10000 K, 60 GPa | 11.6768 | 11.119 (Militzer EOS) | 11.418 | +0.30 | 11.438 | 11.808 |

(2PT columns at the 4 ps cutoff = damping unless stated; the full 40 ps run at 1 GPa gives the 10 ps value.)
Cutoff scan, 8000 K / 1 GPa, full 40 ps run (cutoff = damping 2 / 3 / 4 / 6 / 8 / 10 ps): S = 14.454 / 14.488 /
14.479 / 14.460 / 14.453 / 14.451; gas fraction f = 0.954 -> 0.966; ST = 14.2634. The cutoff moves S by 0.04, the bias is 0.19-0.22 above ST at every cutoff.

**The bound it violates.** For a classical fluid at fixed T, V, N the canonical configurational distribution p(q)
and the uniform one u(q) give S = S_ST - k D_KL(p || u) <= S_ST (Gibbs inequality; S_ex <= 0 at fixed T and
density). Exceeding S_ST therefore cannot be a property of the fluid. (Derivation done here; the same statement is
standard for the classical excess entropy.)

### Why it happens (bookkeeping, 8000 K / 1 GPa, 10 ps cutoff)
S_2PT - S_ST = 14.451 - 14.263 = +0.188, split as:
- **Dilution, +0.033.** The gas part is evaluated at density f N/V, which adds -f ln f = 0.966 x 0.0342 = +0.033
  (measured: gas part 13.817 minus its ideal-gas share f x S_ST = 0.9664 x 14.2634 = 13.784 gives +0.033).
- **Solid remainder, +0.155.** The remaining 3.36 % of the degrees of freedom carry 0.634 k_B/atom against an
  ideal-gas share of 0.479: they sit at frequencies far below kT/h (5560 cm-1 at 8000 K), where each oscillator mode
  weighs 1 + ln(kT/h nu), about 4-6 k_B, as much as or more than a gas degree of freedom.
- **Gas excess, about 0.** The gas part's hard-sphere term is ~ -0.0003 per atom here (packing 0.0095), so nothing
  is removed. The real fluid has S_ex = -0.043 at this state (virial), about -0.05 to -0.6 across the four states.
At the denser states the same dilution term grows (-f ln f up to ~0.25 at 10000 K / 60 GPa, README of the test).

### What was ruled out (all measured, details in the test README)
Units, mass (4.002602 u = LAMMPS `Masses`), constants (CODATA 2004 vs 2018 change S_ST by 2e-6), the ideal-gas term
(recomputed ST equals the core's to 1e-6), sum-rule normalisation (renormalising to exactly 1 changes S by <= 1.2e-3
at the dense states; larger only on truncated 1 GPa rows at <= 2 ps), classical vs quantum oscillator weights (<= 6e-4),
the VACF cutoff (above), the diffusion input (VACF 594.2 vs mean-square displacement 593.9 A^2/ps at 8000 K / 1 GPa),
and the Militzer reference extrapolation (four bridges agree to 2e-4, 12.1451 +- 0.0002 at 8000 K / 10 GPa).

### Variants compared (ranking, least to most biased)
1. memory-function tail route (this adapter): least biased;
2. four-moment route: +0.01 to +0.02 above the tail route (no admissible root at 1 GPa);
3. Lin et al. 2003 Lorentzian gas, implemented independently from the same VDOS (`tools/he2pt_variants.py`; it
   reproduces the core's tail total to 1.4e-5): +0.08 (1 GPa) to +0.40 (10000 K / 60 GPa) above the tail route, above S_ST
   at all four states.
Renormalised and classical-oscillator versions of each change S by < 0.01 (cutoffs of 2 ps and longer) and do not alter the ranking.
No variant reaches the references.

### What the literature says, and what it does not
Checked against the papers on 2026-11-10 (see reference list for what was actually read):
- Desjarlais 2013 (abstract and p. 3 of the arXiv v2): the hard-sphere gas gives systematically high entropies for
  liquid metals as a result of its Lorentzian high-frequency tail, whose immediate exponential decay of the VACF
  exaggerates the short-time decay for softer potentials; the memory function was introduced to cure that. Our MF core is that cure and is still 0.23-0.5 high for He, so the high-frequency tail is not the
  whole story here (inference).
- Sun et al. 2017 changed three things (arXiv v1 pp. 2-6): (a) the hard-sphere gas weight. The original (Lin; Desjarlais Eq. 12)
  adds ln z to the Carnahan-Starling excess; "the Carnahan-Starling formula actually corresponds to S_ex under identical
  T and P ... The two formulas, S_ex(T, rho) and S_ex(T, P), differ by a term ln(z)" (p. 2; Eqs. 11-13, p. 3), so the
  ln z is spurious and is dropped; (b) the high-frequency excess of the gas spectrum over the total is kept as negative
  solid weight and the gas entropy is taken in closed form 3 N k f W_g (p. 5); (c) f is tuned by f^delta = D/D_0 with
  delta = 1.5 for Ar (pp. 5-6). They also find the original 2PT overestimates soft potentials, e.g. Al
  (Table II, p. 7: 9.46 vs TI 9.25 k_B/atom), and overestimates dilute Lennard-Jones gas (Table I, p. 5: rho* = 0.05,
  T* = 1.4 and 1.8: 13.79 vs 13.67 and 14.23 vs 14.07).
- **Does it bear on our dilution term? No.** Their Eq. (11) evaluates the ideal-gas weight at density f_g N/V, exactly
  the dilution above; they keep it. **It does bear on the bias through ln z**: our core still carries it
  (`main.f` lines 586-589, 598-601, 629-632, 657-660 at b4a994a, and the same lines in the generated `main_handoff.f`: `+ log((1+g+g^2-g^3)/(1-g)^3) + (3g^2-4g)/(1-g)^2`), and it
  nearly cancels the true Carnahan-Starling excess (sum -0.0003 at 1 GPa, -0.01 to -0.03 at the other states), which is why
  the gas excess was "about zero" above. **Arithmetic only, not a rerun of the code:** subtracting f ln z from the measured S gives
  14.41 (1 GPa; ref 14.22), 12.367 (8000 K / 10 GPa; ref 12.04-12.145; S_ST 12.357), 11.555 (40 GPa; ref 11.461) and 11.133
  (60 GPa; ref 11.119) (`$HELP_SCRIPTS/reviews/He_MgSiO3/tests/he_2pt_bias_docs_20261110/stage/arith_check.py`). So the dense states would nearly agree, and the 1 and 10 GPa
  points would remain 0.2-0.3 high. Sun et al. find that dropping ln z alone leaves Ar about 6 % low (rho* = 0.85, T* = 1.1; p. 3) and compensate with (b) and (c),
  so this is a candidate to test, not a correction to apply.

### What is solid and what is not
- Solid: the 8000 K / 1 GPa result (reference needs only ST + virial coefficients, and the MLP and the Aziz potential agree
  to 0.005); inputs and arithmetic; the dilution and solid-remainder numbers above.
- Less solid: the 10000 K / 40 and 60 GPa references are an external first-principles EOS (Militzer; PBE-based per the test README; the paper
  was not identified from the code header), whose absolute constant alone is uncertain by 0.11 k_B/atom (three historical
  values) and whose T-interpolation by ~0.05; our MLP is 1.5 % stiffer in Z than PBE at 8000 K / 0.39 g cm-3. The 8000 K /
  10 GPa reference is the MLP isotherm (12.04) or Militzer (12.145), which differ by 0.1.
- Not tested: mixtures (He + MgSiO3), other gases, other temperatures. Whether the bias partly cancels in a mixing entropy
  S(mix) - x S(He) - (1-x) S(MgSiO3) is unknown (the bias differs by state, 0.23-0.51, so do not assume it does).

### Practical guidance
- Do not report a 2PT absolute entropy of a gas-like fluid (f above ~0.7, the tested range being f = 0.70-0.97; pure He) without a TI or EOS cross-check, and always
  compare it with the ST value at the same T, V: S_2PT > S_ST is a failed check, not a result.
- For a pure fluid use TI along an isotherm. With Z = PV/NkT from NVT runs at densities down to the virial regime,
  and U_ex = mean potential energy per atom (the kinetic part is ideal) from the same runs:
  F_ex/NkT = integral_0^rho (Z - 1) d rho'/rho' ,  S_ex/Nk = U_ex/NkT - F_ex/NkT ,  S = S_ST(T, rho) + S_ex .
  Use B and C (virial) for the lowest densities. This is exact up to statistics and the integration; the MLP isotherm tool
  `tools/mlp_eos_sex_8000K.py` uses an approximate temperature derivative of Z, so for a new state prefer the form above.
- Mixtures have no equally simple route; keep any mixing-entropy result labelled as a 2PT upper-biased estimate.

### References (checked 2026-11-10)
- Lin, S.-T., Blanco, M., Goddard, W. A. III, J. Chem. Phys. 119, 11792-11805 (2003), doi:10.1063/1.1624057.
  Bibliographic record verified in Crossref. **Full text not read** (publisher PDF refused an automated download); statements
  about its formulas are taken from Sun et al. Eqs. 11-13 and Desjarlais Eq. 12, which quote it.
- Desjarlais, M. P., "First-principles calculation of entropy for liquid metals", Phys. Rev. E 88, 062145 (2013),
  doi:10.1103/PhysRevE.88.062145. Record verified in Crossref; full text read from arXiv:1311.1840v2 (page numbers above are arXiv's;
  the journal version was not compared).
- Sun, T., Xian, J., Zhang, H., Zhang, Z., Zhang, Y., "Two-phase thermodynamic model for computing entropies of liquids
  reanalyzed", J. Chem. Phys. 147, 194505 (2017), doi:10.1063/1.5001798, arXiv:1711.02041. Record verified in Crossref; full text
  read from arXiv:1711.02041v1 (page numbers above are arXiv v1's; the journal version was not compared).
- Aziz, R. A., Janzen, A. R., Moldover, M. R., Phys. Rev. Lett. 74, 1586-1589 (1995), doi:10.1103/PhysRevLett.74.1586
  (record verified in Crossref; Table I parameters read from the page images in the test folder `refs/`).
