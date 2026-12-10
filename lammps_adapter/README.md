# LAMMPS atomic VACF adapter

Conceptually, the Python frontend extracts an atomic, multiple-time-origin VACF
from LAMMPS direct velocities.  The Fortran driver then supplies that
VACF and its physical metadata to copied upstream cosine-transform and 2PT-MF
regions.  It is not a replacement entropy model.  Since 2026-10-25 the core in
this repository carries small documented fixes (`CHANGES_2026.md`),
and the adapter copies those sources.  The atomic VACF frontend is validated by
the controls below.  It is atomic: it does not separate molecular translation,
rotation and vibration (see "Scientific limits").  Records named below by folder
or file name only are kept by the authors outside this repository.

## Measured frontend status

Tests: run each `test_*.py` file in this folder with `python -B <file>` (see
"Minimal package commands").  What was tested for each change, with the counts,
is recorded in `CHANGES_2026.md`.

The packaged local LAMMPS capability fixture
`tests/fixtures/capability.dump.gz` is part of these tests.  It has five frames and tests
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
zero.  A run is accepted when all hard checks pass: return code zero, no
timeout, a complete finite VDOS table with the exact row count derived from the
handoff lag count, the analogous gas VDOS table for fluid mode, a finite final
entropy row, no `PAUSE`, and no hard floating-point flag.  Otherwise the exit
status is 2 and the stop line names the failed checks (receipt field
`failed_checks`).  At the end of a run the gfortran runtime prints a note that
names the floating-point flags it raised, and the receipt lists them in
`floating_point_flags` (`floating_point_exception_seen` is true for any note).
`IEEE_UNDERFLOW_FLAG` and `IEEE_DENORMAL` are soft flags: they do not block
acceptance, because they mark results below about 2.2e-308 (in the runs
examined, spectrum tails), too small to change a sum of normal-sized terms.
Every other flag is hard.
A soft flag is listed in `soft_notes` and printed as "Note (soft check, run
accepted)".  The soft list is the constant `SOFT_FLAGS` in
`run_fortran_handoff.py`.  This checks output completeness and arithmetic
markers only; it is not a physical-validity test.  The receipt also records,
per species, the status of the memory-function tail match (`tailmatch`:
`memory_function` or `lorentzian_limit_fallback`, with the residual at the
returned B) and lists `fallback_species`; see "The Lin limit of the memory
function" below.

The current small random fixture compiles but is rejected as an invalid core
estimate.  A reproducible positive Gaussian VACF control reaches finite VDOS,
moments, Gamma, hard-sphere gas fractions, and `bfind4`; the unchanged upstream
high-frequency `bfindm` then emits `PAUSE MAXITS exceeded in broydn`.  One
bounded gas-plus-oscillator numerical stress control also reaches Gamma and gas
fractions before the same solver failure.  Its exponential component
has an origin cusp and is not a physically admissible finite-moment 2PT-MF gas
reference, so it does not establish a general fluid-core failure.  The runner
rejects both return-code-zero failures.  The upstream `--solid` branch completes the controlled Gaussian
full tail with 256 complete finite VDOS rows, a finite entropy row, and no
PAUSE or floating-point exception after the diagnostic variance correction.
Exact zero differences were measured in VDOS and all 10 final entropy
terms before versus after that diagnostic-only correction; only the directional
diffusion uncertainty changed from NaN to finite values.  This is a solid-core
smoke only, not a fluid result or absolute molecular entropy validation.

The paragraphs above record the September 2026 state.  Status 2026-11-10: the
original-program-versus-adapter comparison was run on 2026-10-25
(`VACF_parity_lars_vs_lammps_20261025/stage12_run2/stage12.json`).
Given the same VACF, the original main program and the adapter driver wrote
bitwise-identical `vdos.txt`, `vgas.txt`, `fort.125` and `fort.127` (largest
difference 0), so the per-element entropies rebuilt from them are the same.  The
core prints the entropy of the whole system only, but the entropy per atom of
element j can be rebuilt as S_j = fg_j Wa_j + (1 - fg_j) sum_i zsol_j(f_i) Ws(f_i)
df, with the total equal to sum_j x_j S_j + s_mix (x_j is the atom fraction and
s_mix = -sum_j x_j ln x_j, zero in the solid branch).  Ws is column 3 and Wa_j is
column 3+j of `fort.125`, zsol_j is column 1+j of `fort.127`, df is the step of
their frequency column (cm^-1) converted to fs^-1, and fg_j is on the `gas
fractions` line of `vacfout` (five decimals, which rebuild the total to about
1e-5 k_B/atom).  From the same 4 ps LAMMPS run, the
original's position-derived VACF and the adapter's direct-velocity VACF differ by
at most 1.4e-3 (normalized).  Reference-fluid tests (Lennard-Jones against an exact
equation of state; MgSiO3 against Gilmore & Stixrude 2026) are in
`test_core_reference_fluids.py`.  These verify the code path, not the 2PT model:
fluid 2PT entropy remains an approximate model (sections below).  This adapter does not
decide trajectory collection: equilibrium, GPU, and I/O acceptance gates remain
separate from the validated atomic-VACF analysis path.

The core reads trajectories, physical masses, temperature, volume, and analysis
settings.  `dftint.f` is discrete Fourier-transform integration; it does not
read DFT wavefunctions, OUTCAR, INCAR, occupations, or electronic entropy.

## Minimal package commands

Requirements: Python 3.10 or newer with NumPy, and GNU Fortran (`gfortran`).
Run from `lammps_adapter/`:

```bash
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

### One command from a settings file (P1_MLMD)

`P1_MLMD` in this folder holds the settings of one run as `name = value`
lines.  Its comments explain each setting and give its default.  Copy it into
the run folder, fill in the required settings, and run:

```bash
python -B <repository>/lammps_adapter/run_lammps_2pt.py P1_MLMD
```

`run_lammps_2pt.py` runs the three commands above in order, with the options
the settings name.  An omitted setting is not passed, so each script keeps its
default.  The script stops at the first failure and exits with the status of
that step, or with the verdict of `run_fortran_handoff.py`.  Once the first
step has succeeded, it writes a copy of `P1_MLMD` into the cache folder, and
`run_lammps_2pt_commands.txt` there with the command line of each step it
starts.  `test_run_lammps_2pt.py` checks that its outputs are
byte-identical to the three commands run by hand.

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
`vacf_2pt_fixes_cage_cutoff_nan__20261025.md`): the core's D relative to the independent
plateau D is 0.88/0.85/0.78 (Mg/O/Si) at the 0.5 ps default, 0.99/0.98/0.98 at 3 ps and within 2 % for every species
from 4 ps (O: the plateau D is a lower bound); He is within 2 % at any cutoff.  The plateau rule above, which uses the
settling time of the undamped integral as the damping time, stays 6-7 % low for Mg/O/Si because the Gaussian already
weights lag c/2 by 0.56; the cutoff that reproduces D is a few times the settling time.  The system entropy (tail
match) moves by only 0.01 Nk/atom between 0.5 and 3 ps.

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

## Known bias: 2PT absolute entropy of hot helium is too high (measured 2026-11-08; revised 2026-11-10)

**In plain words.** 2PT splits the atomic motion into a "gas" fraction fg, scored as a hard-sphere gas, and a remainder,
scored as harmonic oscillators. For hot, softly repulsive helium the real fluid is close to an ideal gas, and its entropy
lies just *below* the ideal-gas (Sackur-Tetrode, ST) value. 2PT lands *above* it, for two reasons:
1. The hard-sphere entropy formula used by Lin et al. (2003), and copied by Desjarlais (2013) and by this code, contains
   an extra ln z term. It cancels the hard-sphere excess entropy to first order in the packing fraction. So the gas part
   never receives the negative excess entropy that a real dense fluid has.
2. At 8000 K the small low-frequency remainder is scored as oscillators far below kT/h. Each such mode carries more
   entropy than a free gas degree of freedom.

The memory-function ("MF") version that this code uses changes only the shape of the gas spectrum. It touches neither
cause. Result: S is 0.23-0.55 k_B/atom above the references at the four pure-He states tested, and above ST at 8000 K /
1 and 10 GPa. No classical fluid can exceed ST. A published fix (dropping ln z) cures the dense hot points, but it lowers
every MgSiO3 value by 0.36-0.45 and has no calibration for silicates. Do not change the formula without a
thermodynamic-integration (TI) anchor. Use He entropies only inside differences whose cancellation has been checked (see
"Mixtures" below).

### What the code computes (b4a994a `main.f`; same lines in the generated `main_handoff.f`)
- Fluidicity: `gamfind`/`gameq` solve 2(1-g)^3/(2-g) = g^(2/5) Delta^(3/5) for the gas packing fraction g (Desjarlais
  Eq. 6 = Lin Eq. 34 rewritten). fg_HS = g^(2/5) Delta^(3/5). Delta is computed from z(0) and the density N_j/V_j.
- Species volume: `vatyp(j) = V N_j / N` (`main.f` line 67-68 with `scale.txt` absent; `main_handoff.f` line 49, which
  never reads `scale.txt`). So every species of a mixture is given the total atom density N/V of the box (the one-fluid
  rule of Lai et al. 2012). The ideal mixing entropy -sum_j x_j ln x_j (`smix`) is then added in full to the total. This
  means the ideal mixing is credited to all degrees of freedom, gas and remainder alike.
  - This is Wilson & Stixrude 2021: the mixing term is in Eq. 24 (p. 6), and the one-fluid volume V_a = V/N is Eq. 40
    (p. 8). For CaSiO3 at 6000 K they found it within 0.03 k/atom of the result with computed partial molar volumes
    (Eq. 38, Table 1, p. 8).
  - The `main.f` comment that said `smix` "is no longer calculated" was corrected on 2026-11-10 (comment only).
- Tail route (default, `go to 72`): memory-function gas (`zgasfunc`; Desjarlais Eqs. 16-18, in the form of French et al.
  2016 Eq. 12). `bcalc` (ibtyp 0) gives A(B) from Eq. 20 and fg from Eq. 19. B is found by Broyden so that fg z_g = z at
  the frequency where z = z(0)/1000 (Desjarlais p. 5). Four-moment route: `bfind4` (Eqs. 19, 20, 30).
- Gas weight, every route: Wa = 5/2 - ln(Lambda^3 N_j fg / V_j) + **ln z_CS(g)** + g(3g-4)/(1-g)^2, and gas entropy =
  fg Wa (closed form via the sum rule) (`main.f` lines 586-589, 598-601, 629-632, 657-660). This is Lin Eq. 36 with the
  ideal gas at the diluted density fg N/V.
- Remainder: z - fg z_g, weighted by the quantum oscillator entropy; negative bins are kept (not clipped).
- The printed diagnostic columns `solid/(1-fgas)` and `fgas_unwtd_mean` (called `fgasmean` before 2026-11-10) use the
  UNWEIGHTED mean of the species gas fractions, sum_j fg_j / ntyp, not the atom-weighted one (C3 8000 K / 1 GPa,
  0.5 ps: 0.779 vs 0.811). Neither enters the total entropy.

**Conventions side by side (settled 2026-11-10).** In Lin's notation y = (pi/6) rho sigma^3 is the packing at the
*system* density rho (Eq. 32: f = Delta y^(2/3)), and the gas component has density f rho and packing f y (Eq. 29).
Desjarlais writes gamma = f y (p. 2), and that gamma is what `gamfind` returns.

| implementation | ideal-gas term at | ln z and CS at | gas spectrum bookkeeping |
|---|---|---|---|
| Lin 2003 as published (Eqs. 20, 24, 29, 32, 36; pp. 11796-7) | "same temperature and density" as the hard-sphere gas, i.e. f rho (not written as a formula) | f y | numerical integral of S_g W_g; the part Fa where the Lorentzian exceeds the total is effectively not counted (Sun et al. p. 4) |
| Desjarlais 2013 Eqs. 12-14 (p. 2), MF pp. 5-6 | Omega / (f N), explicit (Eq. 13); MF: the MF fg | gamma = f y | closed form 3 N k f W (Eq. 14), i.e. Fa counted |
| this code (`main.f` 586-589, 598-601, 629-632, 657-660) | V_j / (N_j fg) = f rho (one-fluid) | gamma | closed form fg Wa; negative remainder kept |

- The code's weight therefore *is* Lin's Eq. 36 as Desjarlais transcribes it.
- What separates "Lin as published" from the code's Lorentzian (Lin) limit is only the Fa bookkeeping, not the weight.
- The statement "ln z cancels the Carnahan-Starling excess to first order" holds in every reading, because both terms
  are always evaluated at the same packing.

**The Lin limit of the memory function.** As B -> infinity the Gaussian kernel becomes a delta function. Eq. 20 then
gives A -> 2 alpha sqrt(B/pi), fg -> fg_HS, and the spectrum becomes Lin's Lorentzian (Desjarlais p. 4: "the hard sphere
result is recovered"). With the code's closed-form bookkeeping this limit is the column "Lin weight, whole Lorentzian"
below, not Lin as published. When the tail match has no solution, Broyden drifts toward that limit.
- Measured case, MgSiO3 at 8000 K / 1 GPa: for Si no B satisfies the match at any cutoff >= 1 ps (scanned
  1e-8 to 1e9 fs^-2). Broyden stops at MAXITS with B = 5e4 fs^-2 and fg = 0.74046, against fg_HS = 0.74048.
- So Si is scored in the Lin limit while Mg and O use the memory function.
- The same happens in the He-MgSiO3 mixtures at 8000 K / 1 GPa, and in the Lennard-Jones gas-like state at every
  cutoff >= 15 ps (below). C4: Si at every cutoff, O at >= 6 ps and in one of the five 8 ps blocks at 4 ps (at 4 ps in
  the full window O has a root, but at B = 4.1 fs^-2, close to the limit). C3: O and Si at every cutoff, Mg at >= 1 ps.
  (Audit review 2026-11-10, `vacf_audit_review_20261110/`.)
- **Warning line (added 2026-11-10).** When the tail match ends at Broyden's MAXITS, the core prints one line per
  affected species on standard output and changes no number:
  `WARNING_TAILMATCH_NO_ROOT species  3 Si cutoff_fs      4000.000 Bg_fs-2   4.95...E+04 : no tail-match root (broydn MAXITS); scored in the Lorentzian (Lin) limit`.
  - The fixed leading token is the machine-readable flag. A front end can count these lines (`run.stdout`) without
    parsing prose; the fields are species index, name, VACF integration length nintegrate x potim in fs, and the B at
    which Broyden stopped.
  - In the plain core the legacy `pause` that follows still ends the run (stdin closed). Instrumented flows that turn
    pauses into prints go on and now say so.
  - Only the MAXITS exit means "no root". Measured over every stored tail match of the He-MgSiO3 leaves and the 4 sigma
    Lennard-Jones runs (5512 solves): every MAXITS exit has no root (no sign change of the residual for B = 1e-10 to 1e9 fs^-2), and
    every other exit returns a B within 1.5e-7 fs^-2 of a root.
  - Broyden's own convergence label is not reliable: `lnsrch` discards any final step below TOLX x max(B, 1) = 1e-7
    fs^-2 and returns the previous iterate while keeping the residual of the discarded trial point, so `broydn` reports
    TOLF for a point whose residual is above TOLF (3903 of 3933 TOLF exits in the He-MgSiO3 leaves). Moving B to the
    exact root changes the total entropy by <= 4e-6 k_B/atom in every case quoted in our records; for argon, whose B is
    small, the returned B lies up to 2 % from the root at the gas state's 1-8 ps cutoffs (entropy change up to 0.013).
- **Status line (added 2026-11-10).** After every tail match the core prints
  `TAILMATCH species  1 Mg Bg_fs-2   2.97...E-02 residual_rel  8.9E-07 maxits  0`: the residual |F|/z(f_match)
  recomputed at the B actually returned (not Broyden's possibly stale one; an extra evaluation, no number changes) and
  the MAXITS flag. The `WARNING_TAILMATCH_NO_ROOT` line is also written to `vacfout`, next to the entropy table.
  - `run_fortran_handoff.py` turns these into `tailmatch` (per species: `memory_function` or
    `lorentzian_limit_fallback`, residual, B) and `fallback_species` in `run_report.json`, and repeats a warning on
    the command line. The He-MgSiO3 gather tables carry the same status as columns (`tailmatch` per species;
    `tailmatch_fallback_species` and `n_blocks8_with_fallback` per leaf).
  - Treat a flagged total as a different method (Lin limit), and never mix it with memory-function totals unannounced.

### Why the (T, P) and (T, rho) hard-sphere excess entropies differ by ln z
A hard-sphere fluid has no potential energy, so S_ex = -A_ex / T. At fixed (T, rho),
S_ex(T, rho)/Nk = -integral_0^rho (z - 1) d rho'/rho', which for Carnahan-Starling is y(3y-4)/(1-y)^2 (Sun et al.
Eq. B4). An ideal gas at the same T and P as the hard-sphere fluid has density z rho, so
S_IG(T, P) = S_IG(T, rho) - k ln z, and S_ex(T, P) = S_ex(T, rho) + k ln z (Eq. B6). Lin Eq. 36 adds ln z to
S_IG(T, rho): it pairs the (T, rho) ideal gas with the (T, P) excess, which counts ln z twice. For small y,
ln z = 4y + ... while y(3y-4)/(1-y)^2 = -4y + ..., so the sum is only O(y^2). At y = 0.085 the (T, rho) excess is
-0.380 and Lin's weight gives -0.026 (numerical integral checked to 1e-6, `side_checks.py` in the stage below).

### What was measured
Pure He and pure MgSiO3, atomic 2PT from this adapter, k_B/atom, VACF cutoff = damping = 4 ps (He 1 GPa: also 10 ps).
The variants are re-evaluated on the core's own `vdos.txt` by `he2pt_variants_sun.py`, which reproduces the core's tail
totals to <= 1.5e-5. The exception is He at 1 GPa, at <= 5e-4, because the core's Broyden stops within 0.3 % of the
exact B.
- Records:
  - `He_pure_endmembers_2pt_20261107/he_bias_20261108/` (diagnosis,
    references, ruled-out checks);
  - `he_2pt_method_papers_20261110/` (papers, variant script, tables, mixture
    test).
- Variant names:
  - MF: this code's tail route;
  - "no ln z": the same partition, with Sun et al.'s Eq. 12 weight;
  - Lin 2003 as published: Lorentzian gas with fg = fg_HS, Lin's weight, and the gas spectrum cut to min(fg z_g, z),
    so Fa carries no entropy (Sun et al. p. 4). On the Lennard-Jones spectra it reproduces Lin's own Tables III and IV
    to 0.04 (below).
  - Lin weight, whole Lorentzian: the same, but with the whole Lorentzian in closed form. This is the code's Lin limit
    and Sun's R2PT(1.0) plus ln z. It was labelled "Lin 2003" in the 2026-11-08 records and in the first version of this
    table; that label was wrong.
  - R2PT(1.0) and R2PT(1.5): Sun et al.'s revised model with fluidicity exponent delta.

| state | S_ST | reference | MF (ours) | MF four-moment | MF no ln z | Lin 2003 as published | Lin weight, whole Lorentzian | Sun R2PT(1.0) | Sun R2PT(1.5) |
|---|---|---|---|---|---|---|---|---|---|
| He 8000 K, 1 GPa | 14.263 | 14.218 | 14.479 (10 ps: 14.451) | no root | 14.441 (14.414) | 14.469 (14.439) | 14.550 (14.516) | 14.511 (14.478) | 14.475 (14.443) |
| He 8000 K, 10 GPa | 12.357 | 12.04 (MLP); 12.145 (Militzer) | 12.547 | 12.558 | 12.367 | 12.544 | 12.801 | 12.610 | 12.566 |
| He 10000 K, 40 GPa | 11.909 | 11.461 | 11.812 | 11.830 | 11.555 | 11.854 | 12.170 | 11.889 | 11.873 |
| He 10000 K, 60 GPa | 11.677 | 11.119 | 11.418 | 11.438 | 11.133 | 11.483 | 11.808 | 11.495 | 11.494 |
| MgSiO3 4000 K, 5 GPa | 14.301 | 11.03 +- 0.24 (GS26, itself 2PT-MF) | 11.119 | 11.136 | 10.677 | 11.223 | 11.526 | 10.996 | 11.185 |
| MgSiO3 8000 K, 1 GPa | 16.215 | none | 15.001 (Si: Lin limit) | no root | 14.643 | 15.124 | 15.168 | 14.801 | 14.832 |
| MgSiO3 8000 K, 10 GPa | 15.471 | none | 14.227 | 14.254 | 13.793 | 14.324 | 14.587 | 14.118 | 14.223 |
| MgSiO3 10000 K, 40 GPa | 15.506 | none | 14.299 | no root | 13.868 | 14.411 | 14.713 | 14.238 | 14.348 |
| MgSiO3 10000 K, 60 GPa | 15.384 | none | 13.966 | 14.003 | 13.518 | 14.080 | 14.411 | 13.911 | 14.044 |

- Cutoff dependence: across 1-4 ps (He 1 GPa: 2-10 ps) every He entry moves by <= 0.04.
- No variant stays at or below S_ST at 1 GPa. None reaches all four He references.
- Dropping ln z brings the 10000 K points to +0.09 / +0.01 at 4 ps (+0.11 / +0.03 at the 1 ps record cutoff).
- At 8000 K, "no ln z" leaves He at +0.22 (1 GPa) and +0.33 / +0.22 (10 GPa, against the MLP / Militzer references),
  still above S_ST.
- Sun's recommended R2PT(1.5) does not help He (+0.26 to +0.53).
- Every MgSiO3 value drops by 0.36-0.45 without ln z.
- Lin as published is within -0.01 to +0.07 of MF for He, and 0.10-0.12 above MF for MgSiO3. Keeping the whole
  Lorentzian adds a further +0.08 (1 GPa) to +0.33 (He, 10000 K) and +0.04 to +0.33 (MgSiO3). Ranking for He:
  MF ~ Lin as published ~ four-moment (+0.01 to +0.02) < R2PT(1.5), R2PT(1.0) < Lin weight with whole Lorentzian.
  The earlier sentence "Lin 2003 is +0.08 to +0.40 above MF" described the whole-Lorentzian column, not Lin 2003.

**Gilmore & Stixrude 2026 (Nature 650, 60), Extended Data Table 2**, MgSiO3 4000 K, V = 12.63 A^3/atom, PBEsol,
135 atoms: S = 11.03 +- 0.24 from 2PT-MF with ln z.
- Ours, same (T, V), i21 MLP, 6860 atoms: 11.145 (0.5 ps) to 11.119 (4 ps), i.e. +0.09 to +0.12 (0.37-0.48 of their
  error); with S_e, 11.183 at 4 ps.
- Pressure: P = 4.92 vs 5.00 GPa (`mixing_energetics_fig_20261110/gs26_mgsio3_comparison.tsv`).
- This agreement tests our potential and pipeline against theirs within the same method. It says nothing about the
  absolute accuracy of 2PT for silicates. Without ln z we would sit at -0.35, outside their error. Lin as published
  gives 11.223 (+0.19, inside their error); the whole-Lorentzian form gives 11.526 (+0.50).

### Why it happens: the identified terms (2PT-MF, per atom)
| state (cutoff) | fg | -fg ln fg | fg x CS excess | fg ln z | gas - fg S_ST | remainder - (1-fg) S_ST | S_2PT - S_ST | true S_ex |
|---|---|---|---|---|---|---|---|---|
| 8000 K, 1 GPa (10 ps) | 0.966 | +0.033 | -0.037 | +0.037 | +0.033 | +0.155 | +0.188 | -0.045 |
| 8000 K, 10 GPa (1 ps) | 0.822 | +0.161 | -0.191 | +0.183 | +0.153 | +0.055 | +0.207 | -0.32 / -0.21 |
| 10000 K, 40 GPa (1 ps) | 0.736 | +0.226 | -0.279 | +0.260 | +0.207 | -0.283 | -0.076 | -0.45 |
| 10000 K, 60 GPa (1 ps) | 0.702 | +0.248 | -0.311 | +0.287 | +0.224 | -0.465 | -0.242 | -0.56 |

- Without ln z, the gas part sits slightly *below* its ideal-gas share at every state (-0.004 to -0.063). So the "dilution"
  term -fg ln fg, named as the cause in the first version of this section, is cancelled by the true excess.
- The over-count is fg ln z at every state, plus the 8000 K remainder.
- At 1 GPa the remainder is 3.36 % of the degrees of freedom but carries 0.633 k_B/atom. That is 6.3 k_B per remainder
  degree of freedom, against 4.75 for a free one; with the whole-Lorentzian Lin weight it is 8.0.
- The Lorentzian gas has a larger fg, and its tail exceeds the total spectrum (0.009-0.05 per DOF).
  - Kept in closed form, that tail puts more entropy in the remainder (+0.07 to +0.45 more than MF).
  - Cutting it, as Lin did, removes most of that excess.
- **Analogy, He2.** A He2 "molecule" at 8000 K / 1 GPa has 12.49 k_B/atom from translation and rotation (sigma = 2,
  r = 2.97 A). Adding one classical vibration gives 15.0, 14.2 or 13.6 k_B/atom at 100, 500 or 1500 cm^-1, against 14.26
  for free atoms. Oscillator entropy 1 + ln(kT/h nu) grows without bound as nu -> 0, while a free degree of freedom is
  capped by the density. So soft motions of unbound pairs, scored as oscillators, exceed the free-gas entropy.

### The bound it violates
For a classical fluid at fixed T, V, N, the canonical configurational distribution p(q) and the uniform one u(q) give
S = S_ST - k D_KL(p || u) <= S_ST (Gibbs inequality; S_ex <= 0 at fixed T and density). So exceeding S_ST cannot be a
property of the fluid.

### What was ruled out (all measured, details in the 2026-11-08 test README)
- Units; mass (4.002602 u = LAMMPS `Masses`).
- Constants: CODATA 2004 vs 2018 changes S_ST by 2e-6.
- The ideal-gas term: recomputed ST equals the core's to 1e-6.
- Sum-rule normalisation: renormalising to exactly 1 changes S by <= 1.2e-3 at the dense states; the change is larger
  only on truncated 1 GPa rows at <= 2 ps.
- Classical vs quantum oscillator weights: <= 6e-4.
- The VACF cutoff (above).
- The diffusion input: VACF 594.2 vs mean-square displacement 593.9 A^2/ps at 8000 K / 1 GPa.
- The Militzer reference extrapolation: four bridges agree to 2e-4 (12.1451 +- 0.0002 at 8000 K / 10 GPa).

### The papers (read in full; page numbers of the PDFs used)
- **Wilson & Stixrude 2021** (GCA 302, 1-17; White Rose eprint 185989, the publisher's open-access PDF). This is the
  paper the code's README asks to be cited.
  - Gas model: Desjarlais's Gaussian memory function (Eqs. 29-33, p. 6).
  - Gas weight: the Carnahan-Starling entropy *with* ln z (Eq. 26), with the ideal gas at V_a / (Lambda^3 f_a) (Eq. 27).
  - Fluidicity: Eq. 28; species mixing: Eq. 24; one-fluid volume: Eq. 40.
  - B by moments (Eq. 34, second and fourth moments only, from time derivatives of the trajectory, Eq. 16) or by
    matching the tail ("matching method", p. 6). The difference between the two is used as the uncertainty. The paper
    does not say which of the two its plotted values use; the code's default is the matching method.
  - Damping 0.1 at 500 fs (p. 7, the builder's default). 135 atoms, 4-5 ps, PBEsol.
  - Validated through entropy *differences* and consistency, not an absolute reference:
    - heat capacity from S(T) against experiment at low pressure (Eq. 41, Fig. 5, pp. 8-9);
    - C_V from S against C_V from E (Eq. 42), and dS/dV against alpha K_T (Eq. 43);
    - the perovskite melting curve against experiment and against Clausius-Clapeyron integration and the ZW method
      (Braithwaite & Stixrude 2019; Figs. 9-11, p. 11).
  - The only absolute comparison is the 1 bar experimental entropy at 2000 K (Richet et al. 1991), drawn in Fig. 4 and
    not discussed in the text. Read from the rendered figure, the 2PT total at the largest volume is about 0.6 k/atom
    above that point. This is a figure reading; the volumes may not match exactly.
  - Inference: the formulas, the sech VACF model of Eq. 15 (computed in `main.f`, unused for the entropy, as the paper
    says) and the moment route of Eq. 16 identify this code as the paper's code lineage. The z(0)/1000 tail match and
    ln z were already in upstream `ed201dd` (2020-03-17, one month before submission). The paper names no code version.
- **Lin, Blanco & Goddard 2003** (JCP 119, 11792; Caltech authors repository copy, journal pagination).
  - Lorentzian hard-sphere gas: Eqs. 21-24, p. 11796.
  - fg = D/D0 (Eq. 26) with Enskog diffusion (Eqs. 27-30), giving the universal fluidicity equation (Eq. 34, p. 11797).
  - Hard-sphere weight S_HS - S_IG = ln z(f y) + CS(f y) (Eq. 36, p. 11797), with S_IG "at the same temperature and
    density". The surrounding text puts the gas component at density f rho with packing f y (Eq. 29), and y is the
    system packing (Eq. 32, f = Delta y^(2/3)). So the ideal gas is taken at f rho, as Desjarlais Eq. 13 writes it.
    This reading is confirmed numerically on the Lennard-Jones spectra (below); the alternative (ideal gas at rho)
    misses Lin's liquid value.
  - The entropy is the frequency integral Eq. 20. Sun et al. (p. 4) reproduce Lin's numbers only when the Lorentzian's
    excess over the total (Fa) is left out. Our trimmed implementation of this reproduces Lin's Tables III and IV to
    0.04 on Lennard-Jones.
  - Validated on 20 Lennard-Jones states against the MBWR equation of state (Table III, p. 11799). Dense liquids
    (rho* = 0.70, 0.85) come out 1.2-2.3 % high; the dilute gas (rho* = 0.05) comes out within -0.17 to +0.10, e.g.
    14.167 vs 14.071 at T* = 1.8. The ST value there is 14.184.
- **Desjarlais 2013** (PRE 88, 062145; arXiv:1311.1840v2 pagination).
  - The problem: the Lorentzian tail of the hard-sphere gas exceeds the total spectrum at high frequency (Figs. 1, 3,
    pp. 3-4). There the gas weight is several times the oscillator weight, and liquid Na comes out about 0.4 k/atom
    high (Fig. 2, p. 3).
  - The fix: a Gaussian memory kernel (Eqs. 15-18, p. 4) that keeps F(0) and the hard-sphere low-frequency behaviour
    (Eqs. 19-20). It gives a coherent short-time VACF and a fast-falling tail; fg <= fg_HS.
  - Fitting B: from moments (Eqs. 29-30), or by matching the tail ("2PT-MF", p. 5).
  - The hard-sphere weight is used "without modification", ln z included; only the ideal-gas part takes the new fg
    (pp. 5-6).
  - His classic-2PT baseline uses the closed form Eq. 14, which counts Fa. Inference: part of the 0.4 k/atom he
    attributes to the Lorentzian tail (Fig. 2) is this bookkeeping. Sun et al. p. 6 make the same point: the actual
    difference between the two approaches is minor.
  - Validated on Na, Al, Sn, Ga and Fe near melting at ambient pressure, against Hultgren 1973 *total* entropies
    (ionic + electronic, + magnetic for Fe). Agreement is within about 1 % (Fig. 10, p. 7), with 0.4 % statistical
    error (p. 8). The Na bcc melt curve was checked against neural-network TI (Fig. 11).
  - No gas-like, hot or low-density state was tested.
- **Sun, Xian, Zhang, Zhang & Zhang 2017** (JCP 147, 194505; arXiv:1711.02041v1 pagination).
  - (i) The ln z term is the (T, P) excess and is dropped (Eq. 12 vs 13, p. 3; App. B, p. 9).
  - (ii) The gas spectrum is kept whole: closed-form 3 fg W, with negative remainder treated as auxiliary oscillators
    (pp. 4-5).
  - (iii) fg^delta = D/D0 with delta = 1.5, calibrated on Lennard-Jones Ar (pp. 5-6; App. A, Eqs. A1-A8).
  - Tested on Lennard-Jones Ar against MBWR (Table I, p. 5), and on seven Sutton-Chen metals at melting density, Tm to
    Tm + 1000 K, against their own TI (Table II, p. 7; App. C). Against TI:
    - original 2PT: +0.03 to +0.21;
    - without ln z only: -0.31 to -0.45;
    - R2PT(1.0): -0.05 to -0.26;
    - R2PT(1.5): -0.06 to +0.15 (worst for the softest potential, Al).
  - Dilute Lennard-Jones gas (rho* = 0.05, T* = 1.8): every flavour is 0.04-0.16 high, and the original 2PT (14.23)
    exceeds ST (14.18). This is the same pattern as our He at 1 GPa.
  - They state that both Lin's and Desjarlais's results "rely on the ln(z) term" (p. 6), and that delta needs a TI
    anchor per system (p. 7).

### Standing of the ln z term in the literature (checked 2026-11-10)
- Sun et al. 2017 (ln z belongs to the fixed-pressure excess) has about 20 citations and no comment or erratum. Malviya et
  al. 2022 and Jung et al. 2021 restate it as correct, Yoon et al. 2020 adopt it, and FixXPT (Ramji et al. 2026) makes the
  ln z-free weight its default (Lin and Desjarlais kept as options). None of them benchmarks entropy against TI or experiment (text searched).
- The only independent quantitative test (Buarque, Gascon & Pascal 2026, same trajectories) finds the ln z-free form too low
  (RMS 0.33 k_B/atom for Lennard-Jones liquids and Sutton-Chen metals) and Lin / Desjarlais with ln z at 0.14-0.16. For water
  ln z also moves 2PT toward the free-energy value. Sun's own Table I has the ln z-free form 0.4 low for liquid argon.
- Our Lennard-Jones check agrees (below). The planetary memory-function papers do not cite Sun; that they keep ln z is
  inferred from their use of Desjarlais's method. Sources and caveats: `sun2017_standing_20261110/NOTES.md`.

### How we know which variant is "right" at each state
- **He 8000 K / 1 GPa: solid.** The reference is ST plus the second and third virial terms (Aziz-Janzen-Moldover 1995 He
  potential, or B anchored to the MLP; they agree to 0.005). It needs no first-principles EOS.
- **He 8000 K / 10 GPa: moderate.** Two references differ by 0.1:
  - MLP isotherm TI, 12.04 (12.01-12.07). It uses an approximate temperature derivative of Z.
  - Militzer's PBE EOS, 12.145, extrapolated 3 % in density (bridges agree to 2e-4).
- **He 10000 K / 40 and 60 GPa: weakest.** Militzer's EOS only, in range. Its absolute constant is uncertain by about
  0.11 k_B/atom (three historical values) and its T-interpolation by about 0.05. Our MLP is 1.5 % stiffer than PBE.
  The working band is +-0.3.
- **MgSiO3: no independent reference.** GS26 is itself 2PT-MF with ln z, so agreement tests consistency only.
- **Conclusion.** The 1 GPa point settles that 2PT-MF over-counts (above ST). The 10000 K points are where dropping ln z
  appears to fit, but only to within the Militzer band. No variant is shown right for both He and MgSiO3.

### Mixtures: does the bias cancel in a mixing entropy?
Test of 2026-11-10 (post-processing only):
- Inputs: the eight He-MgSiO3 mixture leaves of the mixing figure and their pure endmembers, all at 4 ps.
- Where: `he_2pt_method_papers_20261110/results/mixture_test/`
  (`mixture_test.py`).
- The MF totals reproduce the figure's ionic dS to <= 0.004 J/mol/K.

Per He atom, He in a mixture has a lower fg and a higher packing fraction than pure He at the same (T, P). The reason
is mainly its lower diffusivity (Delta 2.0-4.1 against 5.6 at 8000 K / 10 GPa, 2.1-2.5 against 3.1-3.6 at 10000 K). The
one-fluid density the code assigns to He is higher than in pure He at 8000 K and lower at 10000 K. Values below are mixture / pure, per He
atom:

| state | fg | g | fg ln z |
|---|---|---|---|
| 8000 K, 10 GPa | 0.59-0.76 / 0.83 | 0.07-0.14 / 0.05 | 0.23-0.35 / 0.18 |
| 10000 K | 0.61-0.66 / 0.70-0.74 | 0.115-0.133 / 0.08-0.10 | 0.32-0.35 / 0.26-0.28 |
| 8000 K, 1 GPa | 0.85-0.93 / 0.96 | — | 0.07-0.14 / 0.04 |

So **the identified ln z over-count per He atom is larger in the mixture (+0.03 to +0.17), not absent.**

Applying "no ln z" consistently to the mixture and both endmembers shifts the ionic dS_mix by:
- -0.19 to -0.32 J/mol/K at 8000 K / 10 GPa and 10000 K (TdS -1.5 to -3.2 kJ/mol), against dS of 9-11 J/mol/K;
- this is the net of a He part (-0.34 to -0.63) and a silicate part (+0.19 to +0.33), stable over 2-4 ps.
- At 1 GPa it is +0.6 / +0.9, but there the silicate species fall back to the Lin limit (above) and the partition
  differs between box types. The whole-Lorentzian variant moves dS by -0.7 / -2.3 J/mol/K at 1 GPa and Lin as
  published by +3.2 / +1.4, so treat those points as method-limited.
- At the dense points, Lin as published moves dS by -0.20 to +0.33 J/mol/K, the same size as the ln z shift.

The ln z part of the bias therefore largely cancels in dS. The figure's "2PT everywhere" variant is the consistent one
for the identified terms. Replacing only the pure-He value by a reference adds +1.8 to +3.8 J/mol/K and over-corrects,
because He inside the mixture keeps (more than) the same over-count. Not settled without a free-energy calculation:
- At the dense points the remainder excess differs between mixture and endmembers by up to 1.5 J/mol/K (silicate)
  and 0.8 J/mol/K (He).
  That difference mixes real non-ideal mixing with model error.
- The one-fluid convention credits ideal mixing to all degrees of freedom; crediting the gas fraction only would lower
  dS by up to 3.6 J/mol/K.
- Errors common to both box types are invisible to this test.

### Lennard-Jones code check (2026-11-10)
**In plain words.** The same front end and core were run on Lennard-Jones argon, whose exact entropy is known and for
which Lin printed his own 2PT numbers. The code is right:
- it reproduces Lin's model when the model is implemented as Lin did it;
- the memory-function route is exact for the liquid and +0.07 for the dense fluid.

The gas-like state shows the same over-count as hot He. There the core's memory-function match has no root, so the
number is the Lorentzian limit.

**What was run.** Record: `VACF_LJ_code_check_20261110/` (README,
`results/final/`).
- LAMMPS, 2048 atoms, `lj/cut` at 4 sigma, Nose-Hoover NVT; 800 ps production with velocities every 8 fs.
- Lin's argon mapping (eps = 0.238 kcal/mol, sigma = 3.405 A).
- Three Table III states: gas-like (rho*, T*) = (0.05, 1.8), dense supercritical (0.70, 1.8), liquid (0.85, 0.9).
- Exact reference: the Johnson-Zollweg-Gubbins equation of state. The implementation reproduces the 48 P/E/S/A values
  printed in Lin Table III to <= 0.001.
- Cutoff 2.5 / 4 / 6 sigma and NVE vs NVT change the MF entropy by <= 0.02. Core D is 0.98-1.01 of the multi-origin
  mean-square-displacement D.
- Variant re-evaluation: `he_2pt_method_papers_20261110/lj_adjudicate.py` and
  `he2pt_variants_sun.py`, `results/lj_*.tsv`.

| k_B/atom | gas (0.05, 1.8) | dense (0.70, 1.8) | liquid (0.85, 0.9) |
|---|---|---|---|
| ideal gas (ST) | 14.183 | 11.544 | 10.310 |
| exact (JZG EOS) | 14.071 | 9.509 | 6.898 |
| core tail route (VACF cutoff 160 / 80 / 4 ps) | 14.242 (Lin limit: no tail root at any cutoff >= 15 ps) | 9.581 (MF) | 6.897 (MF) |
| core four-moment route | 14.183 | 9.610 | 6.897 |
| tail route without ln z | 14.140 | 9.098 | 6.414 |
| Lin 2003 as published (our implementation, trimmed Fa) | 14.205 | 9.673 | 6.993 |
| Lin weight, whole Lorentzian (= core Lin limit) | 14.242 | 9.886 | 7.221 |
| Lin, Table III 2PT(Q) (p. 11799) | 14.167 | 9.697 | 7.019 |
| Lin, Table IV 2PT(Q) (p. 11805), 160-2560 ps | 14.237-14.286 | - | 6.987-6.995 |

**What it establishes.**
- *About the code.* Our implementation of Lin's model reproduces his printed values to -0.03 to +0.04 at all three
  states. The memory-function route is accurate where it has a root: 0.00 for the liquid, +0.07 for the dense fluid.
  The four-moment route is +0.11 / +0.10 / 0.00 (gas / dense / liquid).
- *About the model.* At the gas-like state every flavour is above exact: +0.13 for Lin as published, +0.17 for the
  core in its Lin limit, and +0.10 to +0.22 for Lin's own numbers. A hard-sphere gas cannot carry the excess entropy of
  the attractive well (exact S_ex = -0.113).
  - Dropping ln z is 0.41 / 0.48 *too low* for the dense fluid and the liquid. This confirms on an exact reference that
    ln z is a calibrated part of 2PT for dense fluids (as Sun et al. found for metals), not a removable error.
- *The LJ gas excess above ST is smaller than He's.* The core gives +0.06 at 160 ps (He at 1 GPa: +0.19 to +0.23).
  - The gas part is about the same (+0.06 for LJ vs +0.03 for He at 8000 K / 1 GPa).
  - The LJ remainder is entropy-neutral: -0.003, i.e. 4.71 per remainder DOF against 4.73 for a free one. The He
    remainder is +0.155, i.e. 6.3 against 4.75.
  - Inference: the He remainder sits at a much smaller fraction of kT/h (effective 0.005 vs 0.024). Purely soft
    repulsion at kT = 690 meV gives collisions that are far from the instantaneous hard-sphere ones, so the total
    spectrum departs from the Lorentzian/MF shapes at low frequency.
- *A convention error, not in our code.* An alternative implementation, `lin_literal`, puts the ideal gas at rho and evaluates CS and ln z
  at f gamma = f^2 y. Its y = f^(5/2)/Delta^(3/2) is already Desjarlais's gamma = f y. It gives 14.179 / 9.646 /
  7.101: it matches Lin at the gas and dense states, but is +0.08 (Table III) / +0.11 (Table IV) high at the liquid.
  - The decomposition: its weight (ideal gas at rho, packing f gamma) lowers S by -0.06 / -0.24 / -0.12 relative to
    the whole-Lorentzian form, and keeping Fa raises S by +0.04 / +0.21 / +0.23 relative to Lin as published.
  - These two nearly cancel at the gas and dense states but not at the liquid. The agreement at the first two is
    therefore a coincidence (inference); the liquid gap is its signature.
- *Lin's own tables disagree.* For the gas, Table III gives 14.167 and Table IV gives 14.237-14.286 (windows of
  160-2560 ps). For the liquid, Table III gives 7.019 (Q) / 6.988 (C) and Table IV gives 6.987-6.995 / 6.957-6.965.
  Checked on the rendered pages. Quote both.

**Practical rules from this check.**
- Argon's velocity memory is ps (liquid) to tens of ps (gas): use 8 fs frames and cutoffs up to a few times the D
  plateau, never the 0.5-4 ps helium plan.
  - The helium `run_leaf.sh` hard-codes the MD step (0.1 fs) and frame spacing (0.5 fs). Use the stage copy
    `pipeline/run_leaf_lj.sh` (TS_FS, SPACING_FS) for any other time scale.
  - A convergent gas-like state needs windows of >= 3 x the longest cutoff.
- Before reading a gas-like tail-route number as "memory function", check `run.stdout` for `WARNING_TAILMATCH_NO_ROOT`
  (or, in older instrumented outputs, `BROYDN_EXIT MAXITS`). If present, the number is the Lin limit (whole Lorentzian).
- Quote Lin's gas value as 14.17-14.29 (Tables III and IV), not as one number.

### Practical guidance
- Do not change the 2PT formula (ln z, gas model, delta) for production numbers without a TI anchor on the same
  potential. The variants trade a He error for a silicate error.
- Never report a 2PT absolute entropy of a gas-like fluid (fg above about 0.7; tested range fg = 0.70-0.97, pure He)
  without a TI or EOS cross-check. Always compare it with ST at the same T and V: S_2PT > S_ST is a failed check, not
  a result.
- Use He 2PT entropies only inside differences (mixing quantities) whose cancellation has been checked as above, at a
  common cutoff and route for all boxes.
  - Check `run.stdout` for `WARNING_TAILMATCH_NO_ROOT` (older outputs: `BROYDN_EXIT MAXITS`): that species is in the
    Lin limit.
  - Never combine boxes whose species sit in different limits without saying so.
- For a pure fluid, use TI along an isotherm. With Z = PV/NkT from NVT runs at densities down to the virial regime, and
  U_ex = mean potential energy per atom from the same runs:
  F_ex/NkT = integral_0^rho (Z - 1) d rho'/rho' ,  S_ex/Nk = U_ex/NkT - F_ex/NkT ,  S = S_ST(T, rho) + S_ex .
  Use B and C (virial) for the lowest densities.
- For a mixture, a single TI of the mixing free energy at one composition (switching He on in the silicate, or both
  species from ideal gas) is the decisive test of the mixing figure's entropy.

### References (checked 2026-11-10)
- Lin, S.-T., Blanco, M., Goddard, W. A. III, J. Chem. Phys. 119, 11792-11805 (2003), doi:10.1063/1.1624057.
  Full text read (Caltech authors repository copy of the journal PDF).
- Desjarlais, M. P., Phys. Rev. E 88, 062145 (2013), doi:10.1103/PhysRevE.88.062145. Full text read from
  arXiv:1311.1840v2 (arXiv page numbers; the journal version was not compared).
- Sun, T., Xian, J., Zhang, H., Zhang, Z., Zhang, Y., J. Chem. Phys. 147, 194505 (2017), doi:10.1063/1.5001798. Full
  text read from arXiv:1711.02041v1 (arXiv page numbers; supplementary material and the journal version not obtained).
- Gilmore, T., Stixrude, L., Nature 650, 60 (2026), Extended Data Table 2 (values as transcribed in the GS26 comparison
  file above).
- Aziz, R. A., Janzen, A. R., Moldover, M. R., Phys. Rev. Lett. 74, 1586-1589 (1995), doi:10.1103/PhysRevLett.74.1586
  (Table I parameters read from the page images in the 2026-11-08 test folder `refs/`).
- Lai, P.-K., Hsieh, C.-M., Lin, S.-T., Phys. Chem. Chem. Phys. 14, 15206 (2012) (one-fluid rule; cited from the code
  comments and Wilson & Stixrude, not re-read).
- Wilson, A., Stixrude, L., Geochim. Cosmochim. Acta 302, 1-17 (2021), doi:10.1016/j.gca.2021.03.015 (CC BY-NC-ND).
  Full text read from the White Rose repository copy of the publisher PDF (eprints.whiterose.ac.uk/185989); the
  publisher page refused an automated download. Supplementary material not obtained.
- PDFs of Lin, Desjarlais, Sun and Wilson & Stixrude: `he_2pt_method_papers_20261110/papers/`.
