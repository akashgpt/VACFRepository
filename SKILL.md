---
name: vacf-2pt-alchemy
description: Use when working with this VACF / 2PT-MF entropy repository (ALCHEMY branch), to compute entropies from a VASP XDATCAR or from LAMMPS velocity dumps, to judge whether a run succeeded, or to change the Fortran core, the LAMMPS adapter or the documents.
---

# VACF / 2PT-MF entropy, ALCHEMY branch

This repository is Lars Stixrude's VACF code. It computes the velocity autocorrelation function (VACF),
the vibrational density of states (VDOS) and the 2PT-MF entropy of a fluid or solid. This branch starts
from his `master` at commit `219055f` and adds fixes to the Fortran core and a LAMMPS front end. The only
branch is `ALCHEMY`. The code is Lars Stixrude's, so cite Wilson and Stixrude 2021, and for the
modifications of this branch also cite Gupta and Deng 2026 (see `README.md`).

Read this file first, then the document that matches your task (see "Where to look").

## Repository map

- `main.f`: the original main program. It reads `XDATCAR`, builds the VACF, transforms it to the VDOS,
  splits gas-like and solid-like parts, and writes the entropy.
- `P1`: compile-time parameters (`ratio`, `potim`, `mint`, `nintmax`, `dampfactor`, `solid`, `LTHz`,
  array sizes). It is included at compile time, so a change needs a rebuild.
- `makefile`: builds the executable `main` with gfortran. `const.inc` holds constants.
- Solver files changed on this branch: `bfind4.f`, `gamfind.f`, `lnsrch.f`, `broydn.f`, `bfindm.f`,
  `funcv.f`, and `main.f`. The other `.f` files are the original routines.
- The tracked `.o` files come from the original author's builds. Rebuild from source.
- `BENCHMARK/`: an `XDATCAR` and the output files of the original program on it.
- `lammps_adapter/`: the LAMMPS route.
  - `lammps_vacf.py`: reads LAMMPS dumps and writes the VACF handoff.
  - `build_fortran_handoff.py`: builds the Fortran core for one handoff.
  - `run_fortran_handoff.py`: runs that build and checks its output.
  - `run_lammps_2pt.py`: runs the three steps from one settings file.
  - `P1_MLMD`: template of that settings file (one `name = value` line per setting).
  - `test_*.py`, `tests/lj_eos_jzg.py`, `tests/fixtures/`: tests and their stored inputs.
  - `create_gaussian_handoff_fixture.py`: makes synthetic handoffs for smoke tests.
- Documents:
  - `README.md`: the original README, then the section "LAMMPS simulations (ALCHEMY branch)" and a short
    `## Updates` summary.
  - `lammps_adapter/README.md` (the guide): usage, options, checks and measured records of the adapter.
  - `CHANGES_2026.md`: every change of this branch. Part 1 is the dated overview. Part 2, "Test record of
    the core fixes", holds what was tested for each core fix.

## Route 1: VASP XDATCAR (original program)

Edit `P1` as Lars's README describes, build with `make`, and run `./main` in a directory that holds the
`XDATCAR`. The program writes `vacfout`, `vacf.txt`, `vdos.txt`, `vgas.txt`, `damp.txt` and `fort.*`
files there, as in `BENCHMARK/`. If a `scale.txt` file is present, `main.f` reads per-species scale
factors from it. The makefile link line carries a macOS SDK flag (`LIB2`). The adapter build leaves it
out.

## Route 2: LAMMPS dumps (this branch)

Use this route for LAMMPS runs, for example molecular dynamics with machine-learning potentials. It
needs `metal` or `real` units, a custom dump with `id type vx vy vz`, a fixed set of atoms, a regular
frame interval, and a fixed, fully periodic orthogonal or restricted-triclinic box. A changing box (NPT)
is refused.

One command from a settings file, run from the run folder (placeholders in angle brackets):

```bash
cp <repository>/lammps_adapter/P1_MLMD .
python -B <repository>/lammps_adapter/run_lammps_2pt.py P1_MLMD
```

Fill in the required settings in the copy before you run it. The same run as three commands, run from
`lammps_adapter/`:

```bash
python -B lammps_vacf.py --dump <block1.dump.gz> <block2.dump.gz> --data <conf.lmp> \
	--type-elements <1=H,2=N> --units metal --timestep-fs <dt> --max-lag-fs 500 \
	--start-frame 0 --block-frames <n> --output <cache>
python -B build_fortran_handoff.py --upstream .. --handoff <cache>/core_handoff.txt \
	--build-dir <build> --damping-fs 500 --compiler gfortran
python -B run_fortran_handoff.py --build-dir <build>
```

- Step 1 writes `trajectory.json`, `velocities.bin`, `vacf.npz`, `vacf.tsv`, `analysis.json`,
  `core_handoff.txt`, and `vdos.tsv` (a Python diagnostic, not used for the entropy).
- Step 2 copies the needed Fortran sources and three regions of `main.f` into `<build>`, writes `P1` and
  `main_handoff.f`, compiles `main_handoff`, and writes `compile.log` and `dependency_report.json`.
- Step 3 writes `vacfout`, `vdos.txt`, `vgas.txt`, `damp.txt`, `fort.*` and `run_report.json`.
- `P1` on this route: the build overwrites `potim` (with the frame spacing of the handoff),
  `dampfactor` (from `--damping-fs`), `ntypmxp` and `nstepsp`. It sets `solid` when asked, otherwise
  `solid` acts as written, like `LTHz`. `ratio`, `mint`, `nintmax` and `natomsp` are not used.
- All settings and their defaults: the comments in `P1_MLMD`, and the guide, "Minimal package
  commands" and "VACF cutoff and damping".

## How to judge a run

- Exit status alone is not success. A legacy `PAUSE` can return 0. `run_fortran_handoff.py` accepts a
  run when all hard checks pass: return code 0, no timeout, a complete finite `vdos.txt`, a finite
  `vgas.txt` (fluid runs), a finite entropy row in `vacfout`, no `PAUSE` and no hard floating-point
  flag. Otherwise it exits with status 2 and its stop line names the failed checks. Read `accepted` and
  `failed_checks` in `run_report.json`.
- Floating-point flags: at the end of a run the gfortran runtime prints a note that names the flags it
  raised. `run_report.json` lists them in `floating_point_flags` (`floating_point_exception_seen` is true
  for any note). `IEEE_UNDERFLOW_FLAG` and `IEEE_DENORMAL` are soft: they do not block acceptance,
  because they mark results below about 2.2e-308 (in the runs examined, spectrum tails), too small to
  change a sum of normal-sized terms. Every other flag is hard. A soft flag is listed in `soft_notes`
  and printed as "Note (soft check, run accepted)". The soft list is the constant `SOFT_FLAGS` in
  `run_fortran_handoff.py`.
- Tail-match status per species: `run_report.json` fields `tailmatch` and `fallback_species`, and the
  core's stdout lines `TAILMATCH species ...` and `WARNING_TAILMATCH_NO_ROOT species ...`. A species
  with no root is scored in the Lorentzian (Lin) limit, a different gas model from the memory function.
  Report such a value as that. In the stock core the legacy `pause` in `broydn` then ends the run
  (standard input is closed), and the runner rejects it.
- `dependency_report.json` records the source and region hashes, the compile command, the damping and
  the per-species cutoffs. It records them and asserts nothing.
- Entropy table columns: `fgas_unwtd_mean` was called `fgasmean` before 2026-11-10. It is the unweighted
  mean of the species gas fractions.
- For gas-like fluids, read the measured records in the guide sections "Known bias" (hot helium) and
  "Lennard-Jones code check" before quoting an absolute entropy.

Traps:

- A build runs once: the core opens its outputs as new files. Make a fresh build to rerun. The other
  traps (new folders, time step, cutoff modes, block length, timeout, cache size, `solid`) are stated
  in the comments of `P1_MLMD` and in the guide.

## Tests

From `lammps_adapter/`, run each file with `python -B <file>` (each calls `unittest.main`):

- `test_lammps_vacf.py`: the front end (VACF estimator, units, cells, dump seams, failures, cutoffs).
- `test_build_fortran_handoff.py`: the builder's per-species cutoff and damping handling.
- `test_run_fortran_handoff.py`: the runner's output checks.
- `test_run_lammps_2pt.py`: the settings file, the command lines built from it, and byte identity with
  the three commands run by hand.
- `test_core_reference_fluids.py`: the core on stored handoffs in `tests/fixtures/` (regression totals,
  Lennard-Jones argon against the equation of state in `tests/lj_eos_jzg.py`, MgSiO3 against Gilmore and
  Stixrude 2026, sum rule, ideal-gas term). Expected numbers and provenance: `tests/fixtures/REFERENCE_FLUIDS.md`.

Requirements: Python 3.10 or newer with NumPy, and GNU Fortran (`gfortran`). The core tests skip
without `gfortran`. The original program has its own check: rebuild and compare with `BENCHMARK/`.

## Notes for changes

- A core source change alters the hashes the adapter records and can change regression values. Rerun
  the tests and record the result in Part 2 of `CHANGES_2026.md`.
- The build finds three regions of `main.f` by exact anchor lines and copies a fixed list of sources
  (`SOURCES` in `build_fortran_handoff.py`). Editing an anchor or adding a routine those regions call
  needs a matching change there. `test_core_reference_fluids.py` expects exactly three legacy pauses in
  `broydn.f` (see `REFERENCE_FLUIDS.md`).
- The command-line interface of the three scripts is used by existing wrappers, by `run_lammps_2pt.py`
  and by tests. Extend it, do not break it.
- Every change gets a dated entry in `CHANGES_2026.md` (Part 1, newest first, and Part 2 for what was
  tested). A change a user sees also gets a one-line summary in `README.md` `## Updates`. Keep one
  change file only.
- Leave Lars Stixrude's README text and the title and citation block as they are. Our additions to
  `README.md` are the section "LAMMPS simulations (ALCHEMY branch)" and the short `## Updates` summary.
- Run products record absolute paths, so keep them out of the repository.

## Where to look

| Question | File and section |
|---|---|
| What the original program computes, `P1` parameters | `README.md`, Lars's text |
| What the LAMMPS route accepts, computes and which options matter | `README.md`, "LAMMPS simulations (ALCHEMY branch)" |
| Commands, cutoff and damping modes | guide, "Minimal package commands", "VACF cutoff and damping" |
| What the run checks mean | guide, "Isolated original-core status" |
| Tail-match status and the Lin limit | guide, "Known bias", paragraph "The Lin limit of the memory function" |
| Measured records for hot helium and Lennard-Jones argon | guide, "Known bias", "Lennard-Jones code check" |
| What changed on this branch and why | `CHANGES_2026.md`, Part 1 |
| How each core fix was tested, open records | `CHANGES_2026.md`, "Test record of the core fixes" |
| Reference-fluid fixtures and expected numbers | `lammps_adapter/tests/fixtures/REFERENCE_FLUIDS.md` |
