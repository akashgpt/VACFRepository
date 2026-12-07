# Changes in the `ALCHEMY` branch, 2026

Author: Akash Gupta

This is the `ALCHEMY` branch: Lars Stixrude's VACF code with fixes to the Fortran core and a LAMMPS
front end. The original code is [stixrude/VACFRepository](https://github.com/stixrude/VACFRepository).
This branch starts from its `master` at commit `219055f` ("scaling", 2024-07-11). Every commit after
that one is ours. Changes are listed newest first. `CHANGES_fixes-20261025.md` records what was tested
for every core fix.

- **2026-11-10: LAMMPS front end, and a clear flag when the tail match fails.** The entropy can now be
  computed from LAMMPS runs, not only from VASP `XDATCAR` files. The original program gets velocities
  by interpolating positions. The front end instead uses the velocities that LAMMPS writes directly,
  turns them into a VACF, and hands it to the same Fortran entropy code. The core now also reports, per
  species, whether the memory-function tail match found a root. When it has none, that species is
  scored in the Lorentzian (Lin) limit, which is a different method, and the original outputs did not
  label it. The core's numbers are unchanged.
  - Front end (`lammps_adapter/`), three steps:
    1. `lammps_vacf.py` reads one or more LAMMPS dump files (checking every seam between them), takes
       masses from the LAMMPS data file, subtracts the center-of-mass velocity, and writes the
       multiple-time-origin atomic VACF of each species, with masses, counts, temperature and volume,
       to `core_handoff.txt`.
    2. `build_fortran_handoff.py` copies the needed Fortran sources of this repository, and three
       regions of `main.f` (cosine transform, moments, entropy), verbatim into a new build directory.
       It adds a small driver that reads the handoff, compiles with the makefile's flags, and records
       the source hashes.
    3. `run_fortran_handoff.py` runs that build and accepts it only if the output is complete and
       finite with no `PAUSE` (a legacy `PAUSE` can still exit with status 0). Its `run_report.json`
       gives the tail-match status of every species.
  - No Numerical Recipes routine, VDOS moment or entropy equation is replaced, so the 2PT model is the
    original one plus the core fixes listed here. Given the same VACF, the original program and the
    adapter driver write bitwise-identical `vdos.txt`, `vgas.txt`, `fort.125` and `fort.127` and the
    same per-element entropies. Tests cover the front end, the build, the runner, and the core on
    reference fluids (Lennard-Jones argon against an exact equation of state, MgSiO3 against Gilmore
    and Stixrude 2026). Usage and the full record are in
    [`lammps_adapter/README.md`](lammps_adapter/README.md).
  - Core output (`broydn.f`, `bfindm.f`, `main.f`). A `TAILMATCH` line per species gives Bg, the
    residual recomputed at the returned Bg, and a MAXITS flag. When Broyden reaches MAXITS (no root), a
    `WARNING_TAILMATCH_NO_ROOT` line is printed. In the stock program the legacy `pause` in `broydn`
    comes first and, with standard input closed, still ends the run. The entropy-table header
    `fgasmean` is renamed `fgas_unwtd_mean`, because it is the unweighted mean over species. The
    comment on `smix` now matches the code.
  - Limits stated in the guide: the atomic VACF front end is validated, but fluid 2PT-MF entropy and
    absolute molecular entropy remain experimental. For hot pure helium the 2PT absolute entropy is
    too high, by 0.23 to 0.55 k_B per atom at the four states tested, and at 8000 K and 1 or 10 GPa it
    even exceeds the ideal-gas (Sackur-Tetrode) value, which no classical fluid can do. Use helium 2PT
    entropies only inside differences whose cancellation has been checked (guide section "Known
    bias"). For any gas-like fluid (gas fraction above about 0.7) the guide asks for a
    thermodynamic-integration or equation-of-state check before a 2PT absolute entropy is reported.
- **2026-10-25: solver fixes in the Fortran core.** Some root finders in the core could stop or loop
  forever on some inputs, for example helium and helium-silicate melts, and the four-moment fit could
  land on a root with a negative oscillator weight. They now finish, and the four-moment fit returns
  the smallest admissible root. Other edits remove invalid floating-point operations and out-of-bounds
  reads. Wherever the original finished, the default (tail-match) entropy is unchanged.
  - Can change numbers, on the four-moment route only (the tail-match result is unchanged to all
    printed digits):
    - `bfind4.f` (four-moment fit). The old three-unknown Broyden solve started next to a pole and
      could land on either of two roots. One of them has a small negative oscillator weight at a very
      high frequency. The fit is now reduced exactly to one equation in Bg, scanned on a log grid, and
      the smallest admissible root is returned. With no admissible root it returns Bg = -1 and prints a
      message, so that route gives NaN instead of a wrong number. On the 15 NH3-H2 test cases one
      four-moment total moved by 0.14 Nk and the others by at most 5.6e-8 Nk.
  - Change nothing where the original finished, but let runs finish that used to stop or hang:
    - `gamfind.f` (hard-sphere packing fraction). The bracket search `cage` cannot reach the root when
      the normalized diffusivity Delta is above about 2.85 (helium, for example), and the run paused
      with "root must be bracketed for zbrent". It now falls back to the interval [0, 1], where the
      root is unique. Wherever `cage` worked, the results are identical bit for bit.
    - `lnsrch.f` (line search). After a singular Jacobian the Newton step is not finite and the
      backtracking loop never ended. It now ends. Every call that finished before gives identical
      output. For a call that used to hang, the value returned is the last iterate, not a root.
  - Never change a number:
    - `funcv.f`: removes a dead read past the end of an array.
    - `main.f`: `omega1` and `bsec` (parameters of the exponential-memory and sech(at)cos(bt) model
      VACFs) are computed only where they are defined. This removes NaN operations. Used values are
      unchanged.
    - `main.f`: `exp()` underflow guard in the exponential-memory VACF and Gaussian diagnostic outputs
      (`fort.151`, `fort.161`). Values change by less than 1e-217 and do not enter the entropy. An
      exact zero can now print as -0.0.
    - `main.f`: a diagnostic write of `cof` now stops at `mint` instead of reading past the array.
