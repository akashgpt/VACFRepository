# Changes in the `ALCHEMY` branch, 2026

Modifications by Akash Gupta

This is the `ALCHEMY` branch: Lars Stixrude's VACF code with fixes to the Fortran core and a LAMMPS
front end. The original code is [stixrude/VACFRepository](https://github.com/stixrude/VACFRepository).
This branch starts from its `master` at commit `219055f` ("scaling", 2024-07-11). Every commit after
that one is ours. Changes are listed newest first. The second part of this file,
[Test record of the core fixes](#test-record-of-the-core-fixes), records what was tested for every core fix.

- **2026-12-10: an underflow note no longer fails a run.** At the end of a run the gfortran runtime prints
  a note that names the floating-point flags it raised. An underflow or denormal flag means some result
  fell below about 2.2e-308, the smallest normal double. In the runs examined these were spectrum tails,
  too small to change a sum of normal-sized terms. The runner used to refuse every run with any such
  note, and then printed "no complete finite entropy artifact", which is wrong when the output is
  complete and finite. Now `lammps_adapter/run_fortran_handoff.py` reads the
  flag names and sorts them into hard and soft:
  - `IEEE_UNDERFLOW_FLAG` and `IEEE_DENORMAL` are soft. Every other flag is hard. The soft list is one
    constant, `SOFT_FLAGS`. A note whose flag names cannot be read counts as hard.
  - `accepted` is true when all hard checks pass: return code 0, no timeout, complete finite VDOS table,
    complete finite gas VDOS table (fluid runs), finite entropy row, no legacy `PAUSE`, no hard flag.
  - `run_report.json` gains `floating_point_flags` (the names in the note), `failed_checks` (the hard
    checks that failed, empty when accepted) and `soft_notes` (one entry per soft flag seen).
    `floating_point_exception_seen` keeps its meaning: true for any note.
  - A run that is not accepted stops with exit status 2 and a line that names the failed checks, for
    example "Stopped: not accepted. Failed checks: hard floating-point flag (IEEE_INVALID_FLAG).
    Inspect run_report.json." An accepted run with a soft flag exits with status 0 and prints one line
    per flag, for example "Note (soft check, run accepted): IEEE_UNDERFLOW_FLAG was raised."
  - The core, the other scripts and the settings are unchanged. Only a run whose note names soft flags
    alone gives a different verdict: accepted now, refused before.
- **2026-12-10: shorter documents.** The README section on LAMMPS lists the settings without their
  defaults, which are in the comments of `P1_MLMD`. `SKILL.md`, this file and the guide drop text that
  is stated elsewhere or out of date, and local paths. `lammps_adapter/tests/fixtures/make_reference_fluid_fixtures.py`
  now takes the folder of its source handoffs as `--source-root`. From the same source handoffs it
  writes byte-identical fixtures. The core, the three scripts and the expected test numbers are
  unchanged.
- **2026-12-07: one settings file and one command for the LAMMPS route.** A LAMMPS run used to need three
  commands with many command-line options. Its settings can now sit in one file, `P1_MLMD`, in the style
  of `P1`, and one command runs the three steps. The three scripts and their options are unchanged, so
  given settings give the same result as before.
  - `lammps_adapter/P1_MLMD`: a commented template with one `name = value` line per setting. It uses
    Lars's names where the meaning is the same: `dampfactor` (the time in fs at which the VACF is
    multiplied by 0.1) and `solid`. It is read by the script, not included by Fortran. Facts of the
    trajectory, such as the frame spacing, are not settings. Relative paths resolve against the folder
    of the file.
  - `lammps_adapter/run_lammps_2pt.py`: reads the file and refuses unknown, repeated or missing settings
    with the line number. It builds the command lines of `lammps_vacf.py`, `build_fortran_handoff.py`
    and `run_fortran_handoff.py` and runs them in order. It stops at the first failure and exits with
    that step's status, or with the core run's verdict. An omitted optional setting is not passed, so
    the script that owns it keeps its default. Once the first step has succeeded, it writes a copy of
    the settings and a record with the command line of each step it starts into the cache folder.
  - Before the first step it refuses what a later step would refuse only after it: existing or identical
    cache and build folders, a numeric `dampfactor` in plateau mode, and malformed `dampfactor`, `solid`
    or `timeout_seconds` values.
  - `lammps_adapter/test_run_lammps_2pt.py`: tests of the parsing and the command lines, and two
    end-to-end runs that compare every output byte with the three commands run by hand.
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
    adapter driver write bitwise-identical `vdos.txt`, `vgas.txt`, `fort.125` and `fort.127`, so the
    per-element entropies rebuilt from them are the same. Tests cover the front end, the build, the
    runner, and the core on reference fluids (Lennard-Jones argon against an exact equation of state,
    MgSiO3 against Gilmore and Stixrude 2026). Usage and the full record are in
    [`lammps_adapter/README.md`](lammps_adapter/README.md).
  - Core output (`broydn.f`, `bfindm.f`, `main.f`). A `TAILMATCH` line per species gives Bg, the
    residual recomputed at the returned Bg, and a MAXITS flag. When Broyden reaches MAXITS (no root), a
    `WARNING_TAILMATCH_NO_ROOT` line is printed. In the stock program the legacy `pause` in `broydn`
    comes first and, with standard input closed, still ends the run. The entropy-table header
    `fgasmean` is renamed `fgas_unwtd_mean`, because it is the unweighted mean over species. The
    comment on `smix` now matches the code.
  - Helium record: the 2PT absolute entropy of hot pure helium is too high. See the guide section
    "Known bias".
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

## Test record of the core fixes

Base: Lars Stixrude's VACFRepository, `master` @ 219055f ("scaling"). This branch only adds small, separate commits.
On 2026-10-25 this record was started on a branch `fixes-20261025`, in a separate `git worktree` of the local clone, whose `master`
was left untouched. Those commits are now part of the `ALCHEMY` branch.
Test records named below by folder or file name only (for example `VACF_bfind4_roots_20261025/RESULTS.md`) are kept by the
authors outside this repository.

Purpose (2026-10-25): carry the neutral fixes of the modified H2O-H2 copy over to the LAMMPS-adapter workflow as separate,
documented changes, and check that the NH3-H2 pilot results do not change except where the solver previously failed.

### Commits

| hash | file | change | intended effect on results |
|---|---|---|---|
| 61c626a | funcv.f | drop the dead `As = x(2)` in the `ibtyp = 2` branch | none (the value is overwritten two lines later); removes an out-of-bounds read (x has n = 1 element in `bfind2`) |
| 37f6b01 | main.f | compute `omega1` only for the underdamped memory function; drop unused `tratio`/`oratio`; `bsec`: drop the always-overwritten Eq. 13 assignment, take `sqrt(fmom2 - asec^2)` only in the `else` branch | none; removes sqrt-of-negative / divide-by-zero operations |
| ccbf542 | main.f | zero the overdamped `exp(-am t)`, `exp(-ap t)` and the Gaussian `exp(-omega0^2 t^2/2)` when the argument is >= 500 | < 1e-217 in two diagnostic files; an exact zero may print as `-0.000...` |
| d72c745 | main.f | `write(99,*) (cof(k),k=1,mint)` instead of `k=1,5` (`cof` is dimensioned `mint` = 4) | none (diagnostic write); removes an out-of-bounds read |

Deliberately NOT ported from the modified H2O-H2 copy: the `bcalc.f` change that dropped the `2 +` of Desjarlais (2013) Eq. 20
(a bug), the debug prints and `test123` file, the makefile debug flags, the `readxdatcar.f` line split, the `flush (12)` removal, and the
reformatting of `taumem` (the same expression). The `broydn.f` `MAXITS` 500 -> 100000 change was ported as a separate commit, tested,
and DROPPED (2026-10-25): see "MAXITS" below.

### What reaches the LAMMPS adapter

`lammps_adapter/build_fortran_handoff.py` copies `funcv.f` and `broydn.f` (and 24 other files) verbatim, but from `main.f` only three
anchored regions: the cosine transform, the moments/delta block, and the entropy tail (`if (solid) then` to the end). It excludes the
exponential-memory-function block and the sech(at)cos(bt) block, which is where the `omega1`, `bsec` and `exp` edits live.

| commit | reaches the adapter build? | evidence |
|---|---|---|
| 61c626a funcv | yes (compiled, but the dead read is removed by the optimiser) | adapter binary identical to upstream's (sha256 9c8914f5...) |
| 37f6b01, ccbf542 main.f | no | the three copied regions have identical sha256 in upstream and in this branch (cosine 4aa5708b..., moments c29cd261..., tail 916e9d92...); generated `main_handoff.f` identical |
| d72c745 main.f (cof write) | no | the `polcof`/`write(99)` loop is outside the three copied regions |

The adapter does not assert upstream hashes; `dependency_report.json` only records them. After this branch the recorded values are:
`main.f` 4d29747a... -> 7088d557e1e56264b6b5f68a6022d9daeaa8c0ba6ead6410a8d925d270f3051e, `funcv.f` 7b0db7d8... ->
f85497defe22c9cd349ee9d08cf06604a14740fa7c88affffe846550e15abf67; `broydn.f` is unchanged (upstream fcf09623...). The region hashes
and the other 23 sources are unchanged. No check was changed. (`main.f`'s recorded hash changes again with d72c745; re-read it from
`dependency_report.json` after a build.)

Build the adapter from this branch exactly as from upstream, with `--upstream` set to this repository (`--upstream ..` from `lammps_adapter/`).

### Verification (2026-10-25)

All products, scripts and logs: `VACF_adapter_neutral_fixes_20261025/`
(`RESULTS.md` there has the per-case tables and the Broyden diagnostics).

- Harness check: building the adapter from upstream reproduces the archived pilot sources and the archived four-moment outputs
  byte for byte (15 pilot handoffs: 12 large-cell, 3 small-cell).
- 15 handoffs x {upstream, a-c, a-d, upstream + d only} x {adapter full-tail mode, pilot four-moment mode}: every output file is
  byte-identical across variants (vdos, vgas, damp, fort.124/125/127, vacfout, stdout), so every entropy number is unchanged. In the
  full-tail mode all variants stop at the same legacy PAUSE (see MAXITS).
- `-fcheck=bounds`: upstream `funcv.f` aborts at line 25 (`Index '2' of dimension 1 of array 'x' above upper bound of 1`); the fixed one runs.
- Original main program on upstream's own `BENCHMARK/XDATCAR`: all 15 files compared (including those carrying the memory-function,
  sech and Gaussian blocks) identical for upstream, a-c and a-d; runtime flags drop from INVALID+UNDERFLOW+DENORMAL to INVALID.
- Isolated old-vs-new test of the `main.f` edits on grids: used values identical (omega1 0/18844 mismatches, bsec 0/282807); IEEE_INVALID in
  21557 of 40401 (omega1) and 226016 of 282807 (bsec) old points, 0 new; IEEE_UNDERFLOW in 43391 old evaluations, 0 new; max exp change 7e-218.
- Broyden diagnostics (print-only copy of `broydn.f`; no change of any logic), per call: `RESULTS.md`, `broyden_diagnostics.tsv`.

### MAXITS (tested, not adopted)

Upstream stops at `pause 'MAXITS exceeded in broydn'`; callers ignore `check`. On the pilot data the only calls that reach 500 iterations are
the high-frequency tail fits of NH3-N and mixture-N (10 of 75 calls); all 10 reach 100000 and pause again with an unchanged residual (B drifts
linearly, ~100 per iteration, to ~1e7), and the 5 H2 tail fits stop on a singular Jacobian at iteration 1. The pilot's four-moment route never exceeds
201 iterations, so it is unaffected. The larger cap costs ~0.4 s per run. It is harmless here but is not a convergence fix, and since no
caller reads `check` a longer run could end on a spurious root that nothing flags. It was dropped (2026-10-25). The measurements above
were made with it in place (commit 8248018, since removed from the branch).

### Stale-residual exit in `broydn.f` (measured 2026-10-25, NOT fixed)

`lnsrch` evaluates every trial point into the shared `fvec`/`f`; when the step is too small it restores `x = xold` and returns
`check = .true.` without recomputing the residual (`lnsrch.f:38-43`), and `broydn.f:133-140` then tests that stale `fvec` against TOLF
and returns "converged". So "converged" means x is within TOLX (1e-7 relative) of a point with |F| < TOLF, not |F(x)| < TOLF.
Measured effect on the entropy: at most ~1e-7 Nk/atom on all 15 NH3-H2 pilot handoffs and on 28 He C8 handoffs (below vacfout's
1e-5 printing), so it is cosmetic. The one-line fix (`if(check) f=fmin(x)` after the lnsrch call) was tested and is NOT applied: it
changes the bfind4 path, is no closer to the polished root than the current code, and makes one pilot run stop at MAXITS.
What the test did expose: `bfind4` is start-point sensitive (a 1e-8 shift of its start moves small_NH3 H to a second exact root,
-0.142 Nk = 2.4 %), and the He C8 bfind4 fit does not converge in 21 of 28 handoffs. Record:
`VACF_broydn_stale_residual_20261025/` and
`VACF_broydn_stale_residual_test__pu__20261025.md`.

### `bfind4` root selection (2026-10-25)

| hash | file | change | intended effect on results |
|---|---|---|---|
| (this commit: "bfind4: solve the reduced four-moment equation ...") | bfind4.f | replace the three-unknown Broyden solve by the exact one-dimensional reduction: for each Bg the gas parameters follow from `bcalc` and the two-oscillator solid is the two-point quadrature of the gas-subtracted moments, so only R(Bg) = f1 A1^4 + f2 A2^4 - m4 = 0 remains; scan Bg on a log grid (1e-6..1e4 fs^-2, 200/decade), bracket the sign changes that are not the pole at the bfind2 point (det H2 = 0), polish with `zbrent` + secant, and return the SMALLEST Bg whose solid is admissible (f1, f2 > 0, 0 < A2 <= A1 <= (pi/potim)^2); no admissible zero -> Bg = -1, Ag = fg = 0 and a printed message | deterministic root choice: R(Bg) has two zeros separated by the pole, and Broyden (started at the pole) could land on either; the upper zero carries a small negative oscillator weight at a very high frequency. 15 NH3-H2 pilot handoffs: four-moment totals unchanged to <= 5.6e-8 Nk except small_NH3 (5.78836 -> 5.64671, -0.1417 Nk: upstream sat on the negative-weight zero). 28 He-MgSiO3 C8 handoffs: 11 windows get a finite four-moment total (He root replaced the MAXITS stop), 17 become NaN because He and/or Mg have no admissible zero. The default tail-match route (`bfindm`) is unchanged to all printed digits (its start changes, its unique root does not). Record: `VACF_bfind4_roots_20261025/RESULTS.md`, `bfind4_root_structure_and_He__20261025.md` |

Reaches the LAMMPS adapter: yes (`bfind4.f` is copied verbatim). `funcv.f`'s `ibtyp = 4` branch is no longer called by `bfind4` (kept unchanged).
Not changed here (open, see the report; the `cage` part was fixed afterwards, see the next section): the `cage` bracket in `gamfind` still cannot bracket the hard-sphere root for Delta > ~2.85 (He); the four-moment
route remains unsuitable for He because M6 and M8 of a near-Markovian spectrum are set by the high-frequency noise floor.

### `gamfind` cage fallback (2026-10-25)

| hash | file | change | intended effect on results |
|---|---|---|---|
| (this commit: "gamfind: fall back to the bracket [xlow, xupp] when cage cannot bracket the hard-sphere root") | gamfind.f | after `call cage(gameq,x1,x2,xlow,xupp,ires)`: `if (ires .ne. 1) then x1 = xlow; x2 = xupp`, i.e. [0, 1]. `cage` (zbrac with absolute limits) expands from 0.5 by golden-ratio steps and returns without a bracket when the next step would cross a limit (`ires` = -1/-2) or after 100 steps (`ires` = 0); for Delta > ~2.85 (He: gamma 0.073) it cannot reach the root, and `zbrent` then pauses with "root must be bracketed for zbrent". `gameq` falls monotonically from +1 at gamma = 0 to -Delta^(3/5) at gamma = 1, so the root is unique and [0, 1] always brackets it | none wherever `cage` brackets (`ires` = 1): 25/25 pilot gamfind calls (Delta 0.380-2.414) have identical bracket and gamma, tail-route fg and totals to upstream 219055f bit for bit; every output file of the pilot handoffs is byte-identical to ccfb9a4 in the diagnostic tail and four-moment flows and in the plain flow. He (Delta 3.94-4.19, 100/100 C8 windows) goes from the PAUSE to a finished run; its 400 gammas (4 species x 100 windows) equal the PAIR-B diagnostic clamp bit for bit. Record: `VACF_2PT_fixes_cage_cutoff_20261025/RESULTS.md`, `vacf_2pt_fixes_cage_cutoff_nan__20261025.md` |

Reaches the LAMMPS adapter: yes (`gamfind.f` is copied verbatim). The zbrent tolerance (1e-5) is unchanged, so gamma on the [0, 1] bracket is a different iterate sequence of the same unique root, accurate to the same 1e-5.

### `lnsrch` termination on a non-finite Newton step (2026-10-25)

| hash | file | change | intended effect on results |
|---|---|---|---|
| (this commit: "lnsrch: end the backtracking when alam <= alamin, so a non-finite Newton step cannot loop forever") | lnsrch.f | `if(alam.lt.alamin)` -> `if(alam.le.alamin)` (one token + comment). After a singular Jacobian (a legacy `pause` that the diagnostic flows skip) the Newton step p is non-finite, `test` = Inf, `alamin = TOLX/test` = 0 and the NaN objective keeps `alam` shrinking by 0.1 until it underflows to 0; `0 .lt. 0` is false, so the loop never ended (the process sat in `pow` inside `bcalc`). With `.le.` the existing branch (`x = xold`, `check = .true.`, return) is taken after ~320 trial points | none for any call that terminated before (outputs byte-identical): He-C8 windows on e8ad300 (Broyden `bfind4`): 98/98 formerly finishing windows identical in the tail and four-moment diagnostic flows; on 8248018: 93/93; on ccfb9a4 + cage fix: 115 handoffs x 3 flows identical (nothing hung before or after). Formerly infinite loops now end: 2 windows (e8ad300: cut250_damp500/blk1ps_17, cut500_damp250/blk1ps_12), 7 windows (8248018). At ccfb9a4 `bfind4` no longer calls Broyden and 0/345 runs hang; the unmodified flow stops at the legacy `pause` ("singular Jacobian", "MAXITS", "r singular") before the loop can start in all 9 windows. A literal `f.ne.f` guard (end the search on a NaN objective) was tested and NOT adopted: NaN trial points are routinely recovered by `max(NaN, .1*alam)`, so it changes 47-51 of 98 formerly finishing windows. Caveat (not fixed): `lnsrch` returns `check = .true.` with `x = xold` but `broydn` then tests the stale NaN `fvec`, whose `test` stays 0, and reports "converged"; the number of such a call is the last iterate, not a root. Record: `VACF_2PT_fixes_cage_cutoff_20261025/RESULTS.md` |

Reaches the LAMMPS adapter: yes (`lnsrch.f` is copied verbatim).

### `gamfind.f` file mode (2026-10-25)

| hash | file | change | intended effect on results |
|---|---|---|---|
| (this commit: "gamfind: restore the executable file mode dropped by 308fcf7 (no content change)") | gamfind.f | restore executable mode (100644 -> 100755), dropped by 308fcf7 | none (mode only; content unchanged) |

### Tail-match "no root" warning and the `smix` comment (2026-11-10)

| hash | file | change | intended effect on results |
|---|---|---|---|
| (this commit: "broydn/main: print a warning when the tail match has no root; correct the smix comment") | broydn.f | a logical `maxhit` in a new `COMMON /brmax/`, set `.false.` on entry and `.true.` just before the legacy `pause 'MAXITS exceeded in broydn'`; a new `INTEGER FUNCTION nbrmax()` (same file) returns 1 if the last call ended at MAXITS, else 0 (integer so that implicitly typed callers need no declaration) | none (flag only) |
| (same commit) | main.f | after `call bfindm` in the tail-match loop (loop 51, the default route): `if (nbrmax() .eq. 1)` print one line `WARNING_TAILMATCH_NO_ROOT species <j> <name> cutoff_fs <nintegrate*potim> Bg_fs-2 <Bg> : no tail-match root (broydn MAXITS); scored in the Lorentzian (Lin) limit` on standard output | print only; no number changes |
| (same commit) | main.f | lines 568-569: the comment said `smix` "is no longer calculated"; it now says what the code does (SIG uses the total volume; Wa uses the one-fluid volume, so `smix` is computed in loop 61 and added to the total) | none (comment) |

Why: with no tail-match root, Broyden runs to MAXITS while Bg drifts upward (to ~5e4 fs^-2), so fg -> fg_HS and the species is scored with the
whole Lorentzian gas (the Lin limit). The plain core then stops at the legacy `pause` (stdin closed). The print-only instrumented flows that turn
pauses into prints (`run_cases.patch_broydn`, used by the He-MgSiO3 pipelines) went on silently. Measured cases: Si in pure MgSiO3 at 8000 K / 1 GPa
(every cutoff >= 1 ps); Si in mixture C4 and Mg, O, Si in C3 at 8000 K / 1 GPa; Lennard-Jones argon at rho* = 0.05, T* = 1.8 (every cutoff >= 15 ps).
Only the MAXITS exit is flagged. A `check` exit (lnsrch step too small) is not flagged. Most such exits sit within TOLX of a root (the
stale-residual exit above), and telling them apart from a true local minimum would need a new tolerance. Example of a missed case: the
Lennard-Jones gas at cutoffs <= 10 ps ends on `check` with a residual of up to 6 % (whether a root exists there was not checked).

Reaches the LAMMPS adapter: yes. `broydn.f` is copied verbatim, and the `main.f` edits lie in the copied entropy tail (`if (solid) then` to the end).
The anchors used by `run_cases.patch_broydn` / `patch_driver` / `scan_core.patch_species` are unchanged, and the warning line is printed after
Broyden's own `BROYDN_EXIT MAXITS` tag in those flows. The four-moment route skips loop 51 and prints no warning (`bfind4` has its own message).

Verification (`VACF_tailmatch_warning_20261110/`, `RESULTS.md`), system gfortran 8.5.0 (the compiler of the
production binaries) with the makefile flags:
- original main program on `BENCHMARK/XDATCAR`: all 17 output files byte-identical before and after;
- adapter unit tests 20/20, and the reference-fluid test `test_core_reference_fluids.py` (10/10,
  run on staged copies), pass before and after;
- 2026-11-06: the 20 adapter tests (`test_lammps_vacf.py` 12, `test_build_fortran_handoff.py` 4, `test_run_fortran_handoff.py` 4) pass under NumPy 1.26.4 and 2.4.2 (`np.trapezoid` with a fallback to `np.trapz`);
- instrumented tail route (`scan_core.py`, as in production) on the pure-He leaves (23 handoffs) and on pure MgSiO3 at 8000 K /
  1 GPa (8 handoffs). Every output file is byte-identical to the production outputs, except `run.stdout`, which differs only by
  the added lines. There is exactly one warning (Si) at each MgSiO3 8000 K / 1 GPa cutoff of 1-10 ps, none at 0.5 ps (Si has a
  root there), and none for He. This includes He and Mg/O calls that end on a `check` exit;
- Lennard-Jones gas (rho* = 0.05, T* = 1.8; cutoffs 20 and 160 ps): one warning for Ar at each cutoff, all other output identical;
- plain (uninstrumented) adapter build, MgSiO3 8000 K / 1 GPa, 4 ps: the run still ends at the legacy `PAUSE MAXITS exceeded in broydn`
  before any warning or entropy is printed, as before.

### Tail-match status line, residual at the returned point, relabelled mean gas fraction (2026-11-10, audit review)

| hash | file | change | intended effect on results |
|---|---|---|---|
| (this commit) | bfindm.f | after `broydn`, evaluate the tail-match residual once more at the returned B (`funcv`) and keep \|F\|/z(f_match) in `COMMON /brres/`; new `function rtail()` returns it (implicitly real, written without a `return` line so the pipelines' single `\treturn\n\tend` anchor of `bfindm.f` stays unique) | none (extra evaluation; x, B, A, fg unchanged) |
| (same) | main.f | loop 51: one stdout line per species, `TAILMATCH species <j> <El> Bg_fs-2 <B> residual_rel <r> maxits <0\|1>`; the existing `WARNING_TAILMATCH_NO_ROOT` line is also written to `vacfout` | print only |
| (same) | main.f | entropy-table header `fgasmean` -> `fgas_unwtd_mean` (both prints); comment: it is the unweighted species mean, used only in two diagnostic columns | header text only |
| (same) | lammps_adapter/run_fortran_handoff.py | `run_report.json` gains `tailmatch` (per species: `memory_function` / `lorentzian_limit_fallback` / `not_reached`, residual, B) and `fallback_species`; the CLI repeats a warning | receipt fields only; `accepted` unchanged |

Why: Broyden's convergence label can be stale (`lnsrch` resets x to the previous iterate when the last step is below
TOLX x max(\|x\|,1) and leaves the residual of the discarded trial point in `fvec`), and a Lorentzian-limit species (MAXITS) was
labelled nowhere in the stock outputs. Measured over 5512 stored tail matches (He-MgSiO3 leaves, Lennard-Jones 4 sigma runs):
3903 of 3933 TOLF exits return a B whose residual is above TOLF, yet every non-MAXITS exit is within 1.5e-7 fs^-2 of a root and
moving B to the root changes the quoted totals by <= 4e-6 k_B/atom; every MAXITS exit has no root. Record:
`vacf_audit_review_20261110/`. The solution path is deliberately unchanged (the
`if(check) f=fmin(x)` fix above changes it).

Verification: the four reference-fluid fixtures, built from a031b62 and from this tree, stock and with pauses turned into prints:
`vdos.txt`, `vgas.txt`, `damp.txt`, `fort.124/125/127` byte-identical, `vacfout` and stdout identical after removing the new lines
and mapping the header back; entropy rows identical (`.../VACF_audit_review_20261110/pass2/identity/identity.json`). Adapter
tests: 31/31 (30 existing + 1 for the receipt status). Anchors used by `run_cases.patch_caller` / `patch_broydn` / `patch_driver` /
`scan_core.patch_species` are unchanged.

### `run_lammps_2pt.py` and `P1_MLMD` (2026-12-07)

No core source and none of the three scripts changed. Tests were run from `lammps_adapter/` with
`python -B`, Python 3.11 with NumPy 2.4, and GNU Fortran 8.5.0.

- Before the change: `test_lammps_vacf.py` 12/12, `test_build_fortran_handoff.py` 4/4,
  `test_run_fortran_handoff.py` 5/5, `test_core_reference_fluids.py` 10/10.
- After the change: the same 31/31, and `test_run_lammps_2pt.py` 11/11.
- The two end-to-end runs use a synthetic dump of two elements (6 atoms, 400 frames, real units).
  Fluid route: the tail match has no root and the stock core stops at the legacy pause, exit status 2
  both ways. Solid branch: accepted, exit status 0 both ways. In both, every file the three steps write,
  the compiled core included, is byte-identical between the script and the three commands run by hand.

### Documents and the fixture script (2026-12-10)

No core source and none of the three step scripts changed. The five test files pass from `lammps_adapter/` with `python -B` (42 tests, Python 3.11 with NumPy 2.4, GNU Fortran 8.5.0).
`tests/fixtures/make_reference_fluid_fixtures.py --source-root <root>` regenerates the four fixtures byte-identical to the tracked ones.

### Floating-point flags in the acceptance rule (2026-12-10)

Only `lammps_adapter/run_fortran_handoff.py` and its test file changed. No core source and none of the other scripts changed.
Tests were run from `lammps_adapter/` with `python -B` (Python 3.11 with NumPy 2.4, GNU Fortran 8.5.0).

- Before the change: `test_lammps_vacf.py` 12/12, `test_build_fortran_handoff.py` 4/4, `test_run_fortran_handoff.py` 5/5,
  `test_run_lammps_2pt.py` 11/11, `test_core_reference_fluids.py` 10/10 (42 tests).
- After the change: the same, with `test_run_fortran_handoff.py` 12/12 (49 tests). The 7 new tests were also run against the
  previous runner and fail there. They cover: no note (accepted, no notes), an underflow and denormal note (accepted, exit
  status 0, soft notes filled, `failed_checks` empty), the classification of each flag written out in the test, an invalid
  flag beside a soft flag (not accepted, exit status 2, the stop line names the flag and not the soft one), a note without
  readable names (hard), a nonfinite VDOS table (the stop line names it), and one test for each remaining hard check and for
  the solid branch needing no gas VDOS table.
- Real data, step 3 only: two earlier builds of the LAMMPS route were rebuilt from their stored `core_handoff.txt` with
  `build_fortran_handoff.py --damping-fs 500` and run with the new runner (a build runs once, so each needs a fresh folder).
  The MgSiO3 build (3 species) prints `Note: The following floating-point exceptions are signalling: IEEE_UNDERFLOW_FLAG
  IEEE_DENORMAL`. It is now accepted with exit status 0, `floating_point_flags` is `["IEEE_DENORMAL", "IEEE_UNDERFLOW_FLAG"]`,
  `failed_checks` is empty and two soft-check lines are printed. It was refused before. The pure-He build (8000 K, 10 GPa) prints
  no note, is accepted with exit status 0, and its report has empty flags and notes.
  In both, `vacfout`, `vdos.txt`, `vgas.txt`, `damp.txt` and `fort.124`, `fort.125`, `fort.127` are byte-identical to the
  files of the existing builds. The entropy rows are therefore equal (total 11.15429 and 12.59607 k_B/atom). The recorded
  source hashes in `dependency_report.json` are unchanged. Record: `VACF_acceptance_rule_check_20261210/`.
- Benchmark note (2026-12-10): at the current head, `main.f` run on `BENCHMARK/XDATCAR` ends with no floating-point
  note, because the INVALID events of the earlier builds (see "Verification (2026-10-25)") came from the old
  four-moment fit, which the `bfind4` change of 2026-10-25 replaced. Record: `VACF_invalid_flag_trace_20261210/`.
- Not tested: a real run whose note names a hard flag with otherwise complete output (the hard-flag path is covered by
  mocked runs only), other gfortran versions (the note format was read from one runtime), and a note that names flags on
  more than one line.
