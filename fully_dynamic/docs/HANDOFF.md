# Hand-off: fully dynamic (FD) extension of rsf_solve, verification of the 2-D implementations

Updated 2026-12-20 (evening: in-plane FD error fixed, section 3.2), for continuing the work in Claude Code on Thor Becker's machine (walter) or a
similar multi-core Linux machine with PETSc, where the agent can run the tests itself. This file
replaces the hand-off of 2026-10-29. The complete record of every step, with numbers, is
`fd_plan.md` (newest sections near the top of the dated part); user documentation in
`../../rsf_solve_fd.md`; design notes in `fd_c_design.md`; the sandbox build recipe in
`../tools/SANDBOX.md`; the sem2dpack comparison in `../benchmarks/sem2dpack_bp3/HANDOFF_sem2dpack.md`.

## 1. Goal

The long-term goal is earthquake-cycle models with full inertia (FD) and not only the
quasi-dynamic approximation (QD, radiation damping), first in 2-D and eventually in 3-D, in
interact's `rsf_solve`: interseismic and postseismic slip are integrated quasi-statically, and
each earthquake is computed as a fully dynamic phase (boundary-integral time stepping with
precomputed space-time kernel tables) that hands back to the QD integrator when slip rates have
dropped. The science aims that drive it: rupture jump probabilities across stepovers and
between faults; and, as the intermediate step now, 2-D QD against FD earthquake cycles on
Cascadia sections (megathrust and splay faults; test_twod/cascadia: PD13 with 4 splays, PD06
and PD07 with 10 each) to see how much inertia changes event size, recurrence and splay
activation.

Before the Cascadia comparisons can be interpreted, every 2-D FD implementation has to be
verified against independent results. The Cascadia runs showed very small QD-FD differences,
which made us check the in-plane FD; the check found a real problem, now fixed (section 3.2). The
next task is to redo the in-plane results with the fixed code (section 4).

## 2. Where things are

- C code: `src/rsf_solve/fd_*.c` (2-D marcher `fd_march.c`, kernels `fd_kernels.c`
  and `fd_series_coeffs.c`, tables `fd_tables.c`, half-plane reflected waves `fd_hpcdh.c`
  (Cagniard-de Hoop, default) and `fd_hpdwn.c` (discrete wavenumbers), FFT, band solves, options
  `fd_opts.c`), `src/rsf_solve/fd3d.c` (3-D), `src/rsf_solve/rsf_fd.c` (hand-over with the QD
  integrator, set-up from interact's geometry, the 2-D and 3-D phase loops); headers
  `src/includes/fd*.h`. Inactive without `-fd_mode 1`.
- Geometry conventions: in 2-D a segment with dip 90 is plane strain (in-plane, mode II), dip
  -90 antiplane (mode III). `-full_space 1` gives a whole space (plane), otherwise a half space
  with the free surface at y = 0 (antiplane: exact image; in-plane: exact half-plane kernels,
  reflected waves from fd_hpcdh/fd_hpdwn).
- Tests: `src/testing/rsf_solve/run_tests.sh [tiers]`, tiers unit (C modules, about 1 min),
  ruptures (test drivers, about 5 min), rsf (rsf_solve end to end, about 30 min on one core),
  mpi; default unit,ruptures. The half-plane table checks need `TDD_LIB` (a shared library
  built from `src/green/tdd_coeff.F`, see section 5), else they are skipped.
- Test drivers (no PETSc needed): `bin/fd_dynamic` (single ruptures with slip-weakening
  friction: `tpv205` 2-D in-plane whole plane, `hd` Harris and Day 1993 two segments, `fsrup`
  in-plane half plane), `bin/test_fd_hpdwn_batch` (half-plane tables, DWN or CdH, dip as the
  sixth argument), `bin/fd3d_test` (3-D), and others in `src/testing/rsf_solve/`.
- Benchmark and study scripts: `fully_dynamic/benchmarks/` (run_bp1_fd.sh, run_bp3.sh,
  bp3_summary.py, run_thomas2014.sh, plot_thomas2014.py, run_orient2d.sh, orient2d_summary.py,
  tpv14_stcmp.py, sem2dpack_bp3/), `fully_dynamic/subduction2d/` (Cascadia: run_2d_cascadia.sh,
  run_cascadia_cycles.sh, plot_cascadia_cycles.py, plot_cascadia_compare.py,
  make_2d_subduction.py, compare_runs_2d.py), `fully_dynamic/proto/` (Python prototypes; they
  share derivations with the C code, so agreement with them is not an independent check).

## 3. Status of the 2-D verification (2026-12-20)

### 3.1 Verified

| what | reference | result |
|---|---|---|
| antiplane FD cycles (BP1-FD) | SEAS community (Erickson et al. 2023, BSSA 113, 499-523), sem2dpack | events at 196.37, 302.57 yr (rsf_solve, 50 m) against sem2dpack 195.88, 300.39 yr; QD/FD recurrence 77.7 / 112.6 yr (community about 78 / 120) |
| antiplane FD first-event slip | sem2dpack (independent spectral-element code) | slip at 0, 5, 10, 12.5, 15 km down dip within 0.4 to 4.5 percent; mean 1.5650 against 1.5656 m |
| antiplane QD-FD contrast | Thomas et al. (2014, JGR 119, 1986-2004), standard rate and state | FD/QD stress-drop ratio 1.37 (theirs 1.27); peak slip rates 15-26 m/s FD against 2-3 m/s QD (theirs about 25 / 3); FD fewer events, lower prestress, more ruptures through the VS patch, as theirs |
| in-plane QD with normal-stress coupling (BP3-QD) | SEAS community, HBI station data | 30 thrust 64.65 / 86.53 yr (HBI 64.68 / 86.58); 60 thrust 4-cycle 63.2, 87.1, 90.8, 97.5 (paper about 60, 87, 90, 95); 60 normal 95.03 yr; 90 degrees 89.94 yr |
| 3-D TPV14 main fault | SCEC | converging with resolution (250 m: 4.94 s and 4.47 m against 4.72 s and 4.69 m); the branch does not (open, section 6) |

### 3.2 The in-plane FD error: found and fixed (2026-12-20)

BP3-FD at 90 degrees had 27 to 35 percent too little slip against sem2dpack. Cause: the per-entry
window of the dense in-plane tables (fd_pair_build_poly, which builds every half-plane pair), cut
where the increments fall below -fd_tol times the entry's whole-plane static envelope:

1. For deep element pairs of a fault normal to the surface, the reflected part is (r / r_image)^2
   smaller than that envelope, so the window ended before the reflected arrival. Fixed
   unconditionally: the reflected part is judged against its own (image-distance) envelope (hp_env,
   hp_last), the direct lags are computed as far, compression uses the smaller envelope.
2. The dropped tail of the 2-D increments (algebraic decay) acts as a damping during the long slow
   part of a phase. New option -fd_tail (default 1): the sum of the dropped lags, to infinity via the
   large-time series, is added to the last kept lag.

Checks (definitions in the scripts; full record in fd_plan.md, 2026-12-20):

| what | reference | result |
|---|---|---|
| TPV205-2D, whole plane, C 50 m | Dunham MDSBI 6.25 m (ref/) | arrivals +7 to +25 ms, final slip within 0.7 percent |
| single rupture, vertical fault from the surface, 100 m, every lag | sem2dpack master, 200 m elements | potency 1.004, slip within 0.6 percent (whole plane 1.009 at 50 m) |
| the same at -fd_tol 1e-2 | same | before 0.29; reflected fix only 0.876; with -fd_tail 1.018 |
| BP3-FD 90 degrees, 100 m, first event | sem2dpack h0 0.2 km | slip at 0 to 15 km within 1.2 to 3.8 percent (before the fix 27 to 35 percent low); peak 12.9 m/s (sem2dpack 16.9) |
| BP3-FD 90 degrees, 100 m, time between events 1 and 2 | sem2dpack 91.48 / 91.85 yr | 91.67 yr (before 99.95) |
| BP3-FD 90 degrees, 50 m (fd_checks/bp3/bp3_thrust_90_dz50_tail) | sem2dpack h0 0.2 km | slip at 0 to 15 km within 0.7 to 1.4 percent, 1 percent at the hypocentre (12.5 km) (slip over the same interval as sem2dpack's, from its last fault record before onset; see the entry of 2026-12-20 in fd_plan.md on the 12.5 km deficit, which was a measurement artefact); mean 1.5173 m (100 m 1.5088); peak 15.0 m/s; events 1 and 2 91.70 yr apart |

The cycle path itself (coarse history, step factor, normal-stress coupling) was ruled out: those
settings left BP3's first event unchanged to 4 digits. In a whole plane (Toeplitz tables, no tail
treatment) the window tolerance changes BP3's first event by 1e-4 and the second by 3 percent.

### 3.3 Fixed earlier

- NaN entries in the CdH reflected-wave tables of vertical (and near-vertical) segments
  (fd_hpcdh.c, `CDH_PIECE_TOL`); runaway guard `-fd_vmax_abort` (1e3 m/s).
- BP3 needs the normal-stress coupling (-calc_sigma_dot 1, BP3 eq. 15); run_bp3.sh couples it.

## 4. Next tasks

1. Redo the in-plane half-plane results computed before 2026-12-20: Cascadia QD-FD comparison
   (run_cascadia_cycles.sh, plot_cascadia_compare.py; at 250 m), BP3-FD at 30 and 60 degrees, the
   orientation study (run_orient2d.sh). The earlier conclusion that QD and FD differ little on the
   Cascadia sections came from the faulty tables.
2. BP3-FD 90 degrees against sem2dpack over several cycles (run_fd_checks.sh, with the new runs;
   50 m to 300 yr done, see the table above). Afterslip below 16 km agrees (1 to 2 percent at 17.5,
   20, 25 km from 36 days to 10 yr, cmp_afterslip.py; the earlier "36 days" was sem2dpack's record
   spacing). Runs to 600 yr started 2026-12-21 (fd_checks/validation/s5).
2b. BP3-FD 90 degrees, event 3: sem2dpack h0 0.2 km puts it at 368 yr after a slow transient, but
   h0 0.1 km at 391.6 yr without it, as rsf_solve 100 m (393 to 396 yr); event 3 timing is
   resolution-sensitive in both codes (rsf_solve 50 m 409 yr; fd_plan.md, 2026-12-21).
   Since 2026-12-21 -fd_tol defaults to 1e-3 in the in-plane half plane.
3. Tail treatment for the Toeplitz builder (fd_pair_build: parallel straight pairs, whole plane
   and stepovers); small effect in BP3 whole plane, not yet quantified for stepover sequences.
4. Reflected tail beyond the reflected window (-fd_hpdwn_win 1.5) is still dropped; check with 3.
5. Dipping faults against sem2dpack (two-sided, unstructured mesh) for an independent check of
   non-vertical half-plane tables.
6. Pre-existing test failure (also at commit 29d7617): rsf tier "3-D parallel planes"
   (e2e/test_fd3d_pair.sh) reports 1 and 3 MPI ranks differing.

Rules for comparisons (Thor's standing request): list the definitions on both sides (units,
moment convention, time windows, spatial domain, thresholds) and make them identical or say so;
match one to one and look at the largest outliers individually; say whether each difference
exceeds the expected numerical noise and whether processing could cause it; end with what was
and was not checked.

## 5. Build and run

    export PETSC_DIR=... PETSC_ARCH=...          (walter: PETSc 3.25 with Fortran bindings)
    make bin/rsf_solve rsf_testing
    gfortran -O2 -shared -fPIC -cpp -DUSE_DOUBLE_PRECISION -Isrc/includes \
        src/green/tdd_coeff.F -o /tmp/tdd/libtdd.so
    TDD_LIB=/tmp/tdd/libtdd.so src/testing/rsf_solve/run_tests.sh unit,ruptures

sem2dpack (cycle branch, details in `../benchmarks/sem2dpack_bp3/HANDOFF_sem2dpack.md`):

    git clone https://github.com/jpampuero/sem2dpack.git && cd sem2dpack
    git checkout -b cyc origin/cycle_TP_ndof2
    git apply <interact>/fully_dynamic/benchmarks/sem2dpack_bp3/sem2dpack_petsc_ge322.patch
    cp <interact>/fully_dynamic/benchmarks/sem2dpack_bp3/Makefile.sem2dpack SRC/
    cd SRC && make -f Makefile.sem2dpack PETSC=<PETSc prefix>

For single dynamic ruptures use the master branch (no PETSc; the cycle branch builds a PETSc
matrix even in dynamic runs, which overflows at 100 m): on walter in ~/progs/src/sem2dpack_master
(a worktree of the same clone), built with
`make F90=gfortran OPT="-O3 -fopenmp" EXEC=$PWD/sem2dsolve`; inputs and comparison in
`fully_dynamic/benchmarks/sem2dpack_rupture/` (README there).

The comparison script of the last runs, which reuses results already present:
`fully_dynamic/benchmarks/sem2dpack_bp3/run_fd_checks.sh [sem2dpack binary] [threads]`
(output fd_checks/sem2dpack_bp3/summary.txt; on walter the results of 2026-12-20 are there).

Run directories (2026-12-20): all FD check runs and the test scratch directories are under
fd_checks/ in the repository root (not under git): bp3/, orient2d/, thomas2014/ (written by
run_bp3.sh, run_orient2d.sh, run_thomas2014.sh), sem2dpack_bp3/ (run_fd_checks.sh),
sem2dpack_rupture/ (single-rupture comparison), tpv14/, and tests/ (run_tests.sh and the e2e
scripts, formerly tmp_* in the root). fd_checks/README.md lists them, with the BP3 runs.

Runs that take long: tables of in-plane half-plane cases scale with N^2 times the window
(800 elements of 50 m: 3.5 GB of lag data since the window fix of 2026-12-20, 2 GB before;
phase 1 of BP3 at 90 degrees took 560 s of wall time on walter before the fix); the DWN reflected tables at 50 m did not finish in days. Table builds use OpenMP threads (OMP_NUM_THREADS); the
history products in a phase can use MPI (`mpirun`).

## 6. Other open items

- Cascadia QD-FD comparison (run_cascadia_cycles.sh, plot_cascadia_compare.py): results at 500
  m exist (FD events 2 to 4 percent earlier, 1 to 4 percent smaller; splays slip only in the
  first event, mostly backwards); invalid (faulty half-plane tables), to be redone at 250 m.
- Orientation study (run_orient2d.sh: strike-slip antiplane against thrusts of dip 90, 60, 45,
  30; map-view strike-slip at 30, 45, 60 degrees to the compression): smoke-tested only.
- TPV14/15 (3-D): the branch slips 1.6 m against SCEC 0.62 m at both 500 and 250 m; the
  junction treatment.
- 3-D FD cycles: the 3-D marcher exists (fd3d.c, several planes, surface strips, MPI); cycles
  are slow (fixed fine steps) and are the next stage after 2-D is verified.
- MPI instead of OpenMP for the table builds (Thor prefers MPI).

## 7. Conventions and Thor's preferences

- Changes are delivered as a patch against the current GitHub master (thwbecker/interact)
  that applies with `git apply --index` on a clean clone; in Claude Code on his machine, commits
  on a branch or a patch file, as he prefers (ask).
- C style: variables declared at the beginning of each routine, one statement per line, loops on
  separate indented lines, long routines split into helpers.
- No settings through environment variables; options (`-fd_*`), set in fd_opts.c, documented in
  rsf_solve_fd.md.
- MPI preferred over OpenMP.
- Concise answers, no guesses stated as facts, numbers flagged when uncertain; comparisons as
  at the end of section 4.
- Normal stress: interact's In is compression positive, the tables' tn tension positive.
- Results at round-off level change with compiler and flags; `-ffp-contract=off` makes builds
  reproduce each other.

## 8. Earlier conventions that still apply (from the hand-off of 2026-10-29)

- 3-D element order `i*nz + j` (i along strike, j down dip); `-fd_stations` takes these indices.
- 3-D surface cells: cS dt/hs must stay away from 0.85 to 1.05; traces and fault ends on cell
  boundaries.
- Dense lag tables are partitioned and compressed; changes must keep the per-entry verification
  (`-fd3d_dp 0` gives the unpartitioned reference).
- MPI: receiver rows computed whole on their owner and gathered, so results do not depend on the
  number of ranks (the mpi tier checks 1, 2, 4 ranks).
