# Hand-off: fully dynamic (FD) extension of rsf_solve, verification of the 2-D implementations

Updated 2026-12-21 (evening: 2-D validation of accuracy and speed under way, sections 3.4 and 4;
plan for 3-D, section 4b), for continuing the work in Claude Code on Thor Becker's machine (walter)
or a similar multi-core Linux machine with PETSc, where the agent can run the tests itself. This
file replaces the hand-off of 2026-10-29. The 2-D validation has its own plan
(`fd_2d_validation_plan.md`), results (`fd_2d_validation.md`) and the practices drawn from it
(`fd_2d_best_practices.md`: options, resolution, how to compare cycles, cost). The complete record of every step, with numbers, is
`fd_plan.md` (the entries from 2026-12-20 evening on are at its end); user documentation in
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
in-plane results are being redone with the fixed code (section 4).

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
  ruptures (test drivers, about 5 min), rsf (rsf_solve end to end, 3 min on walter with 16 threads),
  mpi; default unit,ruptures. The half-plane table checks need `TDD_LIB` (a shared library
  built from `src/green/tdd_coeff.F`, see section 5), else they are skipped.
- Test drivers (no PETSc needed): `bin/fd_dynamic` (single ruptures with slip-weakening
  friction: `tpv205` 2-D in-plane whole plane, `hd` Harris and Day 1993 two segments, `fsrup`
  in-plane half plane), `bin/test_fd_hpdwn_batch` (half-plane tables, DWN or CdH, dip as the
  sixth argument), `bin/fd3d_test` (3-D), and others in `src/testing/rsf_solve/`.
- Benchmark and study scripts: `fully_dynamic/benchmarks/` (run_bp1_fd.sh, run_bp3.sh,
  bp3_summary.py, run_thomas2014.sh, plot_thomas2014.py, run_orient2d.sh, orient2d_summary.py,
  tpv14_stcmp.py, sem2dpack_bp3/: BP1/BP3 cycles against sem2dpack, cmp_event1.py, cmp_onset.py,
  cmp_afterslip.py, mk_bp3_dip_2s.py for dipping BP3; sem2dpack_rupture/: single ruptures,
  sem_fsrup.py vertical, sem_fsrup_dip.py dipping, cmp_fsrup.py), `fully_dynamic/subduction2d/` (Cascadia: run_2d_cascadia.sh,
  run_cascadia_cycles.sh, plot_cascadia_cycles.py, plot_cascadia_compare.py,
  make_2d_subduction.py, compare_runs_2d.py), `fully_dynamic/proto/` (Python prototypes; they
  share derivations with the C code, so agreement with them is not an independent check).

## 3. Status of the 2-D verification (2026-12-21)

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

### 3.4 2-D validation of 2026-12-21 (fd_2d_validation.md; runs in fd_checks/validation)

| what | reference | result |
|---|---|---|
| single rupture, vertical, half plane, converged reference (step 3) | sem2dpack 50 m | potency at -fd_tol 1e-3: 1.0146 / 1.0097 / 1.0056 / 1.0031 at 200 / 100 / 50 / 25 m ; every lag 1.0011 at 50 m, so most of the remaining excess at 1e-3 is still the window, not the element size; at 1e-2 a fixed 1.5 percent, hence the new default (below). The plan's criterion (potency within 0.5 percent) is met at 25 m, narrowly missed at 50 m, not at 100 m |
| the same, whole plane | sem2dpack 50 m | 1.0145 / 1.0080 / 1.0048 / 1.0032 (tol 1e-2) |
| speed, single rupture (step 2) | sem2dpack, one core | one core, equal element size: 157 against 1303 s (100 m), 1226 against 5040 s (50 m), but this is not equal accuracy: a sem2dpack element (ngll 5) has four node intervals, and its 200 m run (356 s) is already within 0.1 percent of its 100 m run. At equal accuracy one core of each costs about the same or favours sem2dpack; fd_dynamic gains from threads (32 threads 12 to 20 times one in the half plane, none in the whole plane), which sem2dpack master does not have. Cost N^3 or steeper (25 m: 674 s, 22 GB on 32 threads). Taken with the other socket loaded |
| BP1-FD to 600 yr, 100 and 50 m (step 5) | sem2dpack h0 0.2 km | intervals 105.4 / 106.2, 118.9 / 118.9, 112.9 / 112.8 yr against 104.5, 119.4, 112.8; slip per event within 1.7 percent (rsf_solve to the end of the phase, sem2dpack to the end of its dynamic phase: not the same interval) |
| BP3-FD 90 degrees, afterslip (step 6) | sem2dpack | 1 to 2 percent from 36 days to 10 yr at 17.5 to 25 km (cmp_afterslip.py) |
| BP3-FD 90 degrees to 600 yr (step 6) | sem2dpack h0 0.2 km one- and two-sided, h0 0.1 km | events 1, 2 agree; event 3 is resolution-sensitive in both codes (sem2dpack 368 yr at h0 0.2, 392 yr at h0 0.1; rsf_solve 396 / 409 yr at 100 / 50 m, at -fd_tol 1e-2, before the new default). Neither code is converged there, so this is no verification of event 3 |
| dipping single ruptures (step 4, running) | sem2dpack, two-sided skewed mesh (sem_fsrup_dip.py) | first results, sem2dpack 200 m: 60 degrees from the surface, thrust potency 0.997 to 1.001 (fd 50 m every lag / tol 1e-3), normal 0.993 (fd 100 m); 60 degrees buried 1 km 1.016 / 1.005 (fd 200 / 100 m). Control, two-sided set-up at 90 degrees (sem2dpack 100 m): 1.0035 (fd 100 m, every lag), as the one-sided 1.0033 |

Changed defaults: `-fd_tol` is 1e-3 in the in-plane half plane since 2026-12-21 (1e-2 elsewhere;
`-fd_ctol` stays 1e-7). sem2dpack on skewed meshes needs Courant min(0.5, 0.5 sin(dip)) (30 degrees
at 0.5 blew up; sem_fsrup_dip.py and mk_bp3_dip_2s.py set it).

## 4. Next tasks

Running on walter (2026-12-21 evening; fd_checks/validation/runs.txt logs every run):
- Step 4: sem2dpack dipping single ruptures (fd_checks/validation/s4: run_sem.sh, run_sem30.sh;
  thrust and normal, 60 and 30 degrees, from the surface and buried 1 km; 200 / 100 m, 50 m at 60
  degrees) and fd_dynamic fsrup for the same cases at 200 to 25 m, every lag and tol 1e-3
  (run_fd.sh). Compare with `cmp_fsrup.py --eta0 <top/sin(dip)> semdir prefix`.
- Step 7: sem2dpack BP3-FD thrust at 60 and 30 degrees, two-sided skewed mesh, h0 0.2 km, to 400 yr
  (fd_checks/sem2dpack_bp3/sem_bp3_th{60,30}_2s_h0.2, mk_bp3_dip_2s.py), against rsf_solve BP3 at
  60 and 30 degrees, 100 m, QD and FD to 600 yr with the fixed code
  (fd_checks/bp3/bp3_thrust_{60,30}_dz100_fix1221).

Then, in order:
1. Finish the step 4 and 7 comparisons; record them in fd_2d_validation.md and the best practices.
   Step 7 also needs: sem2dpack at h0 0.1 km (at 90 degrees h0 0.2 km was not enough for event 3),
   the thrust sense of mk_bp3_dip_2s.py confirmed from its output (derived, not yet tested), and the
   90-degree rsf_solve cycle repeated at the new -fd_tol 1e-3 (all 90-degree cycles used 1e-2).
2. Step 4 (fd_plan.md, end): the 0.5 to 1 percent offset of dipping faults that reach the surface was numerical
   noise in sem2dpack (Kelvin-Voigt rows too weak; kv 0.2 now); at 60 degrees both codes agree to 0.4 percent.
   The excess slip at -fd_tol 1e-3 (up to 7 percent at 30 degrees) is removed by -fd_hp_keep 1 (default since
   2026-12-21). Open: the repeated sem2dpack runs (fd_checks/validation/s4kv); BP3 cycles with the fix (all earlier
   half-plane cycles ran without it); memory of PD13 at 250 m; the reflected tail beyond its window; whether the
   sem2dpack BP3 runs at 60 and 30 degrees, which have no Kelvin-Voigt rows, are usable as a reference.
3. Close the gap between the validation and Cascadia. Steps 4 and 7 cover ONE planar fault at 60 and
   30 degrees. The Cascadia megathrust dips 3 to 25 degrees (median 9 in PD06 and PD07, 25 in PD13), is
   curved, and interacts with splays; none of that is checked independently.
   a. Shallow dip: single rupture at 15 degrees against sem2dpack (Courant 0.13, strongly skewed
      elements; try it at 200 m first), and the tables at 5 to 15 degrees by Cagniard-de Hoop against
      DWN (test_fd_hpdwn_batch, dip argument), two different methods for the reflected waves.
   b. Two faults: two parallel dipping faults fit in the skewed mesh of sem_fsrup_dip.py (a second
      split mesh line); this tests the cross-fault half-plane tables. fd_dynamic needs a second segment
      in fsrup.
   c. Curved fault: one planar fault cut into two segments with a very small kink must reproduce the
      unbroken one (as done in 3-D).
4. Cascadia QD against FD at 250 m (the 500 m results are invalid, and 500 m is also too coarse:
   h*/h down to 14.6 where 20 is wanted; 250 m gives 29, Lambda0/h 9). Start with PD13 (about 900
   elements; PD06 has 1435), with normal-stress coupling, using run_2d_cascadia.sh, which sets
   -rtol 1e-5 and -ts_rk_type 3bs (plain runs without them abort in the QD part). Measure table time and
   memory on it before starting all three sections and both variants. run_cascadia_cycles.sh writes to
   2d_<section>_<variant>_<h>m in the repository root, not to fd_checks/cascadia: change that first.
   Compare recurrence and slip over many events, and repeat one section at another element size,
   before attributing a difference of a few percent to inertia (the size of the old QD-FD
   differences, and of the remaining numerical ones).
5. The orientation study (run_orient2d.sh) with the fixed code.
6. Tail treatment for the Toeplitz builder (fd_pair_build: parallel straight pairs, whole plane and
   stepovers); reflected tail beyond -fd_hpdwn_win 1.5. Small in BP3, not quantified for stepovers.
7. Pre-existing test failure: rsf tier "3-D parallel planes" (e2e/test_fd3d_pair.sh, 1 and 3 MPI ranks
   differ).

Done since 2026-12-20: BP3 deficit at 12.5 km (a measurement artefact), afterslip (agrees), BP3
event 3 (resolution-sensitive in both codes), steps 1, 3 and 5 of the validation plan; step 2 with
OpenMP threads instead of MPI ranks and without the cost-against-accuracy figure.

Rules for comparisons (Thor's standing request): list the definitions on both sides (units,
moment convention, time windows, spatial domain, thresholds) and make them identical or say so;
match one to one and look at the largest outliers individually; say whether each difference
exceeds the expected numerical noise and whether processing could cause it; end with what was
and was not checked.

## 4b. Plan for 3-D (after the 2-D validation and the Cascadia comparison)

Already there (fd_plan.md): the 3-D marcher with several planes, dipping faults and a free surface
(mirror images, virtual surface, strips); MPI for tables, history and solves; the hand-over in
rsf_solve. Checked: BP5-FD first event at 1 km against Lambert (BICyclE); quasi-2-D limit of a buried
30-degree thrust against the 2-D prototype, slip to 0.3 to 0.6 percent (step B6), and fd3d_test q2d;
TPV101 (250 m, second order: final slip within 1.8 to 4 percent, arrivals 0.5 to 0.9 s late); TPV10 (500
m: surface slip 3.14 against 3.07 m); TPV14 (main fault converging, branch not). Open: faults that
reach the surface (step B5, convergence at the trace), the TPV14 branch, cycle speed.

The window error of 2-D is not expected in the 3-D fault tables: their window is the S travel time
across the plane (fd3d_tab_create), without a tolerance, and 3-D increments vanish after the S wave.
Not checked: the windows of the dense surface and cross-plane tables.

1. Read the window choice of the dense surface and cross-plane tables (fd3d_layer, fd3d_multi) and
   run one dipping case with a longer window. (-fd3d_dp 0 is not this check: it only switches the
   compression off, within the same window.)
2. The 3-D parallel planes MPI test (results differ between 1 and 3 ranks): fix before relying on
   runs with several planes.
3. Quasi-2-D limit for a dipping fault that breaks the surface, against fd_dynamic fsrup once step 4 of
   the 2-D validation is done; the 2-D code is then an independently checked reference for the trace.
4. Convergence of TPV10 and TPV101 to 250 m and below. Estimate memory first: TPV14 at 250 m took 66 GB
   of cross-table lags (157 GB uncompressed), and halving the element size multiplies such tables by
   about 32, which does not fit walter's 1 TB; planar Toeplitz cases are far cheaper.
5. The TPV14 branch junction (gap rule, first cross lag) at 250 m.
6. Cycle speed: steps of several substeps exist (-fd_kmax3 1) but are experimental and refused on
   several ranks; make them work with MPI, then the coarse history of the 2-D path.
7. BP5-FD beyond the first event, at two element sizes, against published FD sequence results.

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
sem2dpack_rupture/ (single-rupture comparison), tpv14/, tests/ (run_tests.sh and the e2e
scripts, formerly tmp_* in the root), and validation/ (the 2-D validation of 2026-12-21: s1 to s7,
runs.txt). fd_checks/README.md lists them, with the BP3 runs.

walter is shared: keep about 12 cores free (Thor's own jobs take up to 12 more), count every
job's threads, and do not pin OpenMP threads (OMP_PROC_BIND, taskset) while others run; at most
10 to 16 OpenMP threads per job.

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
- Table builds already run on MPI in 2-D (dense pairs, by receiver rows; fd_plan.md M8) and 3-D (S2,
  H7); OpenMP is an alternative in 2-D. For Cascadia use MPI with one thread per rank.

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
