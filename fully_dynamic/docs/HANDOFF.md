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

## 0. State on 2026-12-25 (read this first; sections 3 and 4 are older)

The one table of what is validated, failed or untested is `fd_2d_validation_matrix.md`; its section "Assessment of the night 2026-12-24/25" has the numbers behind each line here. Practices: `fd_2d_best_practices.md`. Cascadia:
`cascadia_2d_qd_fd.md`, section 7.

- Holds, against exact or independent solutions: friction with elastodynamics (exact linear response, second order; `benchmarks/fd_exact`), critical length with free surface and dip (theory, quasi-static), half-plane stresses with the
  head wave (exact integral), single ruptures (SCEC problems), one event on the 30 degree fault from a given state (sem2dpack, also where it stops).
- Mean cycle of BP3 30 degrees: 93.4 yr at 50 m, FD/QD 1.23 to 1.24. Sequences of single events do not converge the same way: event 2 stops early (25 m with 0.50 and 0.52, and 50 m with -fd_cfl 0.48 or 0.52) or breaks the surface (100 and 50 m with the
  default 0.50, wrong).
- Cascadia, evolving normal stress, FD/QD in recurrence and slip: PD13 1.49 / 1.54, PD07 1.09 / 1.21, PD06 1.07 / 1.18 (500 m, several time steps; 250 m, one run each: PD13 1.48 / 1.51, PD07 1.09 / 1.23, PD06 first four events only).
- In-plane default of -fd_cfl is 0.52 since 2026-12-25 (before 0.50); suite 83 of 83.
- At 50 m the nucleation of BP3 events between ruptures (QD) is not converged, at 25 m it is (90 degrees event 3; matrix, point 10). At 30 degrees event 3 is at 368 or 390 yr at 25 m with -fd_cfl 0.50 or 0.52: single events from the second on are not converged there. Means are (50 m).
- Not independently checked: a full FD cycle on a dipping fault as a whole (each link is: BP3-QD between events, ruptures of events 2 to 4 at 60 degrees and the stress they leave against sem2dpack; matrix, point 12), phases with elements at the normal-stress floor, slip law beyond the linear response, 3-D at steps other than 0.5; and the audit
  items at the end of the matrix. sem2dpack slips 1.1 to 1.5 percent more than ours at 12.6 km in state A at 50 m, cause not found.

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
| straight fault, QD-FD contrast | Thomas et al. (2014, JGR 119, 1986-2004), standard rate and state | at 36 GPa (30 stated; 36 follows from their own stress curve before event 1, misfit 0.002 to 0.003 MPa) QD and FD agree in the first events and, within the scatter between runs, in event rate and drop (FD large events one per 156 +- 20 yr, theirs 136; drop 2.13 +- 0.18, theirs 1.95 MPa). "Theirs 122 yr" of 2026-12-22 was a tracing error of ours. Patch crossing: 53 percent at 36 GPa in rsf_solve and 50 in the spectral code; the 41 percent of their Figure 8b is an older run, by its first two ruptures at 30 GPa, where we get 39 to 45. See fd_2d_validation.md, reassessment of 2026-12-23 |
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
| dipping single faults, 60 and 30 degrees, one and two faults (step 4) | sem2dpack, two-sided skewed mesh, kv 0.2 | defaults, 100 m: 0.2 to 0.5 percent (30 degrees normal 1.2); two faults 0.3 to 1.8 percent (fd_2d_validation.md, top) |
| dipping BP3 cycles | same code at -fd_tol 1e-6 | event 1 within 0.2 percent, event 2 within 0.01 yr at 30 and 60 degrees; against sem2dpack (2026-12-23, needs a delay between normal stress and strength): 60 degrees, event 1 within 0.2 percent in mean slip and 0.02 yr (ours 50 m, h0 0.1 km); event 2 not (sem2dpack's normal stress grows rough from event 1 on); 30 degrees no usable reference; ours at 100 against 50 m: event 1 within 1.0 percent, event 2 within 0.2 percent at 60 degrees, 0.9 yr and 18 percent of a 0.2 m slip at 30 |
| Thomas et al. (2014) geometry, L 26 mm, 36 GPa, 50 m (22 cells in Lambda0) | sem2dpack cycle branch, 0.5 km elements | (2026-12-25: no proof for single events, sem2dpack with 0.25 km elements has another sequence from event 2 on; statistics agree) same sequence for 1000 yr: large events within 1.6 percent in time, 0.8 / 2.3 / 14 percent in slip; small events differ by up to a factor of 3 in slip (fd_2d_validation.md) |
| Thomas et al. (2014) as published, L 8 mm, at 36 GPa (they state 30) | their figures; benchmarks/sbi_thomas2014.c, their spectral method, written independently | first two ruptures against the spectral code at 29 m: slip 0.15 percent in the first, 0.1 percent in the second at equal period (3 percent with their 480 km copies), first peak 19.06 / 19.10 m/s; statistics within scatter; 30 m and spectral runs to 2600 yr going on |
| Romanet and Ozawa (2021), curved in-plane fault, whole plane | their Figure data | FD slip within 0.8 percent at -fd_tol 1e-4 (new default there), 17 percent too large at 1e-2; QD 0.7 percent |

Changed defaults: `-fd_tol` is 1e-3 in the in-plane half plane since 2026-12-21 (1e-2 elsewhere;
`-fd_ctol` stays 1e-7). sem2dpack on skewed meshes needs Courant min(0.5, 0.5 sin(dip)) (30 degrees
at 0.5 blew up; sem_fsrup_dip.py and mk_bp3_dip_2s.py set it).

## 4. Next tasks

State of 2026-12-21, night: steps 1 to 6 of the validation plan are done (fd_2d_validation.md, top). Two errors of the in-plane
half plane were found and fixed: windows cut by -fd_tol (-fd_hp_keep, committed 45292bf) and wrong tables for elements nearer to their
mirror image than they are long (cdh_entry_split in fd_hpcdh.c; shallow faults that reach the surface). All in-plane half-plane FD
cycles from before that date have to be redone if they are used. Runs: fd_checks/validation/runs.txt (s4kv, s9 to s14).

1. (done) sem2dpack at 20 and 15 degrees, single ruptures, thrust and normal (fd_checks/validation/s15): potency within 0.2 to 1.2 percent.
   sem2dpack itself still changes by 1.3 percent from 400 to 200 m (15 degrees, 2.4 km nucleation zone).
2. An independent dipping cycle: done for event 1 at 60 degrees (fd_2d_validation.md, 2026-12-23). Event 2: ours is the same at 100 and 50 m (at the default time step only; at 30 degrees that agreement did not survive other steps, fd_2d_validation_matrix.md, assessment point 3; at 60 not tested); sem2dpack is no reference beyond event 1 (its normal stress grows rough). Open: 30 degrees
   (sem2dpack's quasi-static steps are rough in the normal stress there; published BP3-FD results would be better).
3. Close the gap between the validation and Cascadia. Done: planar faults down to 15 degrees and two parallel faults against sem2dpack, a very
   small kink against the straight fault. The Cascadia megathrust dips 3 to 25 degrees (median 9 in PD06 and PD07, 25 in PD13), is
   curved, and interacts with splays: dips below 15 degrees, real curvature and non-parallel splays are not checked independently.
   The items below are the original list (a to c done, as described in fd_2d_validation.md):
   a. Shallow dip: single rupture at 15 degrees against sem2dpack (Courant 0.25 sin(dip), strongly skewed
      elements; try it at 200 m first), and the tables at 5 to 15 degrees by Cagniard-de Hoop against
      DWN (test_fd_hpdwn_batch, dip argument), two different methods for the reflected waves.
   b. Two faults: two parallel dipping faults fit in the skewed mesh of sem_fsrup_dip.py (a second
      split mesh line); this tests the cross-fault half-plane tables. fd_dynamic needs a second segment
      in fsrup.
   c. Curved fault: one planar fault cut into two segments with a very small kink must reproduce the
      unbroken one (as done in 3-D).
4. Cascadia (cascadia_2d_qd_fd.md, section 5): PD13 at 250 m, evolving normal stress, 59 percent longer recurrence and 64 percent more slip per event with inertia (fixed 29 and 39); PD06 and PD07 at 500 m
   3 to 16 and 15 to 19 percent. No trend with b - a or sigma. The evolving-stress FD numbers are provisional: the normal-stress floor was missing in the FD friction solve (section 6 there), and so was the S-P-S head wave of the reflected tables; both are in src since 2026-12-24, the runs are being redone (section 7 there; fd_2d_validation_matrix.md). Next: PD07 and PD06 fixed at 250 m (running or queued), why PD13 differs from PD06 and PD07. run_cascadia_cycles.sh writes to the
   repository root; use run_2d_cascadia.sh with an output directory.
5. The orientation study (run_orient2d.sh) with the fixed code.
6. Tail treatment for the Toeplitz builder (fd_pair_build: parallel straight pairs, whole plane and
   stepovers); reflected tail beyond -fd_hpdwn_win 1.5. Small in BP3, not quantified for stepovers.
7. (done) the test "3-D parallel planes" failed only because the script gave Open MPI options to MPICH's mpirun.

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

The windows of the cross-plane, surface and strip tables were read on 2026-12-21: S travel time, no tolerance. The full notes, with
what was learnt in 2-D, the checks to do and the order: `fd_3d_notes.md`. Long time steps (-fd_kmax3) were tried twice and are not the
way to speed (step L1).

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
