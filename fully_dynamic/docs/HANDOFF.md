# Hand-off: fully dynamic (FD) extension of rsf_solve, verification of the 2-D implementations

Updated 2026-12-20, for continuing the work in Claude Code on Thor Becker's machine (walter) or a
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
verified against independent results. That is the current task (section 4). It was prompted by
the Cascadia runs showing very small QD-FD differences, which made us check the in-plane FD,
and the check found a real problem (section 3).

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

### 3.2 The open problem: in-plane FD events too small

BP3-FD at 90 degrees (vertical in-plane fault, free surface, same friction and loading as BP1),
first event, slip from the record before onset, at fixed depths:

| depth | 0 km | 5 km | 10 km | 12.5 km | 15 km |
|---|---|---|---|---|---|
| rsf_solve FD, 50 m | 2.773 | 2.890 | 2.898 | 2.270 | 1.705 m |
| sem2dpack, h0 0.2 km (one- and two-sided identical) | 3.992 | 4.002 | 3.848 | 3.291 | 2.401 m |

- rsf_solve is 27 to 31 percent lower at every depth, at 100 m and 50 m (its slip changed by 6
  percent between them) and against sem2dpack at 0.4 and 0.2 km (no change). Mean slip over 0
  to 40 km: 1.092 m (rsf_solve 50 m) against 1.526 m (sem2dpack, end of its dynamic phase).
- First-event moments, log10 M0' (M0' = 3.2038e10 Pa times slip summed over 0 to 40 km):
  rsf_solve QD in-plane 15.036, antiplane QD later events about 15.08, so QD events are about
  the same size in both modes; sem2dpack FD in-plane and antiplane also about the same (1.53 and
  1.57 m); rsf_solve FD antiplane equals sem2dpack; only rsf_solve FD in-plane is low (FD/QD
  moment ratio 1.29, against 1.47 antiplane and about 1.8 for sem2dpack in-plane).
- Conclusion so far: the in-plane fully dynamic stress transfer in rsf_solve is too weak. Not
  yet known which part: the direct (whole-plane) in-plane kernels and tables
  (`fd_I_inplane`, `fd_seg_ramp_inplane`, `fd_series_inplane` in fd_kernels.c, the series
  coefficients, the table compression in fd_tables.c), the reflected-wave tables (CdH and DWN
  agree with each other, but both are ours), the instantaneous term (eta = mu/(2 cs), the same
  for both modes, fd_march.c), the coarse history or the hand-over.
- Long-term behaviour is not the issue: in-plane FD recurrence at 90 degrees is only a few
  percent longer than QD in both codes (rsf_solve FD 3-cycle mean 91.1 yr at 100 m, sem2dpack 93.3
  yr at h0 0.2 km, QD 89.9 yr); the large antiplane QD-FD contrast is not seen in-plane in
  either code. So the small Cascadia QD-FD differences may be partly physical, but the event
  sizes cannot be trusted until 3.2 is fixed.
- Why earlier checks missed it: the in-plane checks compared our methods with each other (CdH
  against DWN, C against the Python prototype, static gates), or were single events without an
  independent reference (TPV205-2D only against the prototype; Harris and Day 1993 fault 1
  ends 0.34 s earlier than theirs, never resolved).

### 3.3 Fixed in the last days

- NaN entries in the CdH reflected-wave tables of vertical (and near-vertical) segments:
  zero-width quadrature pieces where two breakpoints coincide to rounding (fd_hpcdh.c,
  `CDH_PIECE_TOL`); this made BP3 at 90 degrees and 50 m blow up (slip rates to 1e21 m/s) and
  changed 100 m results only at the 1e-3 level. A runaway guard stops a 2-D phase when a slip
  rate is non-finite or above `-fd_vmax_abort` (1e3 m/s). Test: "Cagniard-de Hoop tables of
  vertical segments finite" in run_tests.sh.
- The reflected-wave window (-fd_hpdwn_win 3, 6) changes nothing (the tables are static within
  the compression tolerance after 23 s): not the cause of 3.2.
- BP3 needs the normal-stress coupling (-calc_sigma_dot 1, BP3 eq. 15); run_bp3.sh couples it
  by default.
- All -Wall warnings of the build removed (2026-12-20).

## 4. Current task: find the in-plane FD error

Plan, in order; each step is a single dynamic rupture (seconds to minutes), not a cycle.

1. Whole plane, in-plane, slip weakening, against sem2dpack. TPV205-2D (`bin/fd_dynamic tpv205
   [dx] [tend]`: 30 km fault, mu_s 0.677, mu_d 0.525, d0 0.4 m, sigma 120 MPa, tau0 70 MPa,
   nucleation 81.6 MPa for |x| < 1.5 km, 78 and 62 MPa patches; stations at -4.5, -7.5, +12 km)
   set up in sem2dpack (two-sided fault, slip-weakening friction, absorbing boundaries; take
   the input syntax from sem2dpack's documentation and its dynamic-rupture examples on the
   master branch; not looked up yet). Compare rupture time, slip rate and final slip at the
   stations and along the fault. If rsf_solve is low here, the direct in-plane part is wrong.
   fd_dynamic's header calls the case SCEC's TPV205-2D; whether SCEC reference results for
   it can be downloaded was not checked.
2. The same in the antiplane mode (fd_dynamic may need a mode switch for tpv205; the kernels
   exist: fd_I_antiplane etc.): should agree (BP1 agrees), a control for the set-up.
3. In-plane half plane: `fd_dynamic fsrup sense 1 [Lf] [hf] [top] [T] [dip]` (dip 90 and 30)
   against sem2dpack with a free surface; if 1 agrees and 3 does not, the reflected part.
4. If the single ruptures agree, the difference is in the cycle path: rsf_fd.c's 2-D phase
   (coarse history `-fd_kmax`, step factor `-fd_xi`, hand-over at `-fd_vsw` / `-fd_vback`), or the
   initial state at the switch. Then compare BP3-FD 90 degrees phase 1 slip-rate histories at
   stations (rsf_solve `fd_phase_1_st*.dat`, columns t since phase start, slip, slip rate, shear
   stress, max slip rate, substeps) with sem2dpack's fault output.
5. Diagnostics that may help: the instantaneous term, the first lags of the in-plane self table
   against the analytic early-time response of a uniformly slipping segment (stress drop rate
   mu/(2 cs) times slip rate at t = 0+), the table's approach to the static value
   (`fd_static_inplane`), and an energy balance.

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

For single dynamic ruptures the master branch of sem2dpack may be simpler to build (whether it
needs PETSc was not checked; it has no earthquake cycles but is the version documented for
dynamic rupture); not tried.

The comparison script of the last runs, which reuses results already present:
`fully_dynamic/benchmarks/sem2dpack_bp3/run_fd_checks.sh [sem2dpack binary] [threads]`
(output fd_checks/summary.txt; on walter the results of 2026-12-20 are there).

Runs that take long: tables of in-plane half-plane cases scale with N^2 times the window
(800 elements of 50 m: 2 GB of lag data; phase 1 of BP3 at 90 degrees took 560 s of wall time
on walter); the DWN reflected tables at 50 m did not finish in days. Table builds use OpenMP threads (OMP_NUM_THREADS); the
history products in a phase can use MPI (`mpirun`).

## 6. Other open items (after section 4)

- Cascadia QD-FD comparison (run_cascadia_cycles.sh, plot_cascadia_compare.py): results at 500
  m exist (FD events 2 to 4 percent earlier, 1 to 4 percent smaller; splays slip only in the
  first event, mostly backwards); to be redone once in-plane FD is fixed, at 250 m.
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
  in section 4.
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
