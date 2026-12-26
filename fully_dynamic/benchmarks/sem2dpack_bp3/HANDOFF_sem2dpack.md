# sem2dpack as an independent BP3-FD reference (handoff, 2026-12-08)

Purpose: an independent check of rsf_solve's in-plane fully dynamic (FD) cycles with a free
surface. BP3-FD has no community results in Erickson et al. (2023), and our in-plane FD has so far
only been compared with our own methods. sem2dpack (J.-P. Ampuero's spectral element code, in
BP1-FD as "liang") is a volume code with a different formulation, so agreement would test the
physics, not just the implementation.

Status (2026-12-09): two events from sem2dpack in the sandbox (h0 400 m) disagree with rsf_solve
(100 m); see "First results". The sandbox stops long jobs between sessions, so the full runs are
for walter (recipe below).

## Which sem2dpack

The master branch of https://github.com/jpampuero/sem2dpack has no earthquake cycles (a run is
either quasi-static or dynamic). The cycle code is on research branches; used here:
`cycle_TP_ndof2` (last commit 2023-10-16, Liu Wei and others; based on a thermal pressurization
branch). It has Kaneko et al. (2011)-type switching between quasi-static and dynamic phases
(`&TIME kind='adaptive'`, thresholds `vmaxS2D`, `vmaxD2S` in `&BC_DYNFLT_RSF`), rate and state
with the aging law (`kind=2`), back-slip loading (`vplate`), in-plane (`ndof=2`) faults and
one-sided (symmetric) faults. Not checked: whether this is the version used for BP1-FD.

## Build

1. PETSc with Fortran bindings. The sandbox PETSc (3.25) has none, and gitlab is not reachable from
   the sandbox; the PyPI source distribution of PETSc contains the generated Fortran stubs:

       pip download "petsc==3.19.6" --no-deps --no-binary :all:
       tar xzf petsc-3.19.6.tar.gz && cd petsc-3.19.6
       ./configure --prefix=/opt/petsc319f --with-cc=mpicc --with-fc=mpif90 --with-cxx=0 \
         --with-debugging=0 --with-fortran-bindings=1 --with-blaslapack-lib="-llapack -lblas" \
         --with-shared-libraries=1 COPTFLAGS=-O2 FOPTFLAGS=-O2 --with-x=0
       make PETSC_DIR=$PWD PETSC_ARCH=arch-linux-c-opt all install

   About 10 minutes on one sandbox core. The branch was written for PETSc 3.13; 3.19 compiles it
   unchanged. Newer PETSc (3.22 and later changed the Fortran bindings) was not tried.
2. sem2dpack:

       git clone https://github.com/jpampuero/sem2dpack.git && cd sem2dpack
       git checkout -b cyc origin/cycle_TP_ndof2
       git apply <interact>/fully_dynamic/benchmarks/sem2dpack_bp3/sem2dpack_petsc_ge322.patch
       cp <interact>/fully_dynamic/benchmarks/sem2dpack_bp3/Makefile.sem2dpack SRC/
       cd SRC && make -f Makefile.sem2dpack PETSC=/opt/petsc319f

   The branch's own Makefile includes a copied PETSc `rules` file with a hard-wired path
   (`/software/PETSc/3.13.3...`), whose first target becomes the default goal; it does not build
   here, hence the plain makefile.

## The BP3-FD 90 degree model

Files in this directory: `mk_mesh_bp3_90.py` (mesh), `Par_bp3_90.inp` (input template),
`run_sem_bp3_90.sh` (mesh, input, run, events), `sem_events.py` (events from the fault output).

- One-sided model. For a vertical in-plane fault the problem is antisymmetric about the fault
  plane: fault-parallel displacement odd, fault-normal displacement even, so the fault-normal
  stress change on the plane is zero (as BP3 at 90 degrees: no normal stress change) and one side
  suffices (sem2dpack's one-sided fault, bottom boundary). Only 90 degrees can be done this way;
  dipping faults need a two-sided fault in an unstructured mesh.
- Frame: x = distance down dip (free surface x = 0, left boundary, no condition), y = distance
  from the fault (fault plane y = 0). Domain 400 x 400 km (FDCycle needed 400 km for 90 degrees in
  Erickson et al. 2023, Table 4). Graded tensor-product mesh: h0 on the fault to 45 km down dip,
  then growing by 1.15 per element to 20 km; ngll = 5 (node spacing about h0/4, minimum 0.17 h0).
- Boundaries: 2 (deep end) and 3 (far side): `DIRABS`, Dirichlet in quasi-static phases, absorbing
  in dynamic ones. 5: the whole fault plane is one `DYNFLT` fault; beyond Wf = 40 km it is locked
  with `vlockH` (locked nodes keep zero slip relative to the plate, i.e. creep at Vp in the
  back-slip frame, BP3 eq. 19). A first version ended the fault at Wf and fixed u_x beyond it; the
  shared node at Wf then had both, and the friction solver gave slip rates above 1 m/s there.
- Friction and stress as BP3 Table 1: Tn = -50 MPa, Tt = 26.546122 MPa (eq. 22), a 0.010 to
  0.025 between 15 and 18 km (`DIST_LINEAR`), b 0.015, Dc 8 mm, MuS 0.6 at Vstar 1e-6, vplate and
  initial V 1e-9. The initial state is computed by the code from the stress (checked: theta 8000 s
  at the surface, as BP3 eq. 23).
- Switching at 3 mm/s to dynamic and 2 mm/s back (as sem2dpack in BP1-FD, Erickson et al. 2023,
  Table 4); rsf_solve switches at 1 mm/s and back at 0.1 mm/s.
- `fmax` is only used for a resolution check, which aborts on the coarse far mesh at 1 Hz;
  0.05 Hz is set.

## Running

    fully_dynamic/benchmarks/sem2dpack_bp3/run_sem_bp3_90.sh ~/sem2dpack/SRC/sem2dpack 0.4 1500

PETSc options go on the command line after the input file (`sem2dpack Par.inp -ksp_type ...`).
The quasi-static linear solve needs a direct solver:
- The branch's defaults (GMRES with ILU, relative tolerance TolLin, absolute 1e-50) stall: the
  first steps have right-hand sides at the rounding level, and every solve runs to MaxIterLin.
- With an absolute tolerance, GMRES and ILU or GAMG still take several seconds per step on the
  400 m mesh (a day or more for 1500 yr).
- The quasi-static matrix is constant, so `-ksp_type preonly -pc_type lu
  -pc_factor_mat_ordering_type nd` factors it once: about 500 steps (30 yr) in 150 s on one sandbox
  core with h0 = 400 m (6191 elements).

## Output

`Flt05_sem2d.hdr` (number of fault nodes, number of fields, node coordinates),
`Flt05_sem2d.dat` (single precision, Fortran records of nx + 2 values, i.e. one marker before and
after nx values; per output time the fields slip, slip rate, shear stress change, normal stress
change, friction, theta, phi), `Flt05_time_sem2d.tab` (step, dt, t [s], event number, dynamic,
switch, event flags). Output every `otdS` (0.1 yr) in quasi-static and `otdD` (0.1 s) in dynamic
phases. Checked: slip and slip rate are full fault values (slip = Vp t at the locked end), the
stress columns are changes from the initial values; only nodes down to Wf are written.
`sem_events.py rundir` lists events (onset, time since the previous one, mean slip over 0 to Wf,
log10 moment per unit length, peak slip rate), merging onsets within a year of the previous end.

## What to compare with

rsf_solve, `run_bp3.sh 90 thrust 100 1500` (100 m, normal stress coupled, which is inert at 90
degrees): QD one event every 89.94 yr; FD first event 183.93 yr, then a three-event cycle with
intervals 89.1, 107.9, 76.2 yr (mean 91.1), mean slip 0.95 to 1.25 m (over 40 km), peak slip
rates 5.4 to 6.9 m/s. Erickson et al. (2023), BP3-QD 90 degrees: about 90 yr. BP1 (antiplane, same
friction): FD about 120 against QD about 78 yr in the community and in rsf_solve.

## First results (sandbox, 2026-12-09)

`cmp_event1.py rsf_dir sem_dir out.png` compares the first event: slip from the record before
onset to the end of sem2dpack's first dynamic phase and to the first record with max slip rate
below 1e-3 m/s; for rsf_solve the event of rsf_events.dat (its phase 1 ends at 0.1 mm/s).

| | rsf_solve FD, 100 m | sem2dpack, h0 400 m, ngll 5 |
|---|---|---|
| event 1 onset | 183.93 yr | 183.53 yr |
| event 1 mean slip, 0 to 40 km | 1.027 m (phase 1, 1170 s) | 1.531 m (dynamic phase, 23.7 s); 1.724 m (until max V < 1e-3, 37 days) |
| event 1 slip at 0 / 5 / 10 / 12.5 / 15 / 17.5 / 20 km | 2.59 / 2.71 / 2.75 / 2.16 / 1.63 / 0.55 / 0.00 m | 4.00 / 4.01 / 3.86 / 3.30 / 2.41 / 0.89 / 0.00 m (dynamic phase) |
| event 1 peak slip rate | 5.86 m/s | 8.51 m/s |
| event 2 onset | 272.15 yr (88.2 yr later) | 293.03 yr (109.5 yr later) |
| event 2 mean slip | 1.048 m (phase 2) | 1.298 m |

rsf_solve QD at 90 degrees: events every 89.9 yr. So sem2dpack gives what BP1-FD shows in antiplane
(FD events about 50 percent larger and recurrence longer than QD), rsf_solve's in-plane FD does not.
Not yet excluded: the sem2dpack set-up (one-sided reduction, locking beyond Wf, domain, mesh) and
resolution in either code. The main suspect in rsf_solve is the window of the reflected
(free-surface) part of the in-plane half-plane tables: fd_tables.c computes it over
-fd_hpdwn_win (default 1.5, formerly 3) times the S travel time along the longest image path and
treats it as static after that (here 1.5 x 80 km / 3.464 km/s, about 35 s); the direct part has a
longer bound. The 1.5 was checked only on single half-plane ruptures (at most 6 mm change) and PD13
at 2 km (fd_plan.md M10, 2026-11-17), not on cycles or BP3. Antiplane (BP1, which agrees with the
community) has an exact image and no such window. The set-up line "pair (0 -> 0): ... window 1588
lags (22.92 s)" reports the compressed window, not the bound.

## Walter recipe

1. PETSc with Fortran bindings. PETSc 3.22 and later changed the Fortran interface; the branch then
   needs `sem2dpack_petsc_ge322.patch` (this directory, apply in the sem2dpack clone with
   `git apply`): KSPConvergedReason as a derived type (`%v`), `PETSC_NULL_INTEGER_ARRAY` for the
   preallocation arrays, `VecGetArrayRead` instead of `VecGetArrayReadF90` (from 3.23 on). The
   changes are inside `#if PETSC_VERSION_GE` blocks, so the patched sources also compile with older
   PETSc. Checked in the sandbox: builds with 3.19.6 and 3.25.5, and a 100 s run of the coarse BP3
   case gives bit-identical fault output with both. Not checked: 3.22 itself (the array routine
   switch is placed at 3.23 from the 3.25 headers, without the 3.22/3.23 release notes).
2. sem2dpack, branch `cycle_TP_ndof2`, with `Makefile.sem2dpack` (`PETSC=<prefix>`), as above.
3. sem2dpack BP3-FD 90 degrees, 1500 yr (serial; a few hours expected from the sandbox speed of
   about 30 yr of quasi-static stepping per 150 s plus the dynamic phases, not measured beyond 293 yr):

       fully_dynamic/benchmarks/sem2dpack_bp3/run_sem_bp3_90.sh ~/sem2dpack/SRC/sem2dpack 0.4 1500

   and at h0 = 0.2 km for resolution (`... 0.2 1500 100 sem_bp3_90_h0.2`).
4. rsf_solve, the same case with the default and longer reflected-wave windows (the table
   cost grows with the window):

       fully_dynamic/benchmarks/run_bp3.sh 90 thrust 100 400 "f"
       fully_dynamic/benchmarks/run_bp3.sh 90 thrust 100 400 "f" "-fd_hpdwn_win 3" win3
       fully_dynamic/benchmarks/run_bp3.sh 90 thrust 100 400 "f" "-fd_hpdwn_win 6" win6
5. Compare:

       python3 fully_dynamic/benchmarks/sem2dpack_bp3/cmp_event1.py bp3_thrust_90_dz100 sem_bp3_90_h0.4 e1.png
       (and for bp3_thrust_90_dz100_win3, _win6)
       python3 fully_dynamic/benchmarks/bp3_summary.py bp3_thrust_90_dz100
       python3 fully_dynamic/benchmarks/sem2dpack_bp3/sem_events.py sem_bp3_90_h0.4

## Walter results (2026-12-09)

sem2dpack BP3-FD 90 degrees, 1500 yr, h0 = 400 m and 200 m (node spacing about 100 and 50 m):
- event 1 at both resolutions: onset 183.53 / 183.99 yr, mean slip 1.723 / 1.715 m, log10 M0' 15.344 /
  15.342 (peak slip rates 9.8 / 16.9 m/s, not converged). rsf_solve FD (100 m): onset 183.93 yr,
  1.027 m, 5.86 m/s. The first event's slip is robust in sem2dpack and 40 percent smaller in ours.
- later events: h0 = 400 m irregular at first (alternating 2.4 and 0.3 m events), then about 96 yr;
  h0 = 200 m settles after two events into a two-event cycle of 92.89 / 93.76 yr (mean 93.3 yr),
  mean slip 1.24 / 1.28 m (log10 M0' 15.20 / 15.215). rsf_solve FD (100 m): three-event cycle 89.1,
  107.9, 76.2 yr (mean 91.1), phase slips 0.95, 1.05, 1.25 m; rsf_solve QD 89.94 yr. So in
  sem2dpack too the long-term FD recurrence is only a few percent longer than QD (93.3 against about
  90 yr), unlike BP1 (antiplane, +50 percent); the long-term in-plane difference is physical, not an
  rsf_solve artefact. What differs is event size, most clearly in the first event.
- -fd_hpdwn_win 3 and 6 change nothing in rsf_solve (same compressed window of 1588 lags and the
  same results to all digits): the reflected-wave window is not the cause. The compressed window
  shows that the tables are static within 1e-7 of the envelope after 22.9 s anyway.

Next checks: (1) rsf_solve resolution (event 1 at 50 m; at 60 degrees event 1 changed from 0.39 to
0.86 m between 100 and 50 m); (2) rsf_solve QD event slips (bp3_summary.py) to see whether our FD
events exceed QD at all; (3) the sem2dpack set-up checked against BP1-FD with `Par_bp1.inp`
(antiplane, same mesh, fault and friction; run_sem_bp3_90.sh ... bp1): if it gives the BP1-FD
community sequence (FD about 120 yr against QD about 78 yr; rsf_solve 196.36, 302.55, 421.43 yr), the
one-sided set-up and the switching are validated and the event-size difference is in-plane specific.

## One-sided against two-sided, and the check script (2026-12-20)

The first BP3 event at 90 degrees has about the same mean slip in sem2dpack in-plane (1.715 /
1.723 m) and antiplane (BP1, 1.722 m), while a crack is stiffer in-plane by about 1/(1 - nu). To test
whether the one-sided in-plane fault of the cycle branch is at fault, `mk_mesh_bp3_90_2s.py` and
`Par_bp3_90_2s.inp` give a two-sided model (split nodes along the whole fault plane, tags 5 and 6;
`run_sem_bp3_90.sh ... bp3_90_2s`). Sandbox test at h0 = 1 km to the first event: one-sided and
two-sided agree to the output precision (slip within 6e-6 m of 6.2 m, slip rate within 2e-6 of 9.8
m/s over all 2210 records; first event 177.79 yr, 1.663 m, both). So the symmetry reduction is
not the cause. BP1 with the same set-up reproduces the BP1-FD sequence (195.88, 300.39, 419.77 yr
against rsf_solve 196.36, 302.55, 421.43).

(2026-12-20: run_bp3.sh now writes into fd_checks/bp3/, so the run directories named below as
bp3_thrust_90_dz* are fd_checks/bp3/bp3_thrust_90_dz*; see fd_checks/README.md.)

`run_fd_checks.sh [sem2dpack binary] [threads]` runs everything for the open question and writes
fd_checks/sem2dpack_bp3/summary.txt: rsf_solve BP3 90 degrees at 50 m (QD and FD) and BP1 at 50 m (QD and FD),
sem2dpack BP3 90 degrees one-sided and two-sided and BP1 (h0 0.2 km), event lists of all, and the
first event at fixed depths for BP3 (both sem2dpack models) and BP1.

## Open

- First results of the 90 degree run (running in the sandbox at the time of writing).
- Resolution: h0 = 400 m (about 100 m node spacing) as our 100 m runs; the BP3 suggestion is 25 m.
- Dipping cases (two-sided fault, unstructured mesh).

## 2026-12-21: same-interval comparisons, afterslip, longer runs, dipping set-up

- `cmp_event1.py` now takes the rsf_solve slip over the same interval as sem2dpack's (from its last
  fault record before onset, about 0.1 yr earlier); the 6 percent deficit at 12.5 km was nucleation
  slip counted on one side only. `cmp_onset.py`: the state before the event at fixed lead times
  (agrees to 0.05 in log10 theta and V, 0.03 MPa). `cmp_afterslip.py`: slip and slip rate after the
  event at the same times after onset; agrees to 1 to 2 percent from 36 days to 10 yr. sem2dpack has
  no fault record between the end of its dynamic phase (24 s after onset) and 36 days later.
- Runs to 600 / 420 yr (fd_checks/sem2dpack_bp3): one-sided h0 0.2 km 183.99, 275.47, 368.25,
  463.10, 557.01 yr; two-sided h0 0.2 km 183.99, 275.84, 368.58; one-sided h0 0.1 km 183.92, 274.87,
  391.61. The 368 yr event follows a slow transient at 14 to 15 km that the finer mesh does not have;
  rsf_solve 100 m has event 3 at 393 to 396 yr: event 3 is resolution-sensitive (fd_plan.md).
- `mk_bp3_dip_2s.py rundir dip h0_km tend_yr eqmax`: BP3 at a dip below 90 degrees, two-sided skewed
  mesh in physical coordinates (fault dipping towards -X, so positive slip is thrust with the
  footwall as side 1), the BP3 tables in Z (DIST_LINEAR dim=2: its input must be ascending, the
  sort in read_linear_dist is never reached, and it extrapolates the end segments), Courant
  min(0.5, 0.5 sin(dip)). Run as run_sem_bp3_90.sh does (cycle branch, LU). Running at 60 and 30
  degrees, h0 0.2 km.

## 2026-12-26: whole sequences on dipping faults

- Patches (from Thor, for `cycle_TP_ndof2` at 9c11786, after sem2dpack_petsc_ge322.patch): `00-trace.patch` (prints the normal gap with
  SEM2D_QS_TRACE=1), `01-closed-fault.patch` (removes the normal gap of the closed two-sided fault in each quasi-static solve; needed, active with
  `opening=.false.`), `02-normal-response.patch` (time step of the normal-stress response; small effect).
- `mk_bp3_dip_2s.py rundir dip 0.2 480 100 1200 1200 1.15 20 0.2 0.02 0.3`: the last argument sets dtScale and `opening=.false.`; without it
  the output is as before. Normal faulting: change the sign of Tt, V and vplate in Par.inp.
- `cmp_dip_sequences.py dip dir ..`: onset, mean slip 0 to 15 km and intervals of runs of both codes by one definition.
- Results: fully_dynamic/docs/fd_2d_validation_matrix.md, points 12 to 14.
