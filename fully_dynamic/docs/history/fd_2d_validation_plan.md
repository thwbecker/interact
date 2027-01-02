# Plan: show that the 2-D FD runs of rsf_solve are accurate and fast (2026-12-20)

**Finished 2026-12-28; kept as a record. Results: fd_2d_validation_matrix.md.**

Goal: on simple 2-D single-fault cases, show (1) accuracy: agreement with an independent solution
(sem2dpack; for BP1/BP3 also the SEAS results where they exist) and convergence with element size;
(2) speed: wall time, how it grows with element count, window tolerance and MPI ranks, and the cost
at equal accuracy against sem2dpack on the same cores. Cascadia (megathrust and splays) comes after.

Rules for every comparison (Thor's standing request): definitions on both sides (units, time
windows, thresholds, which quantity), made identical or the difference stated; one-to-one matching
with the largest outliers looked at individually; whether each difference exceeds numerical noise;
a closing list of what was and was not checked. Timings: wall clock, stated core count, both codes
on the same number of cores, timing runs not sharing walter with other heavy jobs (process 2820799,
an old run of Thor's, still runs and is noted where it matters).

Results go into fully_dynamic/docs/fd_2d_validation.md (tables and figures), run directories under
fd_checks/validation/.

## What is already known (2026-12-20)

| case | accuracy | speed |
|---|---|---|
| A single rupture, vertical, to the surface, half plane (fd_dynamic fsrup, 15 km, 30 s) | potency against sem2dpack (100 m elements, ngll 5): 1.0033 / 1.0021 / 1.0014 at 100 / 50 / 25 m; slip on 0.1 to 0.9 of the fault within 0.2 to 1.1 percent; rupture times 0.18 to 0.31 s earlier | 56 / 426 / 4734 s at 100 / 50 / 25 m (threads not controlled); whole plane 4.6 / 31 / 236 s. sem2dpack 100 m: 1286 s "solver CPU" (threads not controlled; unclear whether that is CPU or wall) |
| A' the same, whole plane | 1.014 at 100 m, 1.009 at 50 m | see above |
| C BP1 antiplane cycle | first event at 50 m: slip at 0 to 15 km within 0.4 to 4.5 percent, mean 1.5650 against 1.5656 m | not measured |
| D BP3 90 degrees cycle | first event, slip at 0 to 15 km over the same interval on both sides: 100 m within 1.2 to 3.8 percent, 50 m within 0.7 to 1.4 percent (the earlier 6 percent at 12.5 km was a measurement artefact, step 6); afterslip below 16 km differs (open); recurrence 91.70 yr against 91.48 / 91.85 | phase 1 99 s (100 m, 20 threads), 1121 s (50 m, 30 threads, shared machine) |
| B, E dipping faults | not checked against an independent solution | not measured |

Open speed question: the half plane costs 12 to 20 times the whole plane, and the cost grows
faster than N^3 (factor 11 from 50 to 25 m). Where that time goes is not measured yet.

## Steps, in order

Status 2026-12-21 evening: steps 1 and 3 done; step 2 done with OpenMP threads (no MPI ranks, no
cost-against-accuracy figure, other socket loaded); step 5 done for event times and mean slip (stations,
rupture times and timing not); step 6 done to event 2 (event 3 not converged in either code; runs at
-fd_tol 1e-2); step 4 and step 7 running (dipping single ruptures; dipping BP3 cycles with mk_bp3_dip_2s.py); 30-degree sem2dpack runs
restarted at Courant 0.25 (0.5 unstable on the skewed mesh); 50 m at 30 degrees dropped (over 12 h).

### 1. Where the time goes (fd_dynamic fsrup, half and whole plane) — about 1 h
- -fd_profile 1 on fsrup at 100 and 50 m, half and whole plane, 1 and 8 ranks: table build
  (direct part, Cagniard-de Hoop reflected part), history products, static solve, push.
- Report lags per entry (direct and reflected windows) and lag data in MB.
- Outcome: the dominant part and how it scales. If it is a part with a known remedy (reflected
  window length, table build of the reflected part, history product layout), go to step 1b before
  the timing series; otherwise go straight to step 2.

### 1b. Speed-up of the dominant part (only if step 1 shows a clear target)
- Each change checked against the existing tests (unit, ruptures tiers) and against fsrup potency
  (must stay within 0.1 percent of the current result) before it is used for timings.
- Changes delivered as described in HANDOFF section 7 (commented, Thor commits).

### 2. Timing series, single rupture — exclusive block, about 2 to 3 h
- rsf_solve side (fd_dynamic fsrup, half plane): elements 200 / 100 / 50 / 25 m; window tolerance
  1e-2 (default) and 1e-3; MPI ranks 1 / 4 / 16 / 32 (one thread each) at 100 and 50 m.
- sem2dpack (master, graded mesh, sem_fsrup.py): h 200 / 100 / 50 m on 1 / 4 / 16 threads,
  OMP_NUM_THREADS set explicitly; wall clock measured by /usr/bin/time, not its CPU line.
- The sem2dpack 50 m half-plane run also gives the reference for step 3 (it was stopped at 78 min
  on 2026-12-20).
- Outcome: wall time against element count (exponent), against tolerance, strong scaling with
  ranks, memory; and error (potency, slip on 0.1 to 0.9 of the fault, rupture time) against wall
  time for both codes, i.e. cost at equal accuracy.

### 3. Accuracy of the single rupture, converged reference — runs alongside step 2
- sem2dpack 50 m (and 100 m) half plane and whole plane as reference; rsf_solve 200 to 25 m.
- Pass: potency within 0.5 percent and slip on 0.1 to 0.9 of the fault within 1 percent of the
  converged sem2dpack result; rupture-time difference shrinking with refinement on both sides.

### 4. Dipping single rupture against sem2dpack (two-sided mesh) — about 1 day
- The only independent check of non-vertical half-plane tables. Dips 60 and 30 degrees, thrust,
  to the surface and buried (top 1 km).
- Mesh: skewed tensor-product Q4 mesh (mesh2d format, as mk_mesh_bp3_90_2s.py) whose lines run
  parallel to the fault and to the free surface, so the fault is a mesh line with split nodes;
  check element distortion at 30 degrees (may need a two-block mesh).
- fd_dynamic fsrup already takes the dip; compare final slip, rupture times and station series.
- Pass as in step 3 (with sem2dpack's own convergence shown on two meshes).

### 5. BP1 antiplane cycle — runs alongside step 4
- rsf_solve 100 and 50 m against sem2dpack (fd_checks/sem2dpack_bp3/sem_bp1_h0.2) over several
  cycles: event times, recurrence, slip at the stations, rupture times, peak slip rate.
- Timing: wall time of the FD phases and of the whole cycle, ranks 1 / 4 / 16, against sem2dpack.

### 6. BP3 90 degrees cycle — alongside step 4
- Done 2026-12-20: the 12.5 km deficit was nucleation slip counted only on the sem2dpack side
  (cmp_onset.py; fd_plan.md). Afterslip below 16 km agrees (2026-12-21, cmp_afterslip.py; the
  difference was in sem2dpack's record spacing: no fault record between 24 s and 36 days after onset).
- Full profiles (slip, rupture time, peak slip rate against depth) of event 1 at 100 and 50 m
  against sem2dpack one-sided and two-sided, to locate the deficit.
- Is it in the dynamic phase or in the state at onset? Compare shear stress, normal stress and
  state against depth at onset (rsf_series.bin against sem2dpack's fault output).
- If the onset states differ: the QD part (sem2dpack's quasi-static solver against rsf_solve's QD),
  check against the SEAS BP3-QD results. If they agree: the dynamic phase near the
  velocity-strengthening transition (resolution of the arrest region, -fd_vback hand-back).
- Several cycles to 600 yr at 100 m with the default options; timing as in step 5.

### 7. BP3 dipping (60 and 30 degrees) cycle — after step 4
- Against sem2dpack two-sided with the dipping mesh of step 4 (cycle branch, PETSc), as far as its
  memory limit allows (it failed at 100 m on 2026-12-20 for the vertical case); otherwise the first
  event only.

### 8. Write-up
- fully_dynamic/docs/fd_2d_validation.md: one table per case (accuracy, speed), the cost-accuracy
  figure, what was and was not checked; short entries in fd_plan.md and HANDOFF.md.

### 7b. Between the validation and Cascadia (added 2026-12-21)
- Shallow dip (15 degrees and below), two faults, curved fault: done, see fd_2d_validation_matrix.md. The
  megathrust dips 3 to 25 degrees; steps 4 and 7 stop at 30.

### Afterwards: Cascadia
- Order, resolution and output directory: cascadia_2d_qd_fd.md, section 8.
- A plain Cascadia command (the options of run_2d_cascadia.sh, including -rtol 1e-5 and
  -ts_rk_type 3bs, which a first attempt without them showed are needed for the QD part) run as
  QD and with -fd_mode 1 only; then the 250 m comparison of HANDOFF task 1, run_cascadia_cycles.sh
  writing into fd_checks/cascadia.

## Core use on walter (64 cores)
- Keep about 12 cores free, and up to 12 more for Thor's own jobs; no pinning (HANDOFF.md, section 5).
- Timings meant for comparison need a quiet machine; say so when they were not.
- Every run's directory, command and wall time are logged in fd_checks/validation/runs.txt.
