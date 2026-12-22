# 2-D fully dynamic (FD) runs with rsf_solve: best practices

Started 2026-12-21 from the 2-D validation (fd_2d_validation_plan.md, results in
fd_2d_validation.md, full record in fd_plan.md). For setting up the Cascadia QD-against-FD runs and
any other 2-D FD study. Numbers are from walter (AMD EPYC 7532, 64 cores); "verified" means against
sem2dpack (independent spectral-element code) unless stated.

## 1. Options (state of 2026-12-21, night)

| setting | recommendation | evidence |
|---|---|---|
| `-fd_hp_keep` | keep the default 1 in the half plane | without it -fd_tol 1e-3 gave up to 7 percent too much slip on dipping faults, and a BP3 event 20 yr off at 30 degrees |
| `-fd_tol` | default (1e-3 in-plane half plane, 1e-2 elsewhere) | with -fd_hp_keep, 1e-2, 1e-3, 1e-4 and 1e-6 give the same first event to 0.2 percent; antiplane converged at 1e-2 |
| `-fd_hpdwn_win` (reflected window) | default 1.5; 1.0 for cycles where time or memory matters, after one check against 1.5 | BP3 30 and 60 degrees: 15 to 30 percent faster phases, event 1 and 2 slip within 0.01 m, times within 0.003 yr; 0.5 fails (7 percent) |
| `-fd_tail` | default 1 | without it half-plane events 10 to 20 percent too small |
| `-fd_ctol` | default 1e-7; give it explicitly if you set -fd_tol (it follows 1e-5 times it) | 1e-7 to 1e-5 same BP3 events |
| `-calc_sigma_dot 1` | on for dipping faults, in QD and FD alike | BP3 eq. 15 |
| `-rtol` / `-ts_rk_type` | 1e-6 for BP1 / BP3; Cascadia needs 1e-5 and 3bs, else the QD part aborts | -rtol 1e-8 changes BP3 events 1 and 2 in the 5th digit |
| `-fd_vsw`, `-fd_vback`, `-vel_event` | 1e-3, 1e-4, 1e-3 m/s (defaults; -vel_event given) | BP3 afterslip agrees with sem2dpack to 1 to 2 percent |
| parallel layout | MPI ranks with one thread each, from 32 on; OpenMP is as good at 16 | BP3 60 degrees: 16 threads 287 s, 16 ranks 318 s, 32 ranks 185 s |

## 2. Geometry and resolution

- 100 m elements give single ruptures (d0 0.4 m, stress drop of order 10 MPa) to 0.5 percent in slip (30 degrees normal: 1.2), and
  the first two BP3 events to about 1 percent; check h*/h (20) and Lambda0/h (3) with subduction2d/check_2d_resolution.py.
- Faults may dip as little as 10 degrees and reach the surface. Below that only with the top buried by half an element or more;
  5 degrees to the surface runs but is not confirmed and converges slowly.
- Give a rupture test a firm start (nucleation zone well above strength or longer than critical) where faults interact.

## 3. Comparing cycles

- Event-by-event agreement is only meaningful for the first events. In BP3 at 90 degrees, events 1 and
  2 agree between codes and resolutions; event 3 (after a long interseismic period following a small
  event 2) moves by tens of years with resolution in both codes (rsf_solve 100 / 50 m: 396 / 409 yr;
  sem2dpack h0 0.2 / 0.1 km: 368 / 392 yr). Compare later events statistically (recurrence interval,
  slip per event, their spread) and over several resolutions.
- Use the same definitions on both sides: onset at max slip rate 1e-3 m/s; slip over the same
  interval (a record before onset at the same lead time on both sides); the same depth windows. Know
  each code's output spacing: sem2dpack writes nothing between the end of its dynamic phase and its
  next interseismic record (36 days later in BP3), and rsf_solve's all-cell series has no records
  inside an FD phase (use rsf_events.dat for onsets, fd_phase_*_slip.dat and station files inside a
  phase, fltst_*.dat for the postseismic period).

## 4. Cost

- Single vertical rupture, 15 km, 30 s, quiet machine: 100 m 177 / 30 / 13 s on 1 / 8 / 32 threads, 50 m 227 / 103 s on 8 / 32; memory
  0.39 / 2.9 GB; 25 m 22 GB. The half plane costs far more than the whole plane (one thread: about 100 times), and only it is threaded.
- In cycles the history sums dominate, not the tables: PD13 at 250 m (2026-12-07) 570 s tables, 1032 s per phase, 758 s of it history.
- Halving the element size costs 7 to 10 times the time and memory.
- sem2dpack (one core) is not slower at equal accuracy for a single rupture; it has no threads, and its cycle branch no ready
  set-up for dipping faults.

## 5. Running checks on a shared machine

- Count every job's threads before starting; on walter leave about 12 cores free.
- Do not pin OpenMP threads (OMP_PROC_BIND, OMP_PLACES, taskset) when other jobs run: bound threads
  cannot leave cores that unpinned jobs land on, and every barrier waits for the slowest thread.
- Log each run (command, threads, wall time) in the run directory's runs.txt.

## 6. Reference runs with sem2dpack

- Vertical faults: one-sided (antisymmetric) and two-sided models agree; dipping faults need the
  two-sided skewed mesh (sem_fsrup_dip.py, mk_bp3_dip_2s.py) with Courant min(0.5, 0.5 sin(dip)).
- Check sem2dpack's own convergence (two element sizes) before blaming rsf_solve: in BP3 its
  third event moved from 368 to 392 yr between h0 0.2 and 0.1 km (rsf_solve's also moves, section 3).

## 7. Open

- Independent check of dipping cycles (sem2dpack cycle branch with Kelvin-Voigt rows, or published BP3-FD results).
- Non-parallel and joining faults against an independent code; dips below 10 degrees to the surface.
- The reflected tail beyond its window (normal stress set to its static value there).
