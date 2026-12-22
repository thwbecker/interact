# 2-D fully dynamic (FD) runs with rsf_solve: best practices

Started 2026-12-21 from the 2-D validation (fd_2d_validation_plan.md, results in
fd_2d_validation.md, full record in fd_plan.md). For setting up the Cascadia QD-against-FD runs and
any other 2-D FD study. Numbers are from walter (AMD EPYC 7532, 64 cores); "verified" means against
sem2dpack (independent spectral-element code) unless stated.

## 1. Options

| setting | recommendation | evidence |
|---|---|---|
| `-fd_tol` (window tolerance) | default: 1e-3 for in-plane half plane (since 2026-12-21), 1e-2 elsewhere; do not raise it in the half plane | half plane at 1e-2: single rupture potency 1.5 percent high at every element size; at 1e-3 converging (1.010 / 1.006 / 1.003 at 100 / 50 / 25 m); every lag 1.001 at 50 m. Whole plane and antiplane converge at 1e-2 (BP1: 1e-3 changes nothing printed) |
| `-fd_tail` | keep the default 1 | without it half-plane events were 10 to 20 percent too small |
| `-fd_ctol` | keep the default (1e-7) | 1e-7 / 1e-6 / 1e-5 gave identical BP3 events; 1e-5 saves 30 percent of lag memory |
| `-calc_sigma_dot 1` | required for in-plane problems with normal-stress change (dipping faults, BP3) | BP3 eq. 15; run_bp3.sh sets it |
| `-rtol` (QD integrator) | 1e-6 is adequate | -rtol 1e-8: BP3 events 1 and 2 unchanged to 4 digits, event 3 moved 2 yr of 120 (it is resolution-sensitive anyway, section 3) |
| `-fd_vsw` / `-fd_vback` | defaults (1e-3 / 1e-4 m/s) | BP3 afterslip after the hand-back agrees with sem2dpack to 1 to 2 percent from 36 days to 10 yr |
| `-vel_event` | 1e-3 m/s, the same as -fd_vsw, so events and FD phases coincide | |

## 2. Resolution

- Element size: 100 m resolves the first events of BP1 and BP3 (dc 8 mm, sigma 50 MPa) to 1 to 4 percent
  in slip; 50 m to about 1 percent. Single slip-weakening ruptures (d0 0.4 m, half plane, tol 1e-3):
  slip 1.5 / 1.0 / 0.6 / 0.3 percent high at 200 / 100 / 50 / 25 m. Much of that is still the window: with
  every lag kept, 0.3 percent at 100 m and 0.1 at 50 m. For a reference run use a smaller -fd_tol; time
  rises by up to about 60 percent, memory hardly.
- Check element sizes against the process zone (fully_dynamic/subduction2d/check_2d_resolution.py,
  Lambda0 and h* per element) before a long run.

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

- The half plane costs about 90 to 120 times the whole plane on one thread and 5 to 10 times on 32
  (only the half plane is threaded; the reflected-wave part dominates); time and
  memory grow about as N^3 and N^2 times the window: single rupture, 15 km fault, 30 s, 32 threads:
  200 / 100 / 50 / 25 m: 2 / 10 / 63 / 674 s, 0.04 / 0.37 / 2.9 / 22 GB.
- OpenMP threads (half plane): 32 threads 12 to 20 times faster than 1, 16 threads 12 to 13 times.
- BP3 at 100 m (400 elements), to 190 yr: 138 s on 32 threads; at 50 m a dynamic phase takes 15 to
  20 min on 24 to 30 threads.
- sem2dpack (master, one core) for the same single rupture: 200 / 100 / 50 m: 356 / 1303 / 5040 s;
  at equal accuracy, not slower than fd_dynamic on one core (four node intervals per element).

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

## 7. Open (to be filled as the validation proceeds)

- Dipping faults (step 4, 60 and 30 degrees, thrust and normal, buried and surface-breaking): running.
- BP3-FD dipping cycles against sem2dpack (step 7): running.
- `-fd_hp_keep 1` (default since 2026-12-21) must stay on in the half plane: without it -fd_tol 1e-3 gave up to 7
  percent too much slip on a 30-degree fault.
- sem2dpack on dipping faults: Kelvin-Voigt rows with kv 0.2 (sem_fsrup_dip.py); below that the normal stress is
  noisy and the slip wrong. Look at the normal stress along the fault, not only at the slip.
- Not covered by either: dips below 30 degrees, curved faults, splay and megathrust together, i.e. the
  Cascadia geometry (HANDOFF.md, section 4, item 3).
