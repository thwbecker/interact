# Cascadia 2-D sections: check of the QD set-ups, and PD13 QD against FD (2026-12-22)

Code: bin/rsf_solve of 2026-12-21 22:51 (-fd_hp_keep, cdh_entry_split). Runs: fd_checks/cascadia (run_pd13.sh, run_pd13_long.sh, check_pd13.sh).
Earlier FD results on these sections (differences of 1 to 4 percent) came from faulty half-plane tables and are superseded.

## 1. The QD set-ups (test_twod/cascadia, prepare_files, run_cycle)

- Inputs complete and consistent for PD06, PD07, PD13 (one row per element in every file); <section>_nosigma and _sigma have identical
  inputs, only -calc_sigma_dot differs.
- Megathrust continuous (gaps 0, turn per 25 m element below 0.15 degrees), dips 2 to 25 degrees, velocity weakening from 4 to 55 km depth. Splays are
  mostly or entirely velocity strengthening, not loaded (vpl 0, stress transfer only), and end 0.5 to 3 km above the megathrust: no junctions.
- Signs of the initial stress: thrust sense by dip direction, as the generator intends. Artefact: PD13 splay 3 passes through horizontal near its lower end,
  so the last 10 elements (250 m) get the opposite sign, a jump from +19 to -19 MPa. Velocity strengthening, small; to be decided by Thor.
- Resolution: at 250 m h*/h is at least 29 and Lambda0/h 9 (20 and 3 wanted); 500 m misses the h* criterion (14.6) but gave the same QD and FD results.
  QD, normal stress evolving, second event: 25 m 542.1 yr, 250 m 542.7, 500 m 542.0.
- run_cycle: nproc is now fixed to 8 in the working copy (uncommitted change, not from this work).

## 2. PD13, QD against FD

500 m, 5000 yr (2d_PD13_<variant>_500m_5000yr); means without event 1 and the first interval; +- standard deviation:
| normal stress | | events | recurrence [yr] | slip per event, all faults [m] |
|---|---|---|---|---|
| evolving (-calc_sigma_dot 1) | QD | 10 | 529 +- 0 | 11.8 +- 0.0 |
| | FD | 6 | 832 +- 22 (+57 %) | 20.3 +- 1.8 (+72 %) |
| fixed | QD | 9 | 599 +- 0 | 13.3 +- 0.0 |
| | FD | 7 | 741 +- 35 (+24 %) | 17.4 +- 1.4 (+31 %) |

250 m against 500 m (events 1, 2): evolving, FD 18.11, 22.02 m, 881 yr apart against 18.01, 22.13 m, 884 yr; fixed, FD 16.50, 15.85 m, 657 yr against 16.46, 15.79 m,
656 yr. QD is periodic; FD varies from event to event (evolving: about 22 and 18 m in turn). Splays: 0.1 to 0.4 m on average in event 1 (FD about twice QD
or more), afterwards 0 in QD and at most 0.05 m in FD.

Why so large: b - a is small (0.0035), so the QD stress drop is only 2.2 MPa (slip-weighted, event 1). QD slows down gradually and ends at friction
0.576; FD stops abruptly at 0.557, on the deep part (20 to 40 km) 0.541 to 0.546, below the steady value at 1 m/s (0.552): a stress drop of 3.2 MPa. A friction difference
of 0.02 to 0.03 at 50 MPa is about half of the QD stress drop. The estimate of 2026-12-08 (a few percent) took the stress drop as several MPa.

## 3. Checks of the FD result (event 1, evolving normal stress; base 18.005 m)

| change | slip [m] |
|---|---|
| element size 250 / 500 / 1000 / 2000 m | 18.11 / 18.01 / 17.94 / 17.57 |
| -fd_tol 1e-5 | 18.008 |
| reflected window 3 instead of 1.5 | 18.001 |
| reflected waves by DWN instead of Cagniard-de Hoop (2 km) | 17.546 against 17.573 |
| first-order time stepping | 17.84 |
| -fd_xi 0.1, -fd_ctol 1e-8, -fd_coarse 0 | 18.005 |
| -fd_vback 1e-5 | 18.076 |
| -fd_hp_keep 0 (the code before the fix of 2026-12-21) | 19.34 |

Independent code: single ruptures at 60 and 30 degrees agree to 0.3 to 1.2 percent in potency, at 20 and 15 degrees to 0.2 to 1.2 percent
(defaults, 100 m; fd_2d_validation.md). There is no independent check of an FD cycle on a
dipping fault, nor of rate-and-state friction with normal-stress changes in a dynamic rupture on one.

## 4. Before using these numbers

- Two-dimensional, elastic, uniform; no off-fault yielding, no enhanced weakening, constant sigma of 50 MPa below 2.7 km; the amplitude depends on b - a and sigma.
- PD06 and PD07 not run. Cost at 250 m for PD13 (904 elements, 28 ranks): about 650 s per event; PD06 (1435 elements): 3 to 4 times as much.
- The first event depends on the initial conditions, not on the cycle.
