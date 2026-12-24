# Cascadia 2-D sections: check of the QD set-ups, and PD13 QD against FD (2026-12-22)

Code: bin/rsf_solve of 2026-12-21 22:51 (-fd_hp_keep, cdh_entry_split). Runs: fd_checks/cascadia (run_pd13.sh, run_pd13_long.sh, check_pd13.sh).
Earlier FD results on these sections (differences of 1 to 4 percent) came from faulty half-plane tables and are superseded.

## 1. The QD set-ups (test_twod/cascadia, prepare_files, run_cycle)

- Inputs complete and consistent for PD06, PD07, PD13 (one row per element in every file); <section>_nosigma and _sigma have identical
  inputs, only -calc_sigma_dot differs.
- Megathrust continuous (gaps 0, turn per 25 m element below 0.15 degrees), dips 2 to 25 degrees, velocity weakening from 4 to 55 km depth. Splays are
  mostly or entirely velocity strengthening, not loaded (vpl 0, stress transfer only), and end 0.5 to 3 km above the megathrust: no junctions.
- Signs of the initial stress: thrust sense by dip direction, as the generator intends. PD13 splay 3 passes through horizontal near its lower end,
  so its last 10 elements (250 m) had the opposite sign until 2026-12-23, a jump from +19 to -19 MPa. Fixed (Thor's decision): rsf_input_gen_cascadia.py takes one sign per
  fault, that of most of its length; only these 10 rows of PD13's rsf_ic.in change, PD06 and PD07 are identical. All PD13 runs below have the old file
  (fd_checks/cascadia/rsf_ic_PD13_before_20261223.in). QD at 250 m, 5000 yr, new against old (2d_PD13_ic1_*): events 2 to 9 or 10 shifted by +1.1 to +1.3 yr (evolving) and
  -2.8 to -3.1 yr (fixed), a nearly constant offset, the intervals after event 3 the same to 0.03 yr; megathrust slip from event 3 on the same to 0.02 percent (event 2: 0.2 and 0.6 percent). FD not repeated.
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
(defaults, 100 m; fd_2d_validation.md). FD cycle on a dipping fault: first
event of BP3-FD at 60 degrees within 0.6 percent of sem2dpack's (fd_2d_validation.md, 2026-12-23); later events and 30 degrees have no independent check.

## 4. Before using these numbers

- Two-dimensional, elastic, uniform; no off-fault yielding, no enhanced weakening, constant sigma of 50 MPa below 2.7 km; the amplitude depends on b - a and sigma.
- Cost at 250 m for PD13 (904 elements, 28 ranks): about 650 s per event; PD06 (1435 elements): 3 to 4 times as much.
- The first event depends on the initial conditions, not on the cycle.

## 5. Other sections, b - a and normal stress (500 m, provisional)

Runs: fd_checks/cascadia/run_sens.sh (inputs by scale_section.py: b - a scaled where velocity weakening, or normal and initial shear stress scaled); table by
sens_table.py. Mean of the last four events and the intervals before them, +- standard deviation; the FD runs need two to four events to forget the start (first
event up to twice as large, then a small one). ba, sg: factor on b - a, on sigma.

| section | normal stress | QD recurrence, yr / slip, m | FD recurrence, yr / slip, m | FD/QD recurrence / slip | FD peak slip rate, m/s |
|---|---|---|---|---|---|
| PD13 | evolving | 529 / 11.8 | 832 +- 22 / 19.8 +- 1.7 | 1.57 / 1.68 | 9.0 |
| | fixed | 599 / 13.3 | 734 +- 36 / 17.3 +- 1.2 | 1.23 / 1.31 | 5.9 |
| PD13, ba 0.5 | evolving | 306 / 5.3 | 387 / 7.4 | 1.26 / 1.39 | 1.2 |
| | fixed | 268 / 4.0 | 338 / 6.3 | 1.26 / 1.57 | 0.9 |
| PD13, sg 0.5 | evolving | 321 / 6.5 | 424 / 9.2 | 1.32 / 1.42 | 3.5 |
| | fixed | 282 / 5.7 | 381 / 8.5 | 1.35 / 1.48 | 1.3 |
| PD13, ba 2 | evolving | 641 / 16.1 | 928 +- 41 / 23.9 +- 0.4 | 1.45 / 1.49 | 9.6 |
| | fixed | 684 / 17.3 | 985 +- 53 / 25.8 +- 2.3 | 1.44 / 1.49 | 9.0 |
| PD13, sg 2 | evolving | 843 / 20.0 | 1242 +- 24 / 31.7 +- 1.5 | 1.47 / 1.59 | 14.0 |
| | fixed | 897 / 21.5 | 1117 +- 88 / 27.6 +- 1.9 | 1.24 / 1.29 | 14.1 |
| PD13, 250 m | evolving | 529 / 11.8 | 842 +- 32 / 19.3 +- 0.8 | 1.59 / 1.64 | 7.3 |
| | fixed | 598 / 13.2 | 773 +- 37 / 18.4 +- 1.6 | 1.29 / 1.39 | 5.3 |
| PD13, ba 2, 250 m | evolving | 642 / 16.1 | 936 +- 11 / 24.9 +- 0.4 | 1.46 / 1.55 | 10.6 |
| | fixed | 684 / 17.3 | 1066 +- 69 / 27.9 +- 2.3 | 1.56 / 1.61 | 11.0 |
| PD13, sg 2, 250 m | evolving | 842 / 20.0 | 1098 +- 35 / 27.5 +- 0.8 | 1.30 / 1.37 | 17.2 |
| | fixed | 897 / 21.5 | 1064 +- 0 / 26.8 +- 0.0 | 1.19 / 1.25 | 15.7 |
| PD06 (corrected) | evolving | 535 / 12.4 | 551 +- 12 / 14.2 +- 0.7 | 1.03 / 1.15 | 12.9 |
| | fixed | 616 / 14.4 | 717 +- 30 / 17.1 +- 0.6 | 1.16 / 1.19 | 5.1 |
| PD07 (corrected) | evolving | 535 / 12.8 | 561 +- 8 / 14.8 +- 0.3 | 1.05 / 1.16 | 12.8 |
| | fixed | 616 / 14.9 | 712 +- 28 / 17.6 +- 0.6 | 1.15 / 1.18 | 4.9 |

PD06 and PD07: redone at 500 m, PD06 also at 250 m, PD07 at 250 m stuck in event 1 (section 6). Every resampled run before 2026-12-22 20:00 had their splays turned by 180 degrees: coarsen_2d.py followed the file order, and their elements are
listed against their own direction, so the initial shear stress on the splays had the wrong sign and the first element of each was 50 m short. QD and FD alike. Fixed (the tool now
follows the tangents and stops on gaps); PD13 is listed the other way and comes out bit for bit as before. The faulty runs are fd_checks/cascadia/flipped_splays_*; do not use them.

Reading so far:
- FD events are larger and rarer in every case. On PD13 by 30 to 70 percent in slip for a factor of four in b - a and in sigma, without a trend: the ratio is not set by
  (b - a) sigma alone. On PD06 and PD07 by 15 to 19 percent.
- PD06 and PD07, both with splays and dips of median 9 degrees, give nearly the same ratios (1.03 / 1.15 and 1.05 / 1.16 evolving, 1.16 / 1.19 and 1.15 / 1.18 fixed), much
  smaller than PD13 (median 25 degrees; 1.57 / 1.68 evolving): the section matters more than b - a or sigma. With normal stress evolving the difference in slip (0.5) is well above
  the 0.2 of the element size; with it fixed (0.1) it is not. PD13 holds at 250 m; PD06 at 250 m see below, PD07 at 250 m: section 6.
- Element size: QD is the same at 500 and 250 m to 0.2 percent, FD is not: from 500 to 250 m the ratios change by 0.02 / 0.04 (as given, evolving), 0.01 / 0.06 (ba 2, evolving), 0.06 / 0.08 (as given, fixed), 0.12 / 0.12 (ba 2, fixed), 0.05 / 0.04 (sg 2, fixed) and
  0.17 / 0.22 (sg 2, evolving). So a ratio at 500 m is good to about 0.2, and differences between the rows smaller than that mean nothing; QD convergence says nothing about FD convergence.
- Evolving normal stress raises the ratio on PD13 as given, at both element sizes (250 m: 1.59 / 1.64 against 1.29 / 1.39 fixed). It is not a rule: with ba 2 at 250 m it is the other way
  round (1.46 / 1.55 against 1.56 / 1.61), with sg 2 the 500 m result (1.47 against 1.24) is weaker at 250 m (1.30 / 1.37 against 1.19 / 1.25 fixed), and on PD06 and PD07 the ratio in recurrence is lower.
- PD06 at 250 m, evolving, 2500 yr (too short for the settled ratios, and sens_table.py's means include the first event): FD events at 8.4, 810.7, 1452.8, 1999.9 yr with 29.1, 22.3, 12.8, 14.3 m,
  against 8.3, 809.5, 1463.3, 2047.1 yr with 29.1, 22.8, 12.6, 16.3 m at 500 m. The last interval, 547 yr, is that of the settled 500 m run (551 +- 12), so the small ratio of PD06 is likely to hold.
- PD06 at 250 m, fixed, 2500 yr: FD events at 8.7, 1063.8, 1814.5, 2432.7 yr with 30.4, 27.7, 5.4, 25.0 m, against 8.6, 953.6, 1700.2, 2115.9 yr with 30.4, 24.2, 6.4, 19.3 m at 500 m: the same order of
  events, but from the second on rarer and larger at 250 m. Still in the start-up; the ratio of the fixed case (1.16 / 1.19 at 500 m) is not confirmed. A run to 5000 yr would tell.
- PD06, normal stress evolving: one element, the shallowest of splay 2, sits at the floor of 1 MPa for part of the time (109 to 210 yr), in QD and FD; none on the megathrust (at 250 m one element too, 384 yr;
  in the FD phases up to 12 elements touch it for a moment, places not recorded). PD07, evolving: the shallowest elements of two splays (799 and
  418 of 5000 yr in FD, one of them 228 yr in QD). None with fixed normal stress.
- Resolution (check_2d_resolution.py; wanted h*/h 20, Lambda0/h 3): at 500 m only ba 0.5 and sg 0.5 pass; PD06, PD07 and PD13 have h*/h 14.6, ba 2 7.3, sg 2 7.3 and
  Lambda0/h 2.4. At 250 m ba 2 and sg 2 still miss h* (14.5). 250 m runs of PD07 and a 125 m run of PD13 (evolving, 2000 yr) are running or queued (2026-12-23).

## 6. Normal-stress floor missing in the FD friction solve (found on PD07 at 250 m, 2026-12-23 evening)

PD07, 250 m, normal stress evolving: event 1 did not end. The top element of splay 3 (0-based 1279) flips the sign of its slip rate from step to step (+-0.138 m/s) from 427 s on, while its slip grows by 3e-5 m/s; max V never falls
below -fd_vback.
Cause: a bug in fd_march.c. fd_step_rsf and fd_step_rsf_nl apply -sigma_floor (1 MPa) only to the stored normal stress after the step, not to the normal stress in the friction solve. Where that is tensile the strength has the wrong sign and
pushes with the slip. Evidence: stress and slip rate have opposite signs in 3316 of the 4978 slipping steps of this element, in none of the other 15 stations. (The first explanation, averaging of the second-order step, was wrong:
with -fd_nl 0 the element flips as well.)
- Fix: floor on the normal stress before each friction solve, in both steps. Not yet in src (the slip law is being added there): private copy fd_checks/build_floor, patch floorfix.patch there, binary rsf_solve.floorfix.
- Test running: PD07 250 m event 1 (2d_PD07_sigma_250m_floorfix_e1) and PD07 500 m, 5000 yr (2d_PD07_sigma_500m_floorfix_5000yr), run_floorfix.sh. Until they are done the fix is untested.
- Possibly affected: every FD phase with the warning "normal stress at the floor". PD06 500 m 8 of 10 phases, 250 m 3 of 5; PD07 500 m 8 of 10; PD13 500 m 5 of 6, 250 m 3 of 6; the b - a and sigma variants of PD13 except ba0.5;
  BP3 30 degrees 50 m phase 1 (one element), 100 m phases 3 and 5. By how much is untested. So the FD numbers with evolving normal stress in this file are provisional; those with fixed normal stress are not touched.
- Not explained by this: event 1 of PD06 with evolving normal stress lasts 7418 s (500 m) and 10008 s (250 m) against 2028 s fixed, but that phase never reaches the floor. Open.
