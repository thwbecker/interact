# Cascadia 2-D sections: check of the QD set-ups, and PD13 QD against FD (2026-12-22)

**State 2026-12-28:** the best numbers so far are the settled ones of section 7 (FD/QD in recurrence and slip, normal stress evolving: PD13 1.49 / 1.54, PD07 1.09 / 1.21 to 1.23, PD06 1.07 / 1.18); sections 2, 3, 5 have FD runs with errors found later and are kept as a record.
The comparison set to run next, with the validated program and one resolution for all, is in section 8.

Code: bin/rsf_solve of 2026-12-21 22:51 (-fd_hp_keep, cdh_entry_split). Runs: fd_checks/cascadia (run_pd13.sh, run_pd13_long.sh, check_pd13.sh).
Earlier FD results on these sections (differences of 1 to 4 percent) came from faulty half-plane tables and are superseded.

## Where things stand (2027-01-02)

- **Inertia makes megathrust events larger and rarer.** PD13: FD/QD 1.5 in interval and slip; the gentler sections PD07 and PD06 1.1 to 1.2 (settled cycles, section 7); with rooted splays over 6000 yr 799 against 520 yr, 20 to 21 against 13 m.
- **FD and QD events start at different depths.** After event 1, FD events start at 8 to 13 km, QD events mostly at 25 to 41 km, with splays or without. So the splays are not the cause; the cause is open, and it turns the direction of the rupture around.
- **Splays (section 11)** break in event 1 in both. Later, in its own FD history, no megathrust event breaks them up to 6000 yr; their first own earthquakes are small (FD 5678 yr, QD 5822 yr). FD started from a QD state does break them, at 62.5 m as at 125 m.
  Exchanging states shows that this takes both: an event that starts deep and passes their roots fast, and splays already close to failure.
- **Long runs matter.** QD gets less regular after 6000 yr; PD06 with fixed normal stress needs 12,000 yr to settle. Running: FD with rooted splays from 7200 to 20,000 yr, FD of the megathrust alone to 20,000 yr, QD of both to 50,000 yr.
- **Not validated here:** elastic rock, flat free surface, no topography or fluids, normal stress that grows without limit near the roots; a and b as assumed.

How to run, continue, tabulate, and show (all in `fully_dynamic/subduction2d/`):

| step | script |
|---|---|
| sections, splays, element size | `make_2d_subduction.py`, `make_rooted_splays.py`, `make_active_splays.py`, `coarsen_2d.py`, `check_2d_resolution.py` |
| one run, QD or FD, continues by itself from its checkpoint | `run_case.sh` |
| start from the state of another run | `start_state.py` |
| events: slip per fault, start depth, stress on the splays | `event_table.py` |
| overview figure, QD against FD | `plot_cascadia_overview.py` |
| movie of one event; waves in the rock | `movie_event.py`, `wavefield_2d.py` |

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
- run_cycle is for QD alone. Its sigma variants use -limit_sigma (stress frozen outside 1 to 200 MPa), which the dynamic phases refuse, and -use_hmatrix 4, which they cannot use either: for QD against FD use run_cascadia_cycles.sh, which gives both the same options (-calc_sigma_dot 1 and the floor).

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
(defaults, 100 m; history/fd_2d_validation.md). FD cycle on a dipping fault: first
three events of BP3-FD at 60 degrees, thrust and normal, within about 1 percent in time of sem2dpack's (fd_2d_validation_matrix.md, point 14, 2026-12-26); at 30 degrees event 1 agrees, later events are not settled.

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
follows the tangents and stops on gaps); PD13 is listed the other way and comes out bit for bit as before. The faulty runs (flipped_splays_*) were deleted 2026-12-29.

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
  Lambda0/h 2.4. At 250 m ba 2 and sg 2 still miss h* (14.5). PD07 at 250 m: section 7; PD13 at 125 m was not run.

## 6. Normal-stress floor missing in the FD friction solve (found on PD07 at 250 m, 2026-12-23 evening)

PD07, 250 m, normal stress evolving: event 1 did not end. The top element of splay 3 (0-based 1279) flips the sign of its slip rate from step to step (+-0.138 m/s) from 427 s on, while its slip grows by 3e-5 m/s; max V never falls
below -fd_vback.
Cause: a bug in fd_march.c. fd_step_rsf and fd_step_rsf_nl apply -sigma_floor (1 MPa) only to the stored normal stress after the step, not to the normal stress in the friction solve. Where that is tensile the strength has the wrong sign and
pushes with the slip. Evidence: stress and slip rate have opposite signs in 3316 of the 4978 slipping steps of this element, in none of the other 15 stations. (The first explanation, averaging of the second-order step, was wrong:
with -fd_nl 0 the element flips as well.)
- Fix: floor on the normal stress before each friction solve, in both steps. In src since 2026-12-24.
- Tested: PD07 250 m event 1, no flips up to 693 s (before: every step from 427 s on); PD07 500 m: slip per event changes by 0 to 6 percent, event times by up to 1 percent.
- Possibly affected: every FD phase with the warning "normal stress at the floor". PD06 500 m 8 of 10 phases, 250 m 3 of 5; PD07 500 m 8 of 10; PD13 500 m 5 of 6, 250 m 3 of 6; the b - a and sigma variants of PD13 except ba0.5;
  BP3 30 degrees 50 m phase 1 (one element), 100 m phases 3 and 5. 
- A second defect concerns ALL FD runs of this file, fixed normal stress too: the reflected S-P-S head wave was missing in the half-plane tables beyond the critical angle, i.e. for shallow faults
  (fd_2d_validation_matrix.md, defect 1). PD13 at 500 m with all fixes: recurrence and slip 2 to 4 percent different, the FD/QD ratios nearly the same, single events different. All FD numbers here are being redone (v3_* runs).
- Not explained by this: event 1 of PD06 with evolving normal stress lasts 7418 s (500 m) and 10008 s (250 m) against 2028 s fixed, but that phase never reaches the floor. Open.

## 7. 500 m with all fixes (rsf_solve.v3, 2026-12-24): replaces the FD numbers of PD06, PD07, PD13 above, PD13, PD07 and PD06 evolving checked at 250 m, PD06 and PD07 fixed not run at 250 m with this version

Means over all intervals from the second large event on (the older table above may start later), +- is the spread of single events; QD unchanged.

| section | normal stress | FD recurrence, yr / slip, m | FD/QD | the same count, code before | slip of the events, m |
|---|---|---|---|---|---|
| PD06 | evolving | 593 +- 36 / 14.2 +- 3.7 | 1.11 / 1.15 | 1.07 / 1.14 | 28.2 26.3 9.2 19.8 11.8 17.2 12.5 16.6 12.5 |
| PD06 | fixed | 742 +- 78 / 17.2 +- 7.7 (5 intervals) | 1.20 / 1.20 | 1.09 / 1.09 | 30.1 26.1 5.1 26.3 19.9 16.4 18.5 |
| PD07 | evolving | 605 +- 37 / 15.4 +- 5.2 | 1.13 / 1.20 | 1.07 / 1.16 | 30.1 27.4 8.8 22.0 11.5 19.2 12.4 18.6 |
| PD07 | fixed | 757 +- 63 / 15.9 +- 16.2 (5 intervals) | 1.23 / 1.07 | 1.08 / 1.08 | 32.2 28.7 4.6 36.9 3.8 30.1 4.3 |
| PD13 | evolving | 855 +- 57 / 19.9 +- 1.6 | 1.62 / 1.69 | 1.57 | 18.0 21.5 21.3 20.0 18.5 18.1 |
| PD13, 250 m | evolving | 813 +- 56 / 18.8 +- 1.6 (5 intervals) | 1.54 / 1.59 | | 18.1 21.4 20.1 17.7 17.6 17.8 18.1 |
| PD13, 250 m, events 4 to 7 | evolving | 782 +- 5 / 17.8 +- 0.2 (3 intervals) | 1.48 / 1.51 | | settled |
| PD13 | fixed | 775 +- 27 / 18.2 +- 1.9 | 1.30 / 1.37 | | 16.4 15.8 19.5 16.9 20.1 16.8 19.9 |
| PD13, 250 m | fixed | 773 +- 26 / 18.2 +- 1.8 (5 intervals) | 1.29 / 1.37 | | 16.5 15.9 19.4 16.9 19.9 16.9 19.9 |

- PD13 with fixed normal stress is converged: 500 and 250 m give the same seven events, times within 12 yr over 4540 yr, slip within 0.2 m, large (20 m, after 800 yr) and small (17 m, after 750 yr) in turn; QD has one size (598.3 yr, 13.25 m).
- PD13 with evolving normal stress needs three large events (to about 2600 yr) before it repeats; 500 and 250 m go to the same size (18.1 against 17.8 m), 500 m one event later, its last interval 796 yr
  against 782. The FD/QD ratio of the settled cycle is therefore about 1.5, not the 1.62 / 1.69 of the mean over the start-up; every ratio in this table other than that row contains start-up events.
- With the head wave large and small events alternate on PD06 and PD07; with fixed normal stress on PD07 fully (about 30 and 4 m), before the slips settled at 17 to 18 m. With evolving normal stress PD07 does the same at 250 m up to event 4 (below); the rest is
  open: on BP3 at 30 degrees whether an event near its limit stops depends on the element size (100 or 50 m), and mean recurrence moves by 10 percent from 200 to 100 m.
- The long phases (up to 11000 s) are afterslip: max V falls as 1/t from 1.7e-3 to 1e-4 m/s without oscillation. The long first event of PD06 (10186 s) was not looked at separately.
- **How robust is PD13? (2026-12-24, fd_checks/ens_cas, stats.py)** 500 m, evolving, 8000 yr, eight steps from 0.44 to 0.54 dx / cs (11 ranks): events 1 to 3 alike (within 10 yr), later ones drift apart (111 yr at event 4, 253 at event 10).
  Settled cycle (events 5 on): 790 +- 14 yr and 18.1 +- 0.6 m over the runs, FD/QD 1.49 +- 0.03 and 1.54 +- 0.05 (QD 529 yr, 11.8 m, periodic; its second event at 542.0 to 542.7 yr with 500, 250 and 25 m).
  Fixed normal stress, four steps (0.46, 0.48, 0.52, 0.54): the sequences do repeat, 11 events within 7 yr and 0.1 m, 775.3 +- 0.3 yr, 18.42 m, FD/QD 1.30 / 1.39. So on PD13 the sequence is sensitive with evolving, not with fixed
  normal stress; why was not tested. The +- are the spread over time steps only, they hold no error of the element size or of the model. PD07 and PD06, evolving, steps 0.46 to 0.54 (same program, 5000 yr): the sequences repeat, unlike PD13;
  large and small events in turn, taken in pairs from event 5 on: PD07 583 to 586 yr, 15.5 to 15.6 m, FD/QD 1.09 / 1.21 to 1.22; PD06 572 to 574 yr, 14.6 m, 1.07 / 1.18. These settled numbers replace the 1.11 / 1.15 and 1.13 / 1.20 of the table, which contain start-up events; 500 m only, 250 m stops before event 5 (PD07 at 250 m to 4500 yr running since 2026-12-24). With 0.46 and 0.54 added (five steps) the ratios stay the same. On PD07 events 2 to 4 with 0.48 and 0.52 at 500 m
  (842 to 843, 1520 to 1521, 2112 yr) are closer in time to 250 m at 0.50 (846.1, 1521.1, 2111.0) than 500 m at 0.50 is (835.8, 1512.2, 2102.1); in slip of events 3 and 4 they are not (8.2 to 8.6 and 22.3 to 22.9 m against 9.3 and 21.3; 0.50: 8.8, 22.0).
- **PD07 at 250 m, evolving (2026-12-24, v3, 2500 yr):** the same four events as at 500 m: 12.1, 846.1, 1521.1, 2111.0 yr against 11.8, 835.8, 1512.2, 2102.1; slip 30.1, 27.6, 9.3, 21.3 m against 30.1, 27.4, 8.8, 22.0. The small third event
  and the alternation after it are therefore not an effect of the 500 m elements, as far as event 4; the later, slowly weakening alternation (11.5 19.2 12.4 18.6 m) is known at 500 m only. The run stops inside the start-up, so it gives no
  settled FD/QD ratio. Event 1 now ends (2218 s), the floor fix holds at 250 m. Longer run (2026-12-25): events 5 to 7 at 2709.2, 3302.2, 3870.6 yr with 11.9, 18.8, 12.6 m, event 8 starts at 4464.7 yr (cut off there to free the host, repeated from 4461 yr: ens_cas/PD07_250_ev8); 500 m, steps 0.46, 0.48, 0.52, 0.54: 2720 to 2730, 3311 to 3319, 3884 to 3899, 4478 to 4493 yr, 10.9 to 11.3, 19.2 to 19.8, 12.1 to 12.4 m.
  Settled pair, events 5 to 7: recurrence 580.7 yr, slip 15.7 m, FD/QD 1.09 / 1.23 (500 m: 583 to 586 yr, 15.5 to 15.6 m, 1.09 / 1.21 to 1.22), so the settled ratio of PD07 holds at 250 m. Event 8 (2026-12-26, repeated from the 4461 yr state): 4464.7 yr, 18.3 m; with it the pair of events 7 and 8 gives 581 yr and 15.5 m, the same.
- **PD06 at 250 m, evolving (2026-12-25, v3, 2500 yr):** the same four events as at 500 m: 8.4, 838.7, 1509.1, 2089.8 yr with 28.2, 25.9, 10.1, 18.4 m. Five time steps at 500 m give 8.3, 830.6 to 837.9, 1499.4 to 1510.0,
  2084.1 to 2093.8 yr with 28.2, 26.1 to 26.3, 9.2 to 10.1, 18.5 to 19.8 m: from their mean the 250 m slips differ by -1, +5 and -4 percent (events 2 to 4), against the 500 m run at the same step (0.50) by -1, +10 and -7 percent.
  Event 1 lasts 9443 s here too. As for PD07 the run stops before the settled part (event 5 on), whose FD/QD ratio is known at 500 m only. The normal stress sits at the floor on up to 14 elements during events 2 to 4.

## 8. The comparison set (started 2026-12-29 08:31)

What: PD13, PD06, PD07; normal stress fixed and evolving; QD and FD from the same inputs and options; 250 m; 5000 yr: 12 runs. New against section 7: one program (with the fixes below) and one resolution for all, the start file of PD13 with the corrected splay (section 1),
the default step 0.52, 250 m for the settled part of PD06 and for fixed stress on PD06 and PD07, which were known at 500 m only.

| check before the start | result |
|---|---|
| resolution at 250 m (check_2d_resolution.py) | no element below Lambda0/h 3 or h*/h 20 on any section |
| whole chain (inputs, QD, FD, events, figures) | PD13 evolving at 500 m, 1000 yr; fixed and evolving at 1000 m, 700 yr: complete |
| normal stress of finished runs against the exact statics of their own slip (fd_checks/floor_test) | QD, 500 m, 5000 yr: to 1e-4 MPa everywhere but one splay element that had been at the floor (0.8 MPa). FD: 0.001 MPa rms per event, largest 0.005 (500 m) and 0.010 MPa (250 m) at one place near 35 km, adding up to 0.03 and 0.07 MPa after 6 and 7 events, not changed by window, compression, tail or hand-back settings. Cause found 2026-12-29: neighbours offset by less than 1e-6 of an element length were laid out as one straight run, which lost their small kinks on the nearly straight deep part; with the elements as given (in src since 2026-12-29 17:33) 0.0002 MPa instead of 0.005 (PD13, 500 m, one event; static check of In 5e-16 instead of 1.3e-6). The runs of this set have the error; its effect on a cycle is being tested (fd_checks/cascadia_poly). Two to four of the shallowest splay elements off by up to 3.4 MPa (floor) |
| shear stress after an event against exact statics | 0.0001 to 0.002 MPa |
| floor: QD forgets what the floor held up, a dynamic phase remembers it | tested on PD06 and PD07, evolving, 500 m, 5000 yr, FD with either rule (fd_checks/cascadia_prep/PD0*_fl0, _fl1; same first two events). Means over events 5 to 8: slip +0.1 and +0.6 percent, interval +0.2 and +0.3 percent with forgetting. Single events: 5 and 4 percent at event 3, up to 3 percent at event 4, 1.4 percent or less in slip and 1.1 percent or less in interval from event 5 on. So it does not decide the settled ratios (1.07 to 1.22); not tested at 250 m, nor in QD with the remembering rule |

Run: `fd_checks/cascadia_250/run_set.sh` from the repository root, three queues of 12 ranks (36 cores), about 18 to 20 h on walter (from the times of the v3 runs: PD06 and PD07 evolving about 18 h each, PD13 2.4 h; fixed stress is faster now, see below). Output fd_checks/cascadia_250/, summaries cascadia_cycles_250m_*.txt.
Program: fd_checks/cascadia_250/rsf_solve, built from fd_prep_20261228.patch: phases with fixed normal stress no longer sum the normal-stress history (PD13, 500 m: 33 instead of 92 s per event, the same result bit for bit).

How to read the results: compare settled cycles only (from event 5 on for PD06 and PD07, from event 4 for PD13; large and small events taken in pairs); QD has one event size. On PD13 with evolving stress single events after the third depend on the time step (section 7), so only means count, +- 0.03 to 0.05 in the ratios.
Not covered by any check: dips below 15 degrees against another code (the megathrust dips 2 to 25 degrees; the tables there are checked against the exact integral), touching splays, yielding, stronger weakening.

Results, 250 m, 5000 yr (2026-12-30, all 12 runs complete). Settled part, FD in whole pairs where large and small events alternate:

| section, normal stress | QD slip, interval | FD slip, interval | FD/QD slip, interval | FD events used |
|---|---|---|---|---|
| PD13 fixed | 14.70 m, 598 yr | 20.4 m (18.8 and 22.0 in turn), 772 yr | 1.39, 1.29 | 4 to 5 |
| PD13 evolving | 13.08 m, 529 yr | 19.7 m, 783 yr | 1.51, 1.48 | 4 to 6 (interval 4 to 7) |
| PD06 evolving | 14.78 m, 535 yr | 17.3 m (15.0 and 19.7 in turn), 571 yr | 1.17, 1.07 | 5 to 8 |
| PD07 evolving | 14.84 m, 535 yr | 17.8 m (14.1 and 21.5 in turn), 577 yr | 1.20, 1.08 | 5 to 6 |
| PD06 fixed | 17.22 m, 616 yr | not settled in 5000 yr: 32.1, 5.9, 31.8, 26.5, 7.3 with 3.1, 31.3 m | none | |
| PD07 fixed | 17.30 m, 617 yr | not settled for certain: 30.4, 6.2, 31.5, 23.2, 20.4, 21.5 m after event 1; last intervals 747 and 719 yr | none (last three events alone about 1.25, 1.2) | |

PD06 and PD07 evolving agree with the settled 500 m ratios of section 7 (1.18, 1.07 and 1.21 to 1.22, 1.09), so the settled ratios hold at both element sizes. They rest on one or two pairs of events. The alternation is there at both sizes; QD has one event size on every section.
PD07 fixed is different at the two sizes: at 500 m 28.7, 4.6, 36.9, 3.8, 30.1, 4.3 m in turn, at 250 m the small events stop after event 3. So with fixed normal stress the FD sequences of PD06 and PD07 are not converged and give no ratio; longer and finer runs would be needed.
Longer runs, 500 m, 20000 yr (fd_checks/close2d/fix_PD06_500_a, fix_PD07_500_a, fixed_eval.py; 2026-12-31): both sequences do settle, but not in 5000 yr. PD06: from about 5000 yr on two sizes in turn that slowly approach each other (22.0 and 19.9 m at first, 21.3 and 20.5 m at the end),
intervals 719 and 724 yr at the end; after 5000 yr 722.0 yr and 20.9 m against 616.0 yr and 17.22 m in QD: FD/QD 1.17 / 1.21. PD07: a pattern of four events that repeats every 3024 yr (43.0, 4.4, 34.6, 5.1 m; 649, 779, 789, 808 yr); mean interval 756 yr against 616.4 yr in QD: 1.23.
These are ratios at 500 m only: PD07 at 250 m had no small events after event 3 in 5000 yr. no ratio is to be quoted as converged.
250 m, 12000 yr (fix_PD0*_250_a, 2026-12-31): the two cases swap their behaviour. PD07 settles to one interval, 721.3 yr, 21.0 m (two sizes in turn, 20.1 and 21.8 m); PD06 stays irregular, events from 4 to 42 m, mean interval 707 yr.
So with fixed normal stress neither case keeps its sequence when the element size changes. Test with changed time steps, 500 m, 20000 yr (-fd_cfl 0.50 and 0.54 instead of 0.52; fix_PD0*_500_c0.50, _c0.54; 2027-01-01):
PD07: the same four-event pattern to event 7 in all three, then both changed runs leave it (by about 7000 and 11000 yr) and settle to two sizes in turn: 20.1 / 21.9 m, 720 / 726 yr (0.50) and 20.2 / 21.7 m, 720 / 725 yr (0.54), as at 250 m (20.1 / 21.8 m, 719 / 724 yr). Only the run with 0.52 stays in the four-event pattern to 20000 yr.
PD06: 722.0, 721.8, 722.2 yr and 20.91, 20.90, 20.93 m after 5000 yr for 0.52, 0.50, 0.54.
So for PD07 both patterns occur with identical input and a change of 4 percent in the time step selects one. Three of four runs of PD07 and all three of PD06 at 500 m end near 722 yr and 21 m; FD/QD of the interval 1.17 for that state. Before it, intervals of 290 to 1000 yr: a mean from a fixed start year mixes the two (PD07, 0.50: 697 yr).
Open: PD06 at 250 m, irregular to 12000 yr; runs to 20000 yr with -fd_cfl 0.50 and 0.54 going (fix_PD06_250_c0.50, _c0.54).
During FD events of PD06 and PD07 evolving 3 to 15 elements are at the floor of the normal stress (held up by up to 22 MPa); the effect of the floor value is tested below.
Test of the floor value, PD06 and PD07, evolving, 500 m, 5000 yr, FD, one program, 0.1, 1 and 5 MPa (fd_checks/cascadia_prep/floor3.sh, PD0*_f100000, _f1000000, _f5000000; values read back from run.log). PD06, 2026-12-31, phases 6 to 9: mean slip 14.52, 14.52, 14.51 m, mean interval 582.2, 582.4, 581.2 yr at 0.1, 1, 5 MPa; without a floor in practice (1 Pa) 14.52 m, 580.1 yr. Single events up to 3.5 percent apart in slip in phase 4 (9.25 to 9.58 m), 1.1 percent or less from phase 6 on. So the floor value does not matter for the settled cycle of PD06, although it holds up to 28 MPa on up to 9 elements during events. PD07, same phases: mean slip 15.42, 15.41, 15.40 m, mean interval 594.9, 595.3, 596.4 yr at 0.1, 1, 5 MPa (1 Pa: 15.40 m, 599.6 yr); single events up to 4.5 percent apart in slip in phase 4 (7.96 to 8.32 m), 1.5 percent in phase 6, 0.5 percent or less from phase 7 on. Same conclusion for PD07. Tested at 500 m only. A first set (PD0*_floor*Pa) is void as a test of 1 against 5 MPa: -sigma_floor takes Pa and was given 0.1, 1 and 5, so these runs had practically no floor. The same mistake was in the splay runs fd_f0.1 and fd_f3 (125 m), restarted as fd_f1e5 and fd_f3e6; the QD splay runs (qd_f*) and the 15 degree runs (floor15) had the right values.

## 9. Two simple cases, QD by default and FD with one flag (2026-12-29)

`subduction2d/run_cascadia_case.sh megathrust|splays [rsf_solve options]`: PD13 at 250 m, normal stress evolving, 5000 yr; without an option QD, with `-fd_mode 1` the same command with dynamic earthquakes. The megathrust elements of the two cases are identical (815; the splays add 89, all velocity strengthening).
Figure: `subduction2d/plot_cascadia_cases.py fd_checks/cascadia_cases` (geometry.png). Runs in fd_checks/cascadia_cases, FD running.

Results of the two cases (2026-12-29, PD13, 250 m, evolving normal stress, 5000 yr; fd_checks/cascadia_cases). QD repeats regularly, FD does not quite; FD means over events 5 to 7:

| case | QD interval, slip | FD interval, slip | FD/QD |
|---|---|---|---|
| megathrust alone | 528.3 yr, 13.07 m | 779.1 yr, 19.65 m | 1.47, 1.50 |
| with splays | 528.6 yr, 13.08 m | 782.9 yr, 19.83 m | 1.48, 1.52 |
| with splays, corrected geometry (cascadia_poly) | | 790.4 yr | 1.50 |

Slip is the mean over the megathrust. The splays, all velocity strengthening, slip 0.01 to 0.14 m in event 1 and a few mm in the settled events. Only 7 FD events, 250 m only: convergence of the cycle not tested for these two cases.
Geometry error of section 8: event 1 unchanged (0.01 percent), later events differ by up to 3.3 percent in slip and 1.9 percent in interval, the last onset by 14 yr. Control: the corrected geometry with -rtol 5e-6
instead of 1e-5 differs from the corrected run by up to 5.3 percent in slip, 1.5 percent in interval and 26 yr in onset. So the geometry error cannot be told from the sensitivity of the later events to any small change.
Means of events 5 to 7 with splays: 782.9 (old geometry), 790.4 (corrected), 786.9 yr (corrected, rtol 5e-6); FD/QD 1.48 to 1.50. Single FD events of these runs are good to a few percent only: compare means.
Megathrust alone with the corrected geometry: events 2 to 7 all slip more, by 0.04 to 1.8 percent, mean interval 784.1 instead of 779.1 yr (FD/QD 1.48), last onset 25 yr later. No control with another tolerance was run for it.

Cumulative moment against the loading (`subduction2d/plot_cascadia_moment.py`; fd_checks/cascadia_cases/moment.png, moment.txt): QD and FD release the same moment in the long run, that of the loading, mu sum(vpl ds) =
2.315e14 N m/m per yr (all slip, whole cycles, QD 1.000 and 1.001, FD 1.009 and 1.005 of it for the megathrust alone and with splays). Earthquakes (above 1e-3 m/s) carry 65 percent in QD and 68 percent in FD, the rest is creep. Before each event the sum of
all slip is back at the loading line, to about 1 percent of an event's moment in QD, up to 7 percent at FD events 2 and 3, 1 percent later; FD overshoots the line by 0.12e18, QD by 0.08e18 N m/m, and so waits longer.

**The splays of the given inputs are no test of splay rupture (Thor, 2026-12-29).** Their loading is zero (rsf_vpl.in) and on PD13 they are velocity strengthening everywhere: they release their initial stress in and just after
event 1 and then stay. In the 250 m set the splays of PD06 and PD07, up to 43 percent velocity weakening, do the same (a few cm at most after event 1; exception PD07 FD evolving, event 2: 1.2 and 1.7 m on two splays, from their initial stress).

## 10. Splays triggered by the megathrust (test case, 2026-12-29)

Case `active` of run_cascadia_case.sh, inputs by `subduction2d/make_active_splays.py`; runs in fd_checks/cascadia_active. PD13, splays with a 0.010, b 0.015 (chosen, not from data) and no slip rate of their own (Thor: they should be
triggered by the megathrust, not loaded individually; first runs with 0.1 of the plate rate on each splay were dropped).

Weakening alone is not enough (r0_*, slip distance 5, 1, 0.5 cm, QD 5000 yr): each event raises the shear stress on the splays by 3 to 8 MPa on average, friction of splay 1 from 0.44 to 0.58, and the locked time before the next takes it away again. They break in event 1
and never after. Reason: the backslip term -K vpl is the opposite of the long-term slip of the megathrust, so its net effect on the splays is zero in every cycle.
Remedy: rsf_stress_rate.in (option -rsf_stress_rate_file, QD and FD), on the splays only: the stress rate of the megathrust and its straight deep continuation (5000 km) sliding at the plate rate. The splays then feel the actual slip of the megathrust.
Net stress per m of plate motion on splays 1, 2, 3, 4: shear 0.032, 0.035, 0.027, 0.068 MPa, normal 0.008, 0.013, 0.010, 0.063 MPa (compression); changing the dip of the continuation by 10 degrees changes this by 3 percent or less, a length of 1000 instead of 5000 km by about
10 percent. It comes from the bends of the megathrust; the same term on the megathrust itself is left out, as in every backslip run. Linear elastic: this stress grows for ever unless the splays slip.

QD, 20000 yr:

| slip distance | elements megathrust / splays | splays after event 1 |
|---|---|---|
| 5 cm (m_dc05) | 250 / 250 m | no earthquakes; slow slip after each megathrust event |
| 1 cm (m_dc01) | 250 / 100 m | 11 earthquakes on splays 1 to 3 (5, 4, 2), 0.2 to 0.7 m, ten of them 2 to 37 yr after a megathrust event, one 84 yr after (and 82 yr after another splay); none during one (at most 1 mm) |

With 125 m throughout (m_dc01_h125, QD, 20000 yr) the same 11 splay earthquakes on the same splays, times within 5 yr, slip within 0.04 m. Interval of the megathrust 529 yr as before.
FD, 5 cm, 6000 yr (m_dc05/fd_mpi, 8 events, 2026-12-29). Slip on the splays during each megathrust event, events 3 to 8: mean at most 3.7 mm, largest element 11 to 67 mm on splays 1 to 3, none on splay 4; QD in the same time mean at most 1.8 mm, largest element up to 19 mm.
Only event 2 (after 884 yr) moves all four: largest element 0.08, 0.16, 0.17, 0.20 m, mean 0.006, 0.018, 0.025, 0.157 m; up to 5 elements were at the floor of the normal stress (1 MPa) then, in no later event. It is part of the run-in and not a result for the settled cycle.
As in QD the larger part of the splay slip comes after the event: 13 to 262 mm (splays 1 to 3, mean, until the next event, from event 4 on), QD up to 114 mm. Megathrust: 20.1 to 20.5 m every 792 to 798 yr (events 4 to 8; QD 13.1 m, 529 yr), all slip 1.006 of the loading.
Not a like for like comparison of the splays: the splay stress is still building up over 6000 yr in both.
Correction to the QD, 5 cm row above: "no earthquakes" holds for the mean slip, but parts of splays 1 and 3 do move fast with the megathrust, 1e-4 to 2e-3 m/s and up to some cm, splay 1 above the event threshold of 1e-3 m/s from the event at 11656 yr on.
FD, 1 cm (125 m throughout, since FD needs element sizes within 25 percent), 6000 yr, running. In its slow part the normal stress reaches the floor on 3 to 4 elements (569 yr on).
Floor of the normal stress, QD, 1 cm (m_dc01, 20000 yr): the lowest normal stress is 1.6 MPa, so 0.1 and 1 MPa give the same run, 11 splay earthquakes. With 3 MPa the first three stay the same, later ones shift: 12 in all, other times and splays after 9556 yr. The later splay sequence is thus sensitive to the shallow normal stress; compare counts and sizes, not single events.
The FD run does reach 1 MPa between events, so the floor has to be varied there too (open, untested).
FD, 1 cm: the first run stopped during event 2 (805 yr) on 2026-12-30 02:17, not by our code (fd_2d_best_practices.md, MPI ports); repeated from the start on walter, 24 ranks.
FD, 1 cm, floor 1 MPa, 125 m, to 6000 yr (done 2026-12-31): no splay earthquake after event 1; QD has two by then (4252 and 5871 yr, 3 and 38 yr after a megathrust event) and nine more to 20000 yr. Event 1 releases twice as much on the splays in FD (1.36e15 against 0.69e15 N m/m), so they start
the settled cycles with different stress; that this is why FD has none is not tested, nor whether they come after 6000 yr. After event 1 the splays release 0.08e15 (FD) and 0.36e15 N m/m (QD). Splay slip during FD events 2 to 8: mean at most 9 mm. Megathrust interval from event 3 on: 803 yr (events 6 to 8: 795 yr), QD 528 yr. One element size in FD (125 m).
The runs with the floor at 0.1 and 3 MPa were stopped at 800 yr on 2026-12-31 for the runs of section 11: the effect of the floor on triggered splays is untested in FD.
Figure of the megathrust alone, the PD13 splays and the rooted splays (section 11), QD and FD, with the net moment of each splay and the moment from the absolute value of slip: `subduction2d/plot_cascadia_overview.py`, fd_checks/cascadia_active/overview.png and .txt.

## 11. Splays rooted at the megathrust (test case, 2026-12-31)

Why: the PD13 splays end 2 to 3 km above the megathrust. In the picks of PD06 all ten splays end within 0.25 km (vertically) of the interface, of PD07 six of ten and one just below it; make_faults_cascadia.py cuts them back to 0.5 km. Geometry approved by Thor
from a draft (fd_checks/cascadia_rooted/draft.png): PD13 megathrust unchanged, splays 1 and 2 dip landward (20 to 35, 22 to 38 degrees, roots at 4.9 and 6.7 km depth), splay 3 dips seaward (36 to 42 degrees, root at 8.4 km), all 0.25 km from the megathrust.
Inputs: `subduction2d/make_rooted_splays.py`, then make_active_splays.py (a 0.010, b 0.015, slip distance 1 cm, loading by the slip of the megathrust alone); runs fd_checks/cascadia_active/r_g<gap m>_h<element m>, summary rooted.py.
Net long-term stress per m of plate motion, shear on splays 1, 2, 3: +0.025, -0.004, -0.049 MPa (positive: thrust), normal +0.011, -0.016, +0.002 MPa.

QD, 125 m, 20000 yr, floor 1 MPa (preliminary):

| gap | megathrust interval, 500 to 5600 / 6000 to 13000 / 13000 to 20000 yr | own earthquakes of splay 1 / 2 / 3 | delay after the last megathrust event |
|---|---|---|---|
| 0.5 km | 522 / 522 / 587 yr | 4 / 2 / 0 | 8 to 45 yr |
| 0.25 km | 520 / 621 / 587 yr | 4 / 3 / 0 | 3 to 93 yr |
| 0.125 km (one element) | 638 / 619 / 578 yr | 5 / 3 / 0 | 1 to 39 yr |
| PD13 splays, for comparison | 529 / 531 / 536 yr | 11 on splays 1 to 3 | |

Splays 1 and 2 (landward) break on their own, in thrust sense, up to 1.8 m, years to decades after a megathrust event, never during one after event 1 (5 mm at most). Splay 3 (seaward) has no earthquake of its own; it slips during megathrust events, backwards (normal sense), up to 0.29 m on
average per event, 3.3 to 3.4 m in all. That is the sense the slip of the megathrust loads it in, opposite to the thrusts of PD06 and PD07; so in this elastic model slip of the megathrust alone does not explain those.
The megathrust cycle depends on the gap: its normal stress next to the root of splay 1 drops by 10, 18, 32 MPa in 5000 yr (0.5, 0.25, 0.125 km). It grows with time since nothing relaxes it. So the time from which the interval of the megathrust changes (520 to about 600 yr) is not a converged result.
At the floor for short times: 3 to 4 of the shallowest elements of splay 1, and 24 elements of splay 3, 0 to 2 percent of the time.
Resolution (gap 0.25 km; fd_checks/cascadia_rooted/res.py): cohesive zone (9 pi / 32) mu / (1 - nu) Dc / (b sigma) over element size at the normal stress reached, smallest value: 125 m: megathrust 14, splays 1 and 2 3.4, splay 3 3.8 at the start, 3.1 at
5000 yr, 2.6 at 10000 yr, 2.1 at 20000 yr (its normal stress grows to 94 MPa). 62.5 m: 29, 6.9, and 7.5 falling to 4.6 at 15000 yr. So 125 m is marginal on the splays, for FD above all.
QD, 62.5 against 125 m, 20000 yr: 35 megathrust events and 4 / 3 / 0 splay earthquakes in both, mean interval from event 3 on 577.3 against 577.5 yr. The same order of splay earthquakes to 16000 yr, megathrust events within 20 yr, slip within about 6 percent; splay slip within about 10 percent
but for splay 1 at 13100 yr (1.05 against 1.40 m). After that the last earthquake of splay 1 comes at 16667 (0.79 m) against 17227 yr (0.61 m): counts and sizes hold, the date of a single late splay earthquake does not.
QD against FD (running, 2026-12-31): (A) FD cycles, 125 m, 6000 yr (r_g250_h125/fd_mpi); (B) one sequence from one state, that of the 62.5 m QD run at 9283 yr (start_state.py; e_g250_h125, e_g250_h62): megathrust event, then splay 1 3.4 yr later,
FD at 125 and 62.5 m; (C) FD at 62.5 m of event 1 (r_g250_h62/fd_mpi), against A. Control of B in QD: megathrust 15.450 (125 m) and 15.444 m (62.5 m) against 15.443 m of the run it starts from, splay 1 1.152 and 1.146 against 1.146 m, onsets within 0.06 yr.
B, FD at 125 m (2026-12-31, PRELIMINARY: 125 m is marginal on the splays, 62.5 m is running): megathrust event at the same time as in QD (9293.20 yr), but splays 1 and 2 break in it; no splay earthquake of their own in the 190 yr after (QD: splay 1, 3.4 yr later, 1.15 m).
Mean slip, FD / QD: megathrust 25.4 / 15.4 m, splay 1 4.3 / 0, splay 2 6.6 / 0, splay 3 -0.40 / -0.09 m. Peak slip rate at the megathrust under the roots of splays 2 and 1 at 147.4 and 151.8 s after the switch, on splay 2 from 149.7 to 151.3 s, on splay 1 from 155.0 to 157.3 s.
Not tested yet: (1) element size; (2) the start state comes from QD, where the splays have been loaded without breaking with the megathrust since event 1; an FD history leaves them with other stress. Run A tests that to 6000 yr.
Floor of the normal stress, B at 125 m, one event, values read back from run.log (2027-01-01): 0.1, 1, 5 MPa give megathrust 25.417, 25.414, 25.409 m, splay 1 4.325, 4.323, 4.311 m, splay 2 6.651, 6.649, 6.635 m, splay 3 -0.400, -0.396, -0.392 m (up to 26, 29, 39 elements at the floor, held up by at most 9.7, 10.5, 13.7 MPa).
So the floor value does not decide whether the splays break. Tested for this one event at 125 m and the 20 yr after it, not over cycles.
Other start states and gaps, FD at 125 m from QD states, one megathrust event and about 100 yr after it (2027-01-01, PRELIMINARY as B; fd_checks/cascadia_active/s*, event_table.py). Mean slip in m, FD / QD:

| start, gap | event | megathrust | splay 1 | splay 2 | splay 3 |
|---|---|---|---|---|---|
| s1581, 0.25 km | 1591 yr | 21.2 / 12.8 | 1.9 / 0 | 2.1 / 0 | -0.02 / -0.005 |
| B, 0.25 km | 9293 yr | 25.4 / 15.4 | 4.3 / 0 | 6.6 / 0 | -0.40 / -0.09 |
| s5739, 0.25 km | 5749 yr | 21.3 / 12.8 | 4.0 / 0 | 3.5 / 0 | -0.16 / -0.04 |
| s9436, 0.5 km | 9446 yr | 21.4 / 12.9 | 3.6 / 0 | 5.6 / 0 | -0.34 / -0.06 |
| s9535, 0.125 km, during the megathrust event | 9545 yr | 23.5 / 15.9 | 0.001 / 0 | 0.000 / 0 | -0.20 / -0.11 |
| s9535, after it | 11 h and 5.7 yr later | 0.04 / 0 | 2.9 (11 h) / 0 | 1.1 (5.7 yr) / 0 | -0.01 / 0 |

Run A (the history of FD itself), first four events: event 1 (17.9 yr) 21.2 / 5.4 / 4.4 / -0.002 m, event 2 (866 yr) 21.4 / 0.016 / 0.002 / -0.005 m, event 3 (1671 yr) 19.8 / 0.006 / 0.000 / -0.014 m: in events 2 and 3 the splays do NOT break, nor by themselves up to 2469 yr. QD does not break them in this period either: 0.003 m at most in its events 2 to 12 (550 to 5749 yr), the first earthquake of a splay by itself is at 5822 yr. So up to 2469 yr both agree on quiet splays after event 1; the difference, if there is one in cycles, can only come later.
Event 4 of run A (2469 yr): 21.0 / 0.001 / 0.000 / -0.025 m, no splay rupture either.
FD from the QD state at 1581 yr (s1581, done 2027-01-01) does break both, at about the same model time at which run A does not (event 3, 1671 yr): so it is the stress on the splays, left by the earlier events, and not the time, that differs. Mean of shear over normal stress about 10 yr before the event, splay 1 / 2:
QD at 1582 yr 0.40 / 0.54 (breaks in FD); run A before events 2, 3, 4: 0.19 / 0.37, 0.23 / 0.41, 0.27 / 0.43 (do not break), rising from event to event. Consistent with FD events unloading the splays more; that the stress level alone decides is not tested.
s9535 (gap 0.125 km, one element; finished 2027-01-01): the splays do not break DURING the megathrust event (peak slip rate 3e-4 and 1e-6 m/s), but splay 1 breaks by itself about 11 hours later (FD phase 2, mean slip 2.9 m, up to 7.3 m/s) and splay 2 5.7 yr later (FD phase 3, 1.1 m, up to 3.1 m/s).
QD from the same state breaks neither in the 98 yr after the event. (An earlier version of this note, written after phase 1 only, said that the splays do not break in this case; that held for the megathrust event alone.)
Its stress ratio before the event, 0.50 / 0.52 (event_table.py), is higher on splay 1 than in s1581 (0.40 / 0.54), where both break during the event. So the mean stress ratio does not decide by itself whether the splays break with the megathrust or later.
What does is open: the gap, the stress along the splays and near the roots, and the element size (the gap is one element here) are not separated by these runs.
In all five cases FD breaks both splays within 6 yr of the megathrust event from a state left by QD, four times during the event and once after it; QD breaks neither during it;
Event 4 of the QD cycles with the other two gaps (done 2027-01-01, 125 m, PRELIMINARY as B; FD / QD mean slip in m, both splays break DURING the event):
s1578, gap 0.5 km (1588 yr): megathrust 21.4 / 12.9, splay 1 2.0 / 0, splay 2 2.2 / 0, splay 3 -0.02 / -0.005; s1924, gap 0.125 km (1934 yr): 25.1 / 15.3, 3.1 / 0, 2.5 / 0, -0.04 / -0.009. So at the same event number all three gaps break the splays: the gap does not by itself explain s9535.
Run A, events 5 and 6 (3272, 4069 yr): splays 0.000 m, no rupture either.
Where the megathrust event starts separates all cases so far (event_table.py; depth of the fastest megathrust element when it first passes 1e-6 m/s):
splays break during the event: 20.8 (run A event 1), 24.3 (B), 26.2 (s1924), 27.4 (s5739), 28.1 (s1581), 37.7 km (s1578); they do not: 9.5, 11.6, 8.2, 11.8, 9.7 km (run A events 2 to 6), 8.4 km (s9535).
In the first group the rupture passes the splay roots (4.9 and 6.7 km) updip, mean of the peak slip rate within 3 km of them 3.6 to 7.5 m/s; in the second it starts near them and the rate is 0.7 to 2.0 m/s, at about the same slip.
This is a correlation in 12 events; the cause was tested by exchanging states (2027-01-02, 125 m, start_state.py --splays):

| megathrust from | splays from | start of the event | rate under the roots of splays 1, 2 | slip megathrust, splay 1, splay 2 |
|---|---|---|---|---|
| QD, 1581 yr | QD, 1581 yr (s1581) | 28.1 km | 6.7, 5.9 m/s | 21.2, **1.92, 2.11 m** |
| QD, 1581 yr | FD, 1661 yr (swB) | 28.1 km | 6.7, 5.9 m/s | 21.1, 0.33, 0.03 m |
| FD, 1661 yr | QD, 1581 yr (swA) | 11.6 km | 1.4, 0.7 m/s | 19.8, 0.004, 0.001 m |
| FD, 1661 yr | FD, 1661 yr (a1661, control; same slip as event 3 of run A) | 11.6 km | 1.4, 0.7 m/s | 19.8, 0.006, 0.000 m |

So both are needed: the deep start and the stress on the splays. Why the FD sequence starts its events shallow and the QD one mostly at depth is open.
swB (done 2027-01-02, 125 m): QD megathrust of 1581 yr, splays of run A at 1661 yr. The event starts at 28 km, passes the roots at 6.7 and 5.9 m/s as in s1581, megathrust 21.1 m, but the splays slip only 0.33 (at most 0.96) and 0.03 m, against 1.92 and 2.11 m in s1581. So with the same megathrust rupture the stress the splays start with decides: a deep start is not sufficient.
Element size, B at 62.5 m (done 2027-01-02, 32 ranks of theo3, 38.6 h), 62.5 / 125 m: megathrust 25.41 / 25.41 m, splay 1 4.46 / 4.32, splay 2 6.62 / 6.65, splay 3 -0.395 / -0.396 m; peak slip rate on splay 1 12.5 / 11.2, splay 2 9.7 / 8.8 m/s. One event, no splay earthquake in the 190 yr after it, in both.
So 125 m is sufficient for the slip in this event (3 percent on splay 1), not for the peak slip rate on the splays (10 to 12 percent). That splays break in B is not an effect of the element size. A case with quiet splays at 62.5 m is running: run A from 1661 yr (a1661_g250_h62); then C.
Run A finished (2027-01-02, 125 m, 6000 yr, 24 ranks of walter, 37.4 h): 8 megathrust events, mean interval from event 3 on 799 yr (QD over the same 6000 yr 520 yr), slip 19.8 to 21.4 m (QD 12.7 to 13.2 m).
The splays break with the megathrust in event 1 only; in events 2 to 8 splay 1 slips 0.016 m at most, splay 2 0.002 m. One earthquake of a splay by itself: splay 2, 5677.6 yr, 10.6 yr after event 8, 0.036 m in the mean and 0.27 m at most. QD has its first one at 5821.5 yr, splay 1, 0.25 m.
Shear over normal stress about 10 yr before events 2 to 8, splay 1: 0.19 0.23 0.27 0.31 0.35 0.34 0.39, splay 2: 0.37 0.41 0.43 0.45 0.45 0.46 0.47; QD before its event at 1590.7 yr 0.40 / 0.54, before that at 5749 yr 0.51 / 0.56. The stress still rises at 6000 yr, so the run does not show that the splays stay quiet: it goes on from 5999 to 12000 yr (a5999_g250_h125, start_state.py).
Events 2 to 8 start at 8 to 13 km depth, those of QD in the same time at 25 to 41 km.
The megathrust alone does the same: event 1 starts at 17 km in both, later ones at 7.8 to 9.8 km in FD and at 36.7 to 36.8 km in QD (5000 yr). So the splays do not cause the shallow start of the FD events; what does is open.
Figure: fd_checks/cascadia_active/overview_6000yr.png and .txt (megathrust alone and rooted splays).
whether, and how often, splays break within a sequence that is FD throughout is open beyond 6000 yr.
