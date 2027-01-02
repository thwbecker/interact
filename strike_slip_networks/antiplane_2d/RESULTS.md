# Results in detail

Addition to [report/report.md](report/report.md), which has the main results and the figures; definitions in [README.md](README.md). Numbers
are from the text files named with each result.

## Benchmark: Cattania (2019)

Independent reconstruction of Fig. 2a of Cattania (2019) (widths inferred, numbers read from the figure), creeping part with a - b equal to b - a of the locked part as in the SI, section 6
(results in report/report.md, section 3.1):

- The published L_inf is 1.32 times ours for mu 30 GPa, as if it contained 40 GPa. With the inferred W in m and mu 30 GPa (the published W/L_inf times 4/3 in our units) the
  cycle times at a/b 0.75 agree with the published Fig. S4 (W/L_inf 13: 2.38 yr, the published one 2.29); with equal W/L_inf, for mu 30 or 40 GPa, they are 1.92 yr.
  That the published simulations have 30 GPa and only L_inf has 40 is inferred from this, not stated in the paper.
- Inferred W in m, 86 of 88 cases finished: same kind of sequence in 80 of 84 with events, the other four at the onset; earthquakes per cycle within
  25 percent in 35 of 47 cases with partial ruptures in both, median ratio 1.01.
- All cases run again with exact cell positions and the H-matrix at 1e-9 (2027-01-02, exact_h/; the numbers above and the report are still those of the
  first runs): inferred W 81 of 84 and 36 of 47; equal W/L_inf 79 of 84 (76 of 82 before) and 32 of 46. Two cases changed their kind, a/b 0.3 at 16.67 (published 12.5)
  and a/b 0.15 at 18.9; both now have full ruptures only, as published.
- The number of earthquakes per cycle jumps from 2 to more in the published size interval in 5 of 11 series, one step earlier in 2 (b 0.02), one step
  later in 4 (b 0.01). The cause is open.
- Tests of the ten cases that differ, one change at a time (bench_test.py, bench_abshift.py, bench_early.py; Table in report/report.md): half the
  cell size, time-step tolerance 1e-6, cells twice as large in the creeping part (as the published one), dense in place of H-matrix, starting state, a/b +-0.015, damping 10 to 0.1 times ours and counting from the third full rupture do
  not remove the differences. The a - b of the creeping part moves the transitions by about as much as the differences; no single value or
  rule tried gives the published one in all cases, and a/b 0.525, W/L_inf 46.1 (4 in the figure, 2 here) is not reproduced by any change.
- SEAS BP1-QD and BP2-QD (Erickson et al., 2020; runs/bench_seas.sh, bench_seas.py, bench_seas.txt): BP1 78.3 yr between events (there 78.3 to
  78.8), BP2 21 events in 1200 yr at 25, 50 and 100 m cells (Cattania's code there 21, 21, 23). BP2 has two events per
  cycle, so it does not test the jump to more.
- old/bench_variants.txt: other settings, tested before the length was understood (equal W/L_inf, mostly a - b 0.005 in the creeping part), so not that
  setup; the runs were removed.

## Benchmark: Wu & Chen (2014)

Uniform fault in a whole space without a creeping part, dense matrix, 5dp with 1e-12, models A to E of the paper, several starts (wuchen_models, 58 runs; `bench_wuchen.py`,
bench_wuchen.txt). The kind of sequence is as in their Fig. 9 in all cases but three: b/a 1.67 at W/hc 83.8, 3 at 42.7 and 4 at 40 have full and partial ruptures here
and full ones only in the paper. The recurrence time at W/hc 31.5 is theirs, 0.89 yr. This fault amplifies any error, so that older runs with 3bs, positions with 9
digits or an H-matrix had false partial ruptures: [accuracy/README.md](accuracy/README.md). The set is being repeated with the rsf_solve of 2027-01-01, and the
section of the report is from before all this and will be rewritten.

## What controls the onset of partial ruptures

### Slip needed for a full rupture

 For a stress-free crack from depth W up
to depth h below a free surface, with slip S imposed at and below W, the
stress intensity at the upper tip is (exact; checked with a dislocation
calculation to 1.5 percent)

    K = mu S/(pi W)^(1/2) pi/(2 F(k) (E k^2)^(1/2)),  E = h/W, k^2 = 1 - E^2

This is eq. 12 of Cattania's (2019) Supporting Information. It is smallest at h =
0.34 W, so that a rupture can reach the surface if S exceeds

    S_c/dc = 0.876 (2 pi g W/L_b)^(1/2),  g = Gc/(b sigma dc)

i.e. the published eq. 3 with a free-surface factor phi = 0.62. The paper gives 0.71 (minimum of
1.4 instead of 1.61 times the value without free surface). The likely reason,
not confirmed, is that the elliptic integral was evaluated with k in place of k^2:
this gives 1.43 at a crack length of 0.645 W (the paper states 1.4 at 0.65 W) and
2.12 at 0.2 W, where the published Fig. S3 shows about 2.15 and the exact value is
2.36. With 0.62, the published estimate for the events per cycle becomes about 0.39
(W/L_inf)^(1/2) instead of 0.45.

### Plate motion since the last full rupture against S_c

(`first_events.py` for single events, `load_slip.py` for medians per run and
outcome). First events after a full rupture, creeping part with a - b 0.005 unless given:

| law | b | best cut in S/S_c, medians | right | of these stop |
|---|---|---|---|---|
| aging | 0.02 | 0.98 to 1.07 | 114 of 120 | 79 |
| aging, a - b 0.0015 | 0.02 | 1.12 | 87 of 89 | 16 |
| aging, a - b 0.015 | 0.02 | 1.03 | 81 of 81 | 54 |
| slip | 0.02 | 1.40 | 94 of 95 | 11 |
| slip | 0.01 | 2.27 | 20 of 20 | 5 |
| slip, a - b 0.0015 | 0.02 | 1.70 to 1.93 | 6 of 8 | 3 |
| slip, a - b 0.015 | 0.02 | 1.42 to 2.23 | 6 of 7 | 3 |
| two-state | 0.02 | 2.42 | 66 of 66 | 5 |

- For the aging law the cut is that of the energy balance, S_c, without a fitted constant.
- For the slip law S_c is about 5 times smaller at the same W/L_b (g mostly 9 to 26 instead of 360 to 430), but has to be exceeded by a
  factor of about 1.3 to 2. The cut is fitted, and the medians hide an overlap: nearly all runs have one outcome only, and in all five slip-law
  runs with both a rupture stops after more plate motion than another one that breaks the fault (a/b 0.4, W/L_inf 256: stops up to 2.01
  S_c, full from 1.61; a/b 0.875, 45: up to 1.62, from 1.27). There is no single threshold for the slip law.
- With a - b 0.0015 ruptures stop at up to 1.18 S_c (aging) and 1.85 S_c (slip); one aging-law run with 0.015 (a/b 0.5, W/L_inf 16) has a
  full rupture at 0.60 S_c and one that stops at 0.87 S_c. The threshold is therefore not general.
- The slip at the top of the creeping part, afterslip included, is a worse measure: its cut changes with the friction of the creeping
  part (load_slip.txt, S_top).
- Two rules for a partial sequence, more than 1.05 earthquakes per full rupture and any partial rupture, give the same onsets in all
  quasi-dynamic series (first_events.txt).

A test shows that the full rupture itself fails beyond the onset (`slip_profiles/cells`): slip-law runs at
W/L_inf 256 started from the state of a smaller fault with regular full
ruptures (a/b 0.5 from 128, a/b 0.4 from 181; the state is shifted with the
depth W). The first rupture stops at 0.69 W with S = 2.2 S_c at a/b 0.5, and at 0.96 W
with a mean slip of 86 dc at a/b 0.4, and partial ruptures follow.

### Stress intensity from its parts

(`ktip.py`, `tip_budget.py`, table by `tip_table.py`; 63 runs near the onsets, 57 points,
repeated or continued with an all-cell series). K from plate loading and the creeping part ("load"), from the change of
friction in the velocity-weakening part behind the tip, and from radiation damping there, against the need
(g + gd)^(1/2), the work of friction and of damping within 3 L_b behind the tip. First events after a full rupture, h/W 0.2 to 0.5,
medians over the runs, relative to the need, for two choices of the end of the last full rupture (`--ref`):

| law | rupture | runs | damping | load, friction (1e-2 m/s) | load, friction (after afterslip) | sum | need/g^(1/2) |
|---|---|---|---|---|---|---|---|
| aging | full | 18 | -0.18 | 1.04, 0.20 | 0.61, 0.58 | 1.04 | 1.02 |
| slip | full | 16 (17) | -1.39 | 1.65, 0.81 | 0.98, 1.49 | 1.03 | 1.72 |
| slip | stops | 6 | -0.49 | 1.44, 0.19 | 0.37, 1.00 | 1.04 | 1.47 |
| two-state | full | 4 | -1.23 | 1.63, 0.68 | 1.01, 1.26 | 1.04 | 1.89 |
| two-state | stops | 2 | -0.67 | 1.47, 0.22 | 0.41, 1.30 | 1.02 | 1.64 |

- Independent of the reference: the parts add up to the need, damping is much larger for the slip laws, and the need at the tip is
  about g^(1/2) for the aging law and 1.7 to 1.9 times that for full ruptures with the slip laws.
- The split between load and friction depends on whether afterslip counts as part of the last rupture. It does not explain
  the difference between the laws. Whether the onset is the same with full elastodynamics is not known for the slip laws.
- With K from the measured slip of the creeping zone and no stress change behind the tip, K >= 0.87 g^(1/2) (aging, 33 of 36), 2.06 (slip, 22 of 22, 8
  that stop, no margin) separate full ruptures from those that stop; for the two-state law any value between 1.87 and 2.54.
  This was done with three two-state runs that stop; one of them (a/b 0.75, W/L_inf 90) does not stop with cells half as large and is no longer in the table.
- On large faults slip-law ruptures turn into pulses (Ampuero & Rubin 2008).

### Friction of the creeping part

(creep_aging_*, creep_slip_*, with longer and finer runs, in `runs/sets.txt`; a/b, b, L_inf and Gc unchanged): onset in W/L_inf

| law | a/b | a - b 0.0015 | 0.005 | 0.015 |
|---|---|---|---|---|
| aging | 0.1 | above 54 | 32 to 38 | 19 to 23 |
| aging | 0.2 | above 54 | 27 to 32 | 16 to 19 |
| aging | 0.3 | 45 to 54 | 19 to 23 | 16 to 19 |
| aging | 0.4 | 45 to 54 | 13.5 to 16 | 13.5 to 16 |
| aging | 0.5 | 32 to 38 | 11 to 13.5 | 13.5 to 16 |
| aging | 0.625 | 27 to 32 | 8 to 9.5 | 11 to 13.5 |
| aging | 0.75 | 19 to 23 | 5.7 to 6.7 | 13.5 to 16 |
| aging | 0.875 | 11 to 13.5 | 8 to 9.5 | 11 to 13.5 |
| slip | 0.5 | 128 to 152 | 181 to 215 | 128 to 152 |

The aging-law runs on both sides of each onset were repeated three times as long (long_aging, creep_long_*): no onset
changes (onset_quality.txt). Different laws in the locked and the creeping part: mixed_* in `runs/sets.txt`, read with `onsets_of.py`; from other starting states: `runs/start_states.sh`.

With 30.8 cells the slip-law runs at W/L_inf 152 (a - b 0.0015 and 0.015) and 215 (0.005) have partial ruptures
as well, and those at 128 and 181 below them full ruptures only (fine_lower_*). For 0.015 the order changes, from one to two full ruptures per partial one.

The onset is therefore not a property of the evolution law and a/b alone. For the
aging law it is lowest at 0.005 for a/b of 0.5 and more, for the slip law at a/b 0.5 it is highest there; neither is explained. The
difference between the laws depends on the creeping zone as well: at a/b 0.5 the slip-law onset is at 3 to 5, 13 to 20 and 8 to 11
times the W/L_inf of the aging law for a - b 0.0015, 0.005 and 0.015.

### Stress after full ruptures

For W large compared with L_b the fault is left near
tau* = min over v of (tau_ss(v) + mu v/(2 cs)), reached at v* = (b-a) sigma 2 cs/mu: within 0.1 to 0.2 (b-a)
sigma for the slip law and the matched two-state law, for both b and for ten
times the damping; about 0.4 at a/b 0.875. The aging law approaches it at large W.

### Nucleation

The creeping zone above W is, when an event starts (nucleation_length.py/.txt, all-cell series; range for
cells faster than v_pl/10 and v_pl/100), next to the onset 2.1-2.2, 2.4-2.9, 2.9-3.5, 4.1-4.2, 7.1-7.5, 15-17, 59-80 L_b wide for the
aging law at a/b 0.2, 0.3, 0.4, 0.5, 0.625, 0.75, 0.875 and hardly depends on W up to 0.75. For the slip law it is 2.9-3.6, 4.1-4.6,
6.0-6.5, 9.8-10.5 L_b at 0.3, 0.4, 0.5, 0.625 and grows with W (a/b 0.5: 3.9-5.6 at W/L_inf 90, 6.8-7.5 at 256). Values given
here before 28 December 2026 were from the smallest faults and without the limit used.

## Cell size and starting state

### Cell size for the slip law

Hawthorne & Rubin (2013) use at least 40 cells per
L_b for the slip law; nearly all of the drop in strength at the tip
takes place within 0.1 to 0.2 L_b here, 2 to 4 cells of the runs with 15.4 per L_b.
One mature state was continued with different cells (started from the same interpolated stress and slip
rate). For full ruptures 7.7 to 61.6 cells per L_b (a/b 0.625, W/L_inf 32) and 7.7 to
30.8 (a/b 0.5, 128 and 181) give event times within 0.4 percent, slip within 1 percent, and the K sum within about 5 percent.
At a/b 0.5, W/L_inf 256 the first rupture stops with 7.7, 15.4 and 30.8 cells, at 0.60,
0.69 and 0.72 W with 100 to 105 dc of mean slip.

### Dependence on the initial state near the onset

(slip law; runs of 3 to 12 yr started
from a regular state or from an alternating one, a partial followed by a full rupture;
"standard" is the usual start at steady state):

| a/b | W/L_inf | cells per L_b | started regular or standard | started alternating |
|---|---|---|---|---|
| 0.4 | 128, 181 | 17 | regular | regular |
| 0.4 | 256 | 17 | partial ruptures | partial ruptures |
| 0.4 | 256 | 35 | first event stops | partial ruptures |
| 0.5 | 90, 128 | 15.4 | regular | regular |
| 0.5 | 181 | 7.7 | alternating | alternating |
| 0.5 | 181 | 15.4 | regular | alternating (4 cycles) |
| 0.5 | 181 | 30.8 | first event full | regular after one partial rupture (84 full in a row) |
| 0.5 | 181 | 61.6 | not run | second rupture after the partial one full, as with 30.8 |
| 0.5 | 256 | 15.4 | partial ruptures | partial ruptures |
| 0.5 | 256 | 30.8 | first event stops | partial ruptures |
| 0.625 | 90 | 15.4 | regular | regular |
| 0.625 | 128 | 15.4 | regular | alternating (2 cycles) |
| 0.625 | 128 | 30.8 | regular (132 full in a row) | alternating (33 cycles, to the end of the run) |
| 0.625 | 181 | 15.4 | partial ruptures | alternating from full ruptures (93 earthquakes) |
| 0.625 | 128 | 61.6 | not run | alternating (1 cycle, same lengths and times) |

- The onsets at W/L_inf 181 to 256 for a/b 0.4 and 0.5 hold with 30.8 cells and do not depend on the start there.
- At a/b 0.5, W/L_inf 181 the alternating state exists only with 15.4 or fewer cells per L_b.
- At a/b 0.625, W/L_inf 128 both states exist with all cell sizes tried: next to the onset the initial
  state decides. The onset from the standard start is then the upper end of a range that begins between 90 and 128.
- `runs/start_states.sh`: the largest size with full ruptures only, started from an alternating state and as long as the standard runs, ends in full
  ruptures only for the aging law at all eight a/b and for the slip law at a/b 0.2, 0.3 and 0.4.
- Slip law in the creeping part only, runs three times as long (mixed_long_*): no onset changes, 43 to 95 full ruptures in a row
  below and 14 to 49 partial ones above, after the first quarter.
- **Aging law, both sides of all onsets from the other kind of state** (2026-12-29; `start_table.py`, start_table.txt; `runs/start_states.sh`,
  table `runs/start_states.txt`): with the finest cells, 30.8, in 6 of 22 series with one law and 6 of 17 with the slip law in the creeping part both sequences exist next to the onset (7 and 7
  with 15.4; a - b 0.015, aging a/b 0.875 at 11 and slip a/b 0.1 at 23 and 27 change). From
  full ruptures the onset is then up to about 1.4 times higher (one or two sizes); in one series (two laws, a - b 0.015, a/b 0.2) partial ruptures go on one size below it. The onsets of the
  maps hold for the standard start. None of the six series with one law and a - b 0.0015.
- Two laws, a - b 0.0015, a/b 0.75: partial at 19, full only at 27, partial at 32 with 15.4 and 30.8 cells; at 23 full only with 15.4 cells, FFFp with 30.8 and 61.6.
- The aging law (a/b 0.5, W/L_inf 8 and 11, 15.4 cells) returns to full ruptures from an alternating
  state, and 16 started from the regular state of 11 has partial ruptures at once: no such range at that a/b.
- 15.4 cells per L_b are therefore not always enough within one size step (a factor of 2^(1/2)) of the onset. Not
  tested for the slip law: a/b 0.75 and 0.875 from other states for as long as the standard runs, and 0.875 with more cells.

### Fracture energy

measured at the surface cell: aging law g 390 to 411 for a/b 0.1
to 0.875 just below the onset, 0.93 to 0.99 of ln(r)^2/2; slip law 9 to 26, 0.97 to
1.15 of ln(r), r = v theta_i/dc, the forms of Ampuero & Rubin (2008). In the runs with an all-cell series g varies little
with depth above 0.6 W.

### Checks at a/b 0.2, W/L_inf 512

(2026-12-26). Slip law: partial ruptures from event 19 on,
as with 15.4 cells (alternating, 82 events, 41 full, run finished), and from an alternating state (5 events). Two-state law: 120 full ruptures from the standard start,
where 15.4 cells alternate from event 21 on; alternating for 5 cycles from an alternating state (refine_checkpoint.py
continues a run on other cells). The two-state sequence there depends on the starting state (other_starts.txt).

## Two state variables, matched to the slip law

(b2/b1 and dc1/dc2 chosen for the
same critical stiffness and fracture energy; two_r0.2, two_matched, two_grid, two_fine_*): the onsets are in the same
intervals as those of the slip law for a/b 0.3 to 0.625 (phase_diagram_onsets.txt). At a/b 0.2 the sequence at W/L_inf 512
depends on the starting state (above); at 0.75 there are only full ruptures up to 90, larger faults were not run.
dc1/dc2 0.2 needs b2/b1 4 at a/b 0.3, 13/7 at 0.4, 5/11 at 0.625 and 1/7 at 0.75 (formula in gen_antiplane.py and
b1 dc1 + b2 dc2 = b dc). The right panel of the regime diagrams shows only matched runs.

## Other work

Hawthorne & Rubin (2013) use the same kind of budget
for slow slip events and find smaller stress drops for the slip law. Ampuero & Rubin (2008) find smaller nucleation
zones and nucleation as an accelerating pulse for the slip law. Yun et al. (2025, doi
10.1029/2025JB031270) find fewer partial ruptures with the slip law in one pair of
heterogeneous models and give the slower growth of its fracture energy as the likely
reason. Here it makes full ruptures easy, but does not set the onset.

## Open

what decides whether a slip-law rupture stops near the onset; plate motion over S_c does not, as in all runs with both outcomes a
rupture stops after more plate motion than another one that breaks the fault (report, section on the threshold). Also the slip-law onset with
full elastodynamics, and the slip-law onset at a/b 0.875 (W/L_inf 32 to 45) with finer cells.
