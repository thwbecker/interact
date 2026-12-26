Log up to 2026-12-26, superseded by ../HANDOFF.md where they differ. Scripts named here may now be in ../runs or ../old.

# Hand-off: regime diagrams of the 2-D antiplane fault for three evolution laws

State of 2026-12-22, master d6c1e39. Written for Claude Code, working on
the machine where the runs are (jackie, 96 cores). README.md in this
directory has the full history; where the two disagree, this file is
newer. Work through the steps in order and stop at each "Report".

## 1. Question

At what fault size W do partial ruptures (sequences other than repeated
full ruptures) begin, for the aging law, the slip law and two state
variables (slip law), in the setup of Cattania (2019, GRL, S1 settings)?
How does this onset scale with the nucleation length?

Lengths: L_b = G dc/(b sigma), L_inf = L_b/(pi (1 - a/b)^2), L_nuc =
max(L_inf, 1.3774 L_b), the aging-law half-lengths of Rubin and Ampuero
(2005). For the slip law L_nuc is only a reference length.

## 2. Results so far

All provisional until step 2 is done. Brackets are the largest W without
and the smallest W with partial ruptures; one run per point, 7.7 cells
per min(L_inf, L_b), 30 recurrence estimates, events above 0.1 m/s.

| law | b | a/b | onset W/L_inf | onset W/L_nuc |
|---|---|---|---|---|
| aging | 0.02 | 0.1 | 32 to 45 | 9.1 to 12.8 |
| aging | 0.02 | 0.2 | 23 to 32 | 8.3 to 11.6 |
| aging | 0.02 | 0.3 | 16 to 23 | 7.5 to 10.8 |
| aging | 0.02 | 0.4 | 11 to 16 | 7.1 to 10.3 |
| aging | 0.02 | 0.5 | 11 to 16 | 10.2 to 14.8 |
| aging | 0.02 | 0.625 | 8 to 11 | 8 to 11 |
| aging | 0.02 | 0.75 | 5.7 to 8 | 5.7 to 8 |
| aging | 0.02 | 0.875 | 8 to 11 | 8 to 11 |
| slip | 0.02 | 0.4 | 181 to 256 | 116 to 164 |
| slip | 0.02 | 0.5 | 128 to 256 | 118 to 237 |
| slip | 0.02 | 0.625 | 90 to 128 | 90 to 128 |
| slip | 0.01 | 0.3 | 181 to 256 | 85 to 121 |
| slip | 0.01 | 0.5 | 128 to 256 | 118 to 237 |
| slip | 0.02 | 0.1, 0.2, 0.3 | none up to 256 | none up to 73, 92, 121 |
| slip | 0.02 | 0.75, 0.875 | none up to 64, 16 | none up to 64, 16 |
| two | 0.02 | 0.1 | none up to 512 | none up to 146 |
| two | 0.02 | 0.4 | none up to 181 | none up to 116 |

Working hypothesis: onset near W/L_nuc 10 (aging) and 120 (slip law).
All five slip-law brackets include about 120; no single W/L_b fits them.

`check_runs.py slip_space` (396 finished runs):

- Slip law: nothing flagged. Every run with events reaches 0.9 W.
- Aging law: at a/b 0.875, W/L_inf 1.4 and 2, the longest events reach
  only 0.35 and 0.58 W, but are plotted as periodic full ruptures.
- Two states, a/b 0.5 to 0.875: 1.3 to 1.7 cells per L_b1 = G dc1/(b1
  sigma). Their periods of 2 to 4 may be numerical. Not a result.
- Two states, a/b 0.3, W/L_inf 16, 32, 64: old coarse cells, 1.2 per
  L_inf. Not usable.
- Ratio variants two-r0.048-q0.5 and two-r0.2-q0.5: too coarse. Leave
  out of figures.

README.md still contains statements that this supersedes, to be corrected
in step 5: that the two-state cells of the final slip-law study resolve
L_inf, and that the slip-law onsets group in W/L_b.

## 3. Rules

- Ask before: stopping any process, deleting or moving run directories,
  using --redo_coarse, committing or pushing.
- Other rsf_solve jobs may be running. Never stop all rsf_solve
  processes. Select by working directory (readlink /proc/PID/cwd) and
  stop only runs below the directory in question, after checking that
  rsf_checkpoint.bin exists and is recent.
- Run the schedulers on one machine only. The lock files and the test
  for running jobs do not work across hosts, although the directories
  may be visible from several.
- Never put runs with another cell size, seed or amplitude in
  slip_space. Use a separate --dir with the same run names.
- A missing checkpoint or an unchanged monitor file is not proof that a
  run hangs (output is buffered, checkpoints wait for the end of an
  event). Compare the station file sizes several minutes apart.
- Read results from the run directories, not from an old
  slip_space.txt: before 2026-12-21 it rounded W/L_inf to integers.
- Comparisons: state the definitions on both sides (threshold, run
  length, W, cell size), match runs one to one, look at each outlier,
  and say what was not checked. A bracket is a grid interval, not an
  error bar.
- Style: C with declarations at the start of each routine and one
  statement per line; options instead of environment variables; MPI,
  not OpenMP; bash arguments as var=${1-default}; neutral README text;
  no planning that involves other people (the repository is public).
- Mark uncertain statements as such. Do not add references that have
  not been verified.

## 4. Steps

### Step 1: take stock

    pgrep -af 'run_phase_diagram|run_convergence' | cut -c1-120
    for p in $(pgrep -x rsf_solve); do readlink /proc/$p/cwd; done | sort | uniq -c
    git log --oneline -1; git status --short | head
    grep -a -E 'waiting|FAILED|DONE' conv.log phase4.log | tail
    ls -d slip_space/*.failed.* slip_conv/*.failed.* 2>/dev/null

Whether run_convergence has been started was not known when this was
written. Confirm that rsf_solve was built after the checkpoint fix of
2026-12-17 (rsf_global_max_slip_rate in src/rsf_solve/rsf_output.c).

Report: what runs, what is finished, what failed and why (end of each
rsf_solve.log).

### Step 2: resolution (decides everything else)

If not started or interrupted (it is restartable):

    setsid nohup ./run_convergence 96 slip_conv slip_space > conv.log 2>&1 < /dev/null &

18 runs with 15.4 cells per min(L_inf, L_b), two-state runs also with at
least 4 cells per L_b1; the largest has 8924 cells. Then

    ./check_runs.py slip_conv slip_space

Read each pair separately:

| outcome | action |
|---|---|
| slip law: all "same" | onset stands at this resolution, go on |
| slip law: partial ruptures disappear with finer cells | the onset is numerical at that a/b. Do not extend the slip-law grid. Report first |
| slip law: partial ruptures appear earlier with finer cells | the bracket moves to smaller W: run the next smaller sizes with 15.4 cells in slip_conv |
| events per cycle differ, both partial | onset stands, the number of events per cycle does not |
| aging law: any difference | unexpected; check the settings before interpreting |
| two states: periods above 1 vanish | drop that result |
| two states: periods remain | one more refinement (--c1min 8) for one a/b before calling it physical |

For any "DIFFERENT", plot rupture length against time for both runs
before drawing a conclusion. "not comparable" means that the settings
differ; "few events" means too few full ruptures.

Report: convergence.txt with one sentence per pair.

### Step 3: finish the slip-law grid (only if step 2 supports it)

    setsid nohup ./run_phase_diagram.py --ncpus 96 --dir slip_space --order small \
        --laws aging slip --xmax 362 > phase4.log 2>&1 < /dev/null &

This may run beside step 2; it only takes free cores. If W/L_nuc of
about 120 is the onset, the runs below should behave as listed. These are
tests of the hypothesis, so report failures as clearly as successes.

| b 0.02, a/b | W/L_inf | W/L_nuc | expected |
|---|---|---|---|
| 0.1 | 362 | 103 | full ruptures only |
| 0.2 | 362 | 131 | close to the onset, either |
| 0.3 | 362 | 171 | partial ruptures |
| 0.5 | 181 | 167 | partial ruptures |
| 0.75 | 90 | 90 | full ruptures only |

W/L_inf 512 is left out on purpose: one such two-state run took 2.9 days
on 16 cores. If a/b 0.1 shows nothing at 362, propose the single run at
512 (W/L_nuc 146) instead of adding all of them.

### Step 4: dependence on the initial conditions

All runs start from the same small perturbation (seed 1, 0.1 percent).
Repeat the pairs around the onset with a strong one:

    ./run_phase_diagram.py --plan convergence --laws aging slip --seed 2 --ic_amp 0.5 \
        --order small --ncpus 96 --dir slip_ic2
    ./check_runs.py slip_ic2 slip_space

(the convergence plan at the default 7.7 cells). Repeat with --seed 3 in
slip_ic3 if any pair differs. A difference means coexisting solutions or
a transient longer than the first quarter of the run, which the analysis
discards. Rerun that case with --cycles 100 in another directory to tell
them apart.

### Step 5: corrections in code and README

- plot_phase_diagram.py: separate marker for runs in which no event
  reaches 0.9 W (now shown as periodic full ruptures); label the onset
  bars in the collapse figures with a/b; leave out two-state runs with
  fewer than 3 cells per L_b1, or mark them.
- README.md: correct the statements listed in section 2 and add the
  results of steps 2 to 4 with what was and was not checked.
- Regenerate slip_space.txt and the figures:

      ./plot_slip_space.py slip_space > /dev/null
      (cd slip_space && ../plot_phase_diagram.py . -o phase_diagram)

- Do not commit run directories.

### Step 6: two-state law (decide after step 2, ask first)

Resolving L_b1 with 4 cells needs, at W/L_inf 16, about 2600 cells at a/b
0.625, 6600 at 0.75 and 27500 at 0.875. A full diagram at high a/b is
therefore not practical. Options to put to the user:

1. Limit the two-state law to a/b 0.1 to 0.4, where L_b1 has at least 4
   cells at --cmin 7.7. First repeat the old runs at a/b 0.3
   (--laws two --xmax 64 --maxcells 1000 --redo_coarse, list with --dry
   first; this also repeats four runs at a/b 0.5).
2. Larger dc1/dc2, which relaxes the resolution but changes the model.
3. Leave the two-state law out of the main result.

### Step 7: before writing anything up

- Verify against the papers: Rubin and Ampuero (2005) for both
  half-lengths, Ampuero and Rubin (2008) for the slip-law nucleation
  zone, which is smaller and shrinks as slip accelerates.
- Search for earlier comparisons of the two laws in cycle models. One
  published abstract already reports fewer partial ruptures with the
  slip law, so the possible contribution is the quantified onset and
  its scaling, not the difference itself.
- State the limits: quasi-dynamic, 2-D antiplane, uniform properties,
  a - b = +0.005 in the creeping region, one normal stress and dc.

## 5. Done when

- Slip-law onset confirmed or rejected at doubled resolution for three
  a/b values, and tested with a second initial condition.
- Predictions in step 3 compared with the runs.
- Figures and README agree with the run directories.
- Two-state law either resolved in a stated range or left out.

After that, return to the 2.5-D networks (../PLAN.md). The cell-size
lesson carries over: check the resolution of the slip law there before
interpreting complexity.

## 6. Files

| file | purpose |
|---|---|
| gen_antiplane.py | input for one run (--cmin, --c1min, --seed, --ic_amp) |
| run_phase_diagram.py | scheduler (--plan grid or convergence); --dry lists only |
| run_convergence | step 2 |
| check_runs.py | flags in one directory, one-to-one comparison of two |
| plot_antiplane.py | event analysis (stats, repeat_period) used by the others |
| plot_slip_space.py | slip_space.txt and slip_space.png |
| plot_phase_diagram.py | regime diagrams, collapse figures, onset table |

run_slip_space.py, run_slip_final and run_cattania_*.py are earlier
drivers, not needed for these steps.

## Loading slip at nucleation, and predictions made before the runs finished (2026-12-24 15:30)

From the full texts of Cattania (2019), Wu & Chen (2014), Barbot (2019) and Sun & Becker (2026).

S = vpl t leaves out afterslip. S_load is the slip of the first creeping cell between a full rupture and
the next event (`load_slip.py`). At the slip-law onsets S_load is nearly the same on both sides (a/b 0.5:
111 and 119 dc; 0.625: 150 and 160 dc), while S_c grows as W^1/2. This is Cattania's argument: the slip
needed to nucleate does not depend on W, the slip needed to break the fault does. Threshold S_load/S_c, with
each a/b predicted from the others, distinct events: slip 0.81 (626 of 657 right, stopping 28 of 30), two-state
0.84 (332 of 373; 7 of 9), aging 0.51 (176 of 190; 59 of 64). For aging, vpl t / S_c = 0.99 does as well (132
of 140). Found after the fact, few independent stopping cases, and the threshold is fitted. S_load is a
local measure: the creep farther down is larger, so the threshold is not a stress intensity.
The partial ruptures at slip a/b 0.75, W/L_inf 90 (15.4 cells) are included although 30.8 cells do not give them.

Predictions (S_load at the largest size with full ruptures only, held constant; S_c as W^1/2):

| law | a/b | partial ruptures from W/L_inf | run that tests it |
|---|---|---|---|
| slip | 0.75 | about 130 to 155: 128 full or marginal | slip_fine_k X128, running |
| slip | 0.1 | about 380 to 655 (full at 512) | none |
| slip | 0.875 | about 110 | none |
| two | 0.4 | about 170: 256 partial | two_grid X181, X256, running |
| two | 0.2 | about 240 to 390: 512 partial | two_grid X362, X512, running |

Published aging-law onsets on one scale (faults loaded from both ends: half width/L_inf = W/2L_inf):

- Barbot, 2-D, half width/L_inf = pi Ru Rb/2: a/b 0.714 full at 4.3, sporadic partial at 7.5; 0.7 partial at
  10.5; 0.5 full at 10.5; 0.4 partial at 12.6. Here (0.75: 5.7 to 8, 0.625: 8 to 11, 0.5 and 0.4: 11 to 16): consistent.
- Wu & Chen, W/h*: about 33. No velocity-strengthening region; adding one gave partial ruptures at W/hc 42
  where the uniform fault had none. Our runs of their setup have partial ruptures at W/hc 31.5 and 42
  without it, with cells of hc/10 and hc/20: difference not explained. They needed hc/50 at W/hc 50 (test running).

## Full ruptures are now those that slip the surface (2026-12-24 15:35)

The length rule (at least 0.9 W) counted the two-state run a/b 0.4, W/L_inf 256 as full ruptures only, although
every second rupture stops at 0.92 W and leaves the surface cell unmoved. plot_antiplane.full_ruptures now asks for
more than 5 dc of slip at the surface cell. Of 27941 events in 631 runs, 5350 slip the surface by up to 1 dc, none by
1 to 10 dc, the rest by more, so the limit is not critical. No other sequence changes between full only and partial;
the onset table is unchanged. The old rule still applies where there is no surface station and to the fully dynamic
runs (fd_table.py). There the two rules differ for one event in each of 7 of the 72 runs read; see below. check_runs.py, energy_balance.py, load_slip.py and
plot_phase_diagram.py use the shared rule; the older scripts slip_budget.py, tip_budget.py and cattania_checks.py
still use 0.9 W.

State of the predictions at 15:30, all runs unfinished: two-state 0.2 at 512 partial (0.73 W), as predicted;
two-state 0.4 at 256 partial (0.92 W), as predicted; two-state 0.4 at 181 and 0.2 at 362 full so far.

Fully dynamic runs: the 7 differing events are 6 ruptures of 0.55 to 0.77 W that reach the bottom and are
accompanied by 20 to 95 dc of surface slip within two hours (slow slip or a separate rupture, not looked at), and one
of 0.90 W without surface slip. Events per full rupture change by up to 0.2 in 5 runs, but all 7 runs have partial
ruptures under both rules, so no fully dynamic onset depends on the rule. fd_table.py keeps the length rule.

load_slip.py with the new rule (medians per run, thresholds fitted to the same runs): slip law 0.77 S_c (126 of
129), two-state 0.84 (87 of 88), aging 0.51 (97 of 109; vpl t / S_c 0.97: 106 of 109). The slip-law and two-state
sets still contain a/b 0.75, W/L_inf 90 at 15.4 cells; for the slip law its partial ruptures did not recur with
30.8 cells so far. The held-out scores above were not repeated with the new rule.

## Test of the loading: friction of the creeping zone changed (predictions written 2026-12-24 18:16, before the runs)

Two measures of the loading separate the sequences at a - b = 0.005 below W: vpl t since the last full rupture, and
S_load, the slip at the top of the creeping zone, afterslip included. They cannot be told apart by runs with
one creeping-zone friction. `creep_test.sh` repeats the onset with a - b = 0.0015 and 0.015 there
(gen_antiplane.py --vs_ab), all else equal; Gc and L_inf, hence S_c and W/L_inf, are the same.

- If S_load is what counts (Cattania 2019, eqs. 2 and 3), S_load at nucleation after a full rupture and the
  threshold S_load/S_c (slip 0.8, aging 0.5) stay the same, while vpl t at nucleation and at the onset changes.
- If vpl t is what counts, the threshold vpl t/S_c (aging 1.0) stays the same and S_load/S_c changes.
- If neither stays the same, K depends on the distribution of slip in the creeping zone and both are proxies.

Also: control runs of the aging law with 0.005 at steps of 2^(1/4) in W/L_inf (tighter onsets), and slip law a/b 0.1 at
W/L_inf 724, where the threshold predicts partial ruptures (onset 380 to 655).

## Results of the night 24 to 25 December (in progress)

- Wu & Chen setup, b/a 2: partial ruptures at W/hc 31.5, 42 and 63 with cells of hc/10, hc/20 and hc/50 (63 with hc/50: 90
  events so far). The mismatch with their onset is not a matter of cell size down to hc/50; its reason is open.
- Slip law a/b 0.1, W/L_inf 724 (finished, 255 events): full ruptures only, S_load/S_c 0.57, vpl t/S_c 2.5. The prediction
  of partial ruptures there from S_load/S_c = 0.77 fails; vpl t/S_c = 1.45 is consistent with it. Only the standard start was run.
- Error in ktip.py found: the reference (max slip rate below 1e-4 m/s) was the first record after the gap in the dense
  recording, about 3.7 days after the rupture, so that the afterslip of these days was left out of D(z). All values from it
  before 2026-12-25 00:10 are void. The same reference in tip_budget.py shifts K between load and slide, not their sum.
- ktip.py and tip_budget.py now take the state at the end of seismic slip (1e-2 m/s) as the reference (1e-1.5 and 1e-2.5 give
  the same conclusions). First events after a full rupture, 49 series, medians, K in (2 mu b sigma dc)^(1/2):
  - aging: load/need 1.03 (quartiles 0.97 to 1.08), slide + damping 0.02 of the need. No net stress change behind the tip
    (Cattania 2019) holds near the onset. K(D(z)) >= 0.87 g^(1/2) separates 33 of 36 run classes, S/S_c >= 0.98 also 33 of 36.
    The exceptions are runs in which partial and full ruptures alternate at about the same K.
  - slip: load/need 1.59 (1.56 to 1.81), two-state 1.65: slide + damping takes away 0.4 to 0.8 of the need. The factor of about 2
    in S/S_c is this drag plus the work of damping at the tip. K(D(z)) >= 2.06 g^(1/2) and S/S_c >= 2.17: 18 of 18, thresholds
    fitted, 5 runs that stop.
  - open: slide + damping is measured here, not predicted.
- Thresholds fitted at b 0.02, applied to slip-law runs at b 0.01 (not used in the fit): vpl t/S_c >= 1.45 correct in
  20 of 20, S_load/S_c >= 0.77 in 15 of 20.
- README section on the stress intensity (table load/slide, "slide term vanishes", "nearly cancel", slip below W as a
  fraction of S) uses the old reference and has to be redone. Not done yet.
- Slip law a/b 0.1, W/L_inf 724, tip condition: K(D(z)) 6.4 = 2.6 g^(1/2), need only 3.1; full ruptures as the threshold
  2.06 g^(1/2) says (run not used in the fit).
- Creeping zone, aging law, a - b 0.0015 against 0.005 (`creep_test.py`; 0.015 and the slip law still to come):

  | a/b | onset W/L_inf, 0.005 | onset, 0.0015 |
  |---|---|---|
  | 0.1 | 32 to 38 | above 54 |
  | 0.2 | 27 to 32 | above 54 |
  | 0.3 | 19 to 23 | 45 to 54 |
  | 0.4 | 13.5 to 16 | 45 to 54 |
  | 0.5 | 11 to 13.5 | 32 to 38 |
  | 0.625 | 8 to 9.5 | 27 to 32 |
  | 0.75 | 5.7 to 6.7 | 19 to 23 |
  | 0.875 | 8 to 9.5 | 11 to 13.5 |

  Best threshold vpl t/S_c 0.98 (0.005; 114 of 120) and 1.12 (0.0015; 119 of 121); S_load/S_c 0.40 (100 of 120) and 0.24
  (111 of 121). So vpl t/S_c nearly carries over, S_load/S_c does not. S_load at nucleation hardly depends on W
  (exponent -0.04 to 0.06 for a/b up to 0.625 where there are enough runs), vpl t grows as W^0.2 to W^0.4.
- Last five series and the 724 run added (55 series, slip_profiles/ktip_table.txt): the slip-law thresholds fitted before (K(D(z)) 2.06 g^(1/2),
  S/S_c 2.17) are right for the four runs added as well, 22 of 22, 8 that stop; the margin is nil (largest stop 2.05, smallest full
  2.06, both near the onset). Two-state 7 of 7 (stop up to 1.87, full from 2.54). tip_budget.py failed for two-state 0.75 at 90 (time limit).
- Creeping zone, aging law, a - b 0.015 (105 of 112 runs, a/b 0.625 to 0.875 at large W still running): onsets W/L_inf 19 to 23, 16 to 19, 16 to 19,
  13.5 to 16, 13.5 to 16, 11 to 13.5, 16 to 19 for a/b 0.1 to 0.75; 0.875 above 9.5. Lower than with 0.005 for a/b up to 0.3, about equal
  at 0.4, higher from 0.5 on, i.e. not monotonic in a - b there; reason open. The threshold vpl t/S_c = 0.97 fitted on the standard runs
  is right for 115 of 121 (0.0015) and 105 of 105 (0.015); S_load/S_c = 0.51 for 64 and 78.
- Slip law a/b 0.5, a - b 0.0015: 128 full, 181 partial (181 is full with 0.005): the onset moves down, for aging it moves up. Only 5 run
  classes; at 181 one full class at vpl t/S_c 1.70 and one that stops at 1.82, so 1.45 fails for one.
- 05:20: creeping-zone test finished. Aging, 0.015: a/b 0.875 11 to 13.5; vpl t/S_c 0.97 right for 227 of 233 classes not used in the fit
  (0.0015: 115 of 121, 0.015: 112 of 112). Slip law a/b 0.5: onset 128 to 181 for both 0.0015 and 0.015 (181 to 256 for 0.005).
  creep_test2.sh (running) adds W/L_inf 152 for both and 215 for 0.005.
- a/b 0.75, W/L_inf 90 with 30.8 (slip) and 27 (two-state) cells: full ruptures only; the partial ones with 15.4 and 13.5 cells were numerical.
  Slip law 0.75 at 128 (30.8 cells, 30 events, not finished): partial and full ruptures alternate, onset 90 to 128 (predicted 130 to 155: wrong).
  Partial side confirmed with 30.8 cells: slip a/b 0.2, 0.3, 0.4, 0.5, 0.625 and 0.3 at b 0.01, two-state 0.3 and 0.5. Not checked with finer cells:
  two-state 0.2, 0.4, 0.625, slip a/b 0.5 at b 0.01, the slip-law runs with other creeping zones.
- 07:00: creep_test2: slip law a/b 0.5, onset 128 to 152 for a - b 0.0015 (152: 22 of 33 events full, not finished) and 0.015 (finished), 181 to 215
  for 0.005 (215: 14 of 27 full, not finished; run in creep_slip_0.005, used by update_figures and load_slip.py). Threshold vpl t/S_c, held-out
  runs, split into full and stop: aging 0.0015 105/105 and 10/16, 0.015 59/59 and 53/53; slip (1.45) b 0.01 15/15 and 5/5, 0.0015 5/5 and 0/3,
  0.015 3/3 and 3/3. The totals hid that the ruptures that stop are not predicted for 0.0015. creep_test.py now reads the creep2 logs too.
- 07:45: slip a/b 0.5, a - b 0.0015, W/L_inf 152 finished: 34 of 50 events full, onset 128 to 152 stands. Two-state 0.2 at 512 stopped at 334 of 387 yr
  with an MPICH assertion (socksm.c line 565, unexpected packet in the TCP module; cause of the packet not known), not a solver error; by then 135 full and
  134 partial ruptures in regular alternation. Continued from its checkpoint (grid_0.2b.log).
- 07:50: gaps_fine3.sh started (jackie, 6 runs of 8 ranks, 30.8 cells, 8 cycles): slip a/b 0.5 with a - b 0.0015, 0.015 (152) and 0.005 (215), b 0.01 (181),
  two-state 0.4 (256) and 0.625 (181). Two-state 0.2 (512) with finer cells still to do.
- 11:00: two-state 0.2 at 512 and slip 0.5 at 215 finished, partial and full ruptures alternate in both: onsets 362 to 512 and 181 to 215 stand.
  30.8 cells (gaps_fine3.sh): partial ruptures confirmed for slip 0.5 with a - b 0.0015 and 0.015 (152; finished), b 0.01 (181; 57 of 58 yr),
  0.005 (215; 34 of 69 yr), two-state 0.4 (256; 30 of 69 yr). Two-state 0.625 (181) only 4 events so far. With a - b 0.015 the order is
  FFp instead of Fp: the sequence depends on the cell size there although the onset does not. gaps_fine4.sh started: two-state 0.2 (512).
- update_figures uses creep_aging_0.005 (steps of 2^(1/4)), load_slip.py the finer runs as well. README section on the onset rewritten.

## Report and one-to-one benchmark (2026-12-25 13:15)

Goal set by the user: document the match with Cattania (2019) and others first, then what W/L and a/b control for the three laws, FD against QD
for aging, attempts at theory; as .md and LaTeX, good enough to share with Cattania.

- report/report.tex is the source, report/tex2md.py makes report.md from it, bench_text.tex holds the benchmark paragraph (interim numbers, to be
  replaced when bench_cattania.py has all runs). LaTeX only on walter: `latexmk -pdf report.tex` there. Do not install packages, ask.
- cattania_fig2a.txt: 88 seismic simulations of her Fig. 2a, digitised. bench_cattania.sh reruns them: fix (a - b 0.005 in the creeping part) on
  knox, mirror (b - a of the locked part) on smokey (32 cores, checked: same events as jackie). bench_cattania.py: table and figure.
  First 59 of 88 (fix): same class 49 of 54, the 5 others one size step from the onset.
- onset_theory.py: S_n = S_full with measured g and L_n, no fitted constant: within a factor of about 2 for both laws. Worked out after the runs.
  Contradicts the threshold of 1.5 S_c for the slip law, so errors partly cancel. Open test: slip a/b 0.875, predicted onset about 59.
- The phi of Cattania (0.71) follows if k is used for k^2 in the elliptic integral (1.43 at 0.64 W); correct 1.61 at 0.66 W, phi 0.62.

### Benchmark, 14:20 (2026-12-25)
- bench_fix 78 of 88 done, bench_mirror 73 of 88 (bench_cattania.txt updated). Same class: fix 67 of 73, mirror 63 of 69 cases with
  events; all exceptions are one size step from an onset. N within 25 percent of hers: fix 26 of 35, mirror 22 of 31.
- Open: she has N about 4 where we have 2 at a/b 0.225 (W/L_inf 62.8), 0.375 (80.6), 0.525 (46.1), 0.675 (41.9), all b 0.01, and 3
  against 2 at 0.75 (52.4, b 0.02). Not a matter of counting: no two events within a day, exact FpFp cycles. Her symbols for b
  were checked on the figure.
- bench_variants.sh (jackie, bench_var/) changes one thing at a time for these five: starting state, cells, extent and friction of
  the creeping part, b. Then `python3 bench_variants.py`. G, cs and the starting state are not given in her paper.

### Benchmark, 20:20 (2026-12-25)
- User: overall agreement of the systematics is sufficient; look for the cause of the remaining difference overnight.
- fix 85 of 88 done (same class 74 of 80), mirror 82 of 88 (72 of 78).
- N 2 here against about 4: unchanged with other starting states (ic2, ic3), with the other b (swapb; this also changes damping
  relative to b sigma by a factor of 2, the only way G and cs enter at fixed W/L_inf, a/b) and, for 3 of 4, with 3.85 cells.
- Still running on jackie: bench_variants.sh (vsW2, vsab15, fine) and bench_variants2.sh (coarse, rtol4, rtol6, and sizes in
  between, to find where more than 2 per cycle begin here). Table: `python3 bench_variants.py`.

### Benchmark and a/b 0.2, 22:40 (2026-12-25)
- N 2 here against about 4 (b 0.01): in between sizes (bench_var/sizes) show that ours also goes from 2 to 3 or 4, at larger W/L_inf:
  0.225 90 to 105 (hers 31 to 63), 0.375 81 to 95 (41 to 81), 0.525 78 to 92 (24 to 46), 0.675 60 to 70 (22 to 42).
- No change with starting state, b, coarse cells, rtol 1e-4 and 1e-6, a - b 0.0015 in the creeping part, or b 0.02 and 0.002 there
  (`--vs_b`, new in gen_antiplane.py; input files without it unchanged). fine and vsW2: 2 of 4 and 3 of 4 finished, no change.
  a - b 0.015 in the creeping part gives N 4 at a/b 0.375, 2 at the others. bench_variants4.sh: 0.03, 0.05, 0.15 (running).
- Two-state law, a/b 0.2, W/L_inf 512: 30.8 cells from the standard start gives 120 full ruptures and no partial one, 15.4 cells
  alternate from event 21 on. The onset 362 to 512 is therefore open. The slip law there has been checked with 30.8 cells only from the
  alternating state (R0.2_512_c30.8, stays alternating, 5 events).
  Running: slip law, standard start, 30.8 cells (gaps_fine5.sh, knox, slip_fine_l); two-state from the alternating state, 30.8
  cells (slip_profiles/cells/T0.2_512_c30.8, jackie, made by refine_checkpoint.py).

### Benchmark, 22:55 (2026-12-25)
- Creeping part a - b 0.03, 0.05, 0.15 (b 0.01 cases): N 4 at a/b 0.225 (62.8) and 0.375 (80.6) as she has, still 2 at 0.525 (46.1) and
  0.675 (41.9). bench_strong (all cases up to 1500 cells with 0.05): same class 43 of the 50 cases finished in all three sets, against
  45 (0.005) and 44 (mirror); onsets move to larger W/L_inf and 0.75 (12.9) has full ruptures only, where she has 2 per cycle with 0.005.
  So the friction of the creeping part changes N, but no single value tried explains the difference. The cause is open.
- fine: 3 of 4 finished, vsW2: 4 of 4, no change. Not tested: other cell size in the creeping part only (she used twice the cell size
  there and reports no effect), her time stepping, values of G and cs directly.
- slip_fine_k 0.75, 128 finished with partial ruptures (30.8 cells): onset 90 to 128 confirmed. update_figures run 22:51; the two-state
  law at a/b 0.2 now shows no partial ruptures up to 512 (30.8 cells replace 15.4), see the runs from the other starts below 22:40.

### Benchmark, 00:30 (2026-12-26)
- b 0.01, creeping part a - b 0.05 (bench_strong, bench_var/sizes50): N goes from 2 directly to 4, as in her Fig. 2a (3 occurs only with 0.005),
  between W/L_inf 31 and 63 (a/b 0.225; hers 31 to 63), 41 and 81 (0.375; hers 41 to 81), 55 and 65 (0.525; hers 24 to 46), 50 and
  60 (0.675; hers 22 to 42). With 0.005: 90 to 105, 81 to 95, 78 to 92, 60 to 70. The remaining offset is at least a factor 1.2
  at 0.525 and 0.675. The onset of partial ruptures fits worse with 0.05 (22:55), so this is not an explanation by itself.
- fine and vsW2 finished for all four b 0.01 cases: no change.
- Two-state law, a/b 0.2, W/L_inf 512, 30.8 cells, from the alternating state: still alternating after 3 cycles (not finished), full only
  from the standard start: depends on the starting state. Enter in other_starts.txt when finished.

### Report updated, 01:10 (2026-12-26)
- report.tex: benchmark section final except for the unfinished cases (fix 85 of 88, mirror 83 of 88), new Table 2 (where N exceeds 2),
  two-state onset at a/b 0.2 changed to none up to 512 (depends on the starting state), slip 0.75 no longer provisional.
- Still running: bench_fix 0.75 (213, 416), 0.9 (66.7); bench_mirror the same with 0.15 (602) and 0.825 (97.3) (0.75 at 416 waits); slip_fine_l
  (knox); two_fine_j 0.625 and FD 0.2 at 80 (jackie). When finished: bench_cattania.py, ./update_figures, bench_text.tex and the last
  item of "Open points" in report.tex, tex2md.py, latexmk on walter.

### Update, 07:10 (2026-12-26)
- two_fine_j a/b 0.625, W/L_inf 181 (two-state, 30.8 cells) finished: partial and full ruptures alternate, onset 128 to 181 confirmed.
- slip_fine_l (slip 0.2, 512, 30.8 cells, standard start) two thirds done, alternating from event 12 of the output on; added to update_figures.
- Benchmark: fix 86 of 88 finished (same class 75 of 81), mirror 85 of 88 (75 of 81); N within 25 percent 30 of 43 in both. Report text, figures
  and README updated and compiled.
- Still running: bench_fix 0.75 (416), 0.9 (66.7); bench_mirror 0.75 (213, 416), 0.9 (66.7); slip_fine_l; FD 0.2 at 80; dense variants 0.75 (52.4).

### Cattania comparison reassessed from her SI, 07:45 (2026-12-26)
- MISSED BEFORE: SI section 6 (p. X-11): "All simulations were run with (a-b)_vs = (b-a)_vw". bench_mirror is her setup, bench_fix is not. The
  "not clear" passage and the question about the creeping part in report.tex/bench_text.tex are wrong; bench_strong (a-b 0.05) is not her setup.
- L_inf in her Fig. S2 (and 20.5 m in Fig. 1c, W 66 m at W/L_inf 3.2) is 1.32 times ours: modulus 40 GPa in the length. Either she ran with 40 GPa
  (bench_mu40) or the runs have an antiplane modulus of 30 and the length uses mu/(1 - nu) or similar (bench_len40: her W/L_inf times 4/3).
  First 50 cases: len40 fits better in class and in cycle time (a/b 0.75, W/L_inf 13: 2.38 yr, hers 2.4, before 1.92); mu40 changes nothing.
  bench_mu.sh, bench_mu.py (bench_mu.txt); gen_antiplane.py has --mu, --cs. The larger cases (N 4 against 2) decide.
- Her Fig. S3 solid curve is reproduced within 0.02 at 11 crack lengths with k passed as the parameter k^2 of the elliptic integral: phi 0.62, not 0.71.
- To do: len40 above 2000 cells; bench_cattania.py, bench_text.tex, Table n4, abstract, conclusions, README.

### 08:05 (2026-12-26)
- FD a/b 0.2, W/L_inf 80 finished (22 events, 17 full): onset 64 to 80 confirmed; fd_runs.txt, figures updated, asterisk removed in report.tex.
- bench_mu.txt, 59 cases: same class 53 (len40), 49 (mirror), 48 (mu40). N 4 against 2: len40 repairs a/b 0.375 (80.6) only, not 0.225 (62.8) or
  0.525 (46.1), and gives 4 at 0.15 (76.5) where she has 2. mu40 has more radiation damping relative to b sigma and N 4 at 0.3 (101), 3.5 at 0.525 (91.6).
- Running on jackie: bench_mu.sh len40 with up to 14000 cells, len40_cs3000 and len40_cs1732 (her c_s is not stated; damping mu/(2 cs)).
- report.tex: 1.3774 L_b explained, creeping part and phi corrected. Not yet rebuilt: benchmark section, table n4, abstract, conclusions wait for these runs.

### 10:00 (2026-12-26): Cattania comparison redone
- c_s 3000 and 1732 m/s (len40): N unchanged at the 2/4 cases tested, class 54 and 53 of 57 against 53. Damping is not the reason there.
- Reading adopted: her W in m with 30 GPa in the runs, 40 GPa only in L_inf (mu/(1-nu), nu 0.25, would give 40). Inferred, not stated by her. Cycle
  times at a/b 0.75 agree at the five sizes finished. bench_cattania.py now uses bench_len40 (main) and bench_mirror; bench_fix is no longer used.
- len40, 75 of 88: class 69 of 73, N 28 of 36. N jumps from 2 to more in her interval in 4 of 9 series, earlier in 2 (b 0.02), later in 3 (b 0.01). Open.
- Running: 8 len40 cases on jackie, mirror 0.75 (213, 416), 0.9 (66.7) on smokey. Not started (above 14000 cells): len40 0.75 (213, 416), 0.825 (97.3),
  0.9 (33, 66.7). When they finish: bench_cattania.py, bench_mu.py, counts in bench_text.tex, abstract, conclusions, README.
