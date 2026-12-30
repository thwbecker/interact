Log up to 2026-12-29, superseded by ../HANDOFF.md where they differ. The names of scripts are those of the time: mklarge.py is now
../map_state.py, late_events.py part of ../onset_quality.py, creep_test.py part of ../load_slip.py, plot_antiplane.py (functions) ../antiplane.py. Scripts named here may now be in ../runs or ../old.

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
- cattania_fig2a.txt: 88 seismic simulations of their Fig. 2a, digitised. bench_cattania.sh reruns them: fix (a - b 0.005 in the creeping part) on
  knox, mirror (b - a of the locked part) on smokey (32 cores, checked: same events as jackie). bench_cattania.py: table and figure.
  First 59 of 88 (fix): same class 49 of 54, the 5 others one size step from the onset.
- onset_theory.py: S_n = S_full with measured g and L_n, no fitted constant: within a factor of about 2 for both laws. Worked out after the runs.
  Contradicts the threshold of 1.5 S_c for the slip law, so errors partly cancel. Open test: slip a/b 0.875, predicted onset about 59.
- The phi of Cattania (0.71) follows if k is used for k^2 in the elliptic integral (1.43 at 0.64 W); correct 1.61 at 0.66 W, phi 0.62.

### Benchmark, 14:20 (2026-12-25)
- bench_fix 78 of 88 done, bench_mirror 73 of 88 (bench_cattania.txt updated). Same class: fix 67 of 73, mirror 63 of 69 cases with
  events; all exceptions are one size step from an onset. N within 25 percent of theirs: fix 26 of 35, mirror 22 of 31.
- Open: they have N about 4 where we have 2 at a/b 0.225 (W/L_inf 62.8), 0.375 (80.6), 0.525 (46.1), 0.675 (41.9), all b 0.01, and 3
  against 2 at 0.75 (52.4, b 0.02). Not a matter of counting: no two events within a day, exact FpFp cycles. Their symbols for b
  were checked on the figure.
- bench_variants.sh (jackie, bench_var/) changes one thing at a time for these five: starting state, cells, extent and friction of
  the creeping part, b. Then `python3 bench_variants.py`. G, cs and the starting state are not given in their paper.

### Benchmark, 20:20 (2026-12-25)
- User: overall agreement of the systematics is sufficient; look for the cause of the remaining difference overnight.
- fix 85 of 88 done (same class 74 of 80), mirror 82 of 88 (72 of 78).
- N 2 here against about 4: unchanged with other starting states (ic2, ic3), with the other b (swapb; this also changes damping
  relative to b sigma by a factor of 2, the only way G and cs enter at fixed W/L_inf, a/b) and, for 3 of 4, with 3.85 cells.
- Still running on jackie: bench_variants.sh (vsW2, vsab15, fine) and bench_variants2.sh (coarse, rtol4, rtol6, and sizes in
  between, to find where more than 2 per cycle begin here). Table: `python3 bench_variants.py`.

### Benchmark and a/b 0.2, 22:40 (2026-12-25)
- N 2 here against about 4 (b 0.01): in between sizes (bench_var/sizes) show that ours also goes from 2 to 3 or 4, at larger W/L_inf:
  0.225 90 to 105 (theirs 31 to 63), 0.375 81 to 95 (41 to 81), 0.525 78 to 92 (24 to 46), 0.675 60 to 70 (22 to 42).
- No change with starting state, b, coarse cells, rtol 1e-4 and 1e-6, a - b 0.0015 in the creeping part, or b 0.02 and 0.002 there
  (`--vs_b`, new in gen_antiplane.py; input files without it unchanged). fine and vsW2: 2 of 4 and 3 of 4 finished, no change.
  a - b 0.015 in the creeping part gives N 4 at a/b 0.375, 2 at the others. bench_variants4.sh: 0.03, 0.05, 0.15 (running).
- Two-state law, a/b 0.2, W/L_inf 512: 30.8 cells from the standard start gives 120 full ruptures and no partial one, 15.4 cells
  alternate from event 21 on. The onset 362 to 512 is therefore open. The slip law there has been checked with 30.8 cells only from the
  alternating state (R0.2_512_c30.8, stays alternating, 5 events).
  Running: slip law, standard start, 30.8 cells (gaps_fine5.sh, knox, slip_fine_l); two-state from the alternating state, 30.8
  cells (slip_profiles/cells/T0.2_512_c30.8, jackie, made by refine_checkpoint.py).

### Benchmark, 22:55 (2026-12-25)
- Creeping part a - b 0.03, 0.05, 0.15 (b 0.01 cases): N 4 at a/b 0.225 (62.8) and 0.375 (80.6) as they have, still 2 at 0.525 (46.1) and
  0.675 (41.9). bench_strong (all cases up to 1500 cells with 0.05): same class 43 of the 50 cases finished in all three sets, against
  45 (0.005) and 44 (mirror); onsets move to larger W/L_inf and 0.75 (12.9) has full ruptures only, where they have 2 per cycle with 0.005.
  So the friction of the creeping part changes N, but no single value tried explains the difference. The cause is open.
- fine: 3 of 4 finished, vsW2: 4 of 4, no change. Not tested: other cell size in the creeping part only (they used twice the cell size
  there and reports no effect), their time stepping, values of G and cs directly.
- slip_fine_k 0.75, 128 finished with partial ruptures (30.8 cells): onset 90 to 128 confirmed. update_figures run 22:51; the two-state
  law at a/b 0.2 now shows no partial ruptures up to 512 (30.8 cells replace 15.4), see the runs from the other starts below 22:40.

### Benchmark, 00:30 (2026-12-26)
- b 0.01, creeping part a - b 0.05 (bench_strong, bench_var/sizes50): N goes from 2 directly to 4, as in their Fig. 2a (3 occurs only with 0.005),
  between W/L_inf 31 and 63 (a/b 0.225; theirs 31 to 63), 41 and 81 (0.375; theirs 41 to 81), 55 and 65 (0.525; theirs 24 to 46), 50 and
  60 (0.675; theirs 22 to 42). With 0.005: 90 to 105, 81 to 95, 78 to 92, 60 to 70. The remaining offset is at least a factor 1.2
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

### Cattania comparison reassessed from their SI, 07:45 (2026-12-26)
- MISSED BEFORE: SI section 6 (p. X-11): "All simulations were run with (a-b)_vs = (b-a)_vw". bench_mirror is their setup, bench_fix is not. The
  "not clear" passage and the question about the creeping part in report.tex/bench_text.tex are wrong; bench_strong (a-b 0.05) is not their setup.
- L_inf in their Fig. S2 (and 20.5 m in Fig. 1c, W 66 m at W/L_inf 3.2) is 1.32 times ours: modulus 40 GPa in the length. Either they ran with 40 GPa
  (bench_mu40) or the runs have an antiplane modulus of 30 and the length uses mu/(1 - nu) or similar (bench_len40: their W/L_inf times 4/3).
  First 50 cases: len40 fits better in class and in cycle time (a/b 0.75, W/L_inf 13: 2.38 yr, theirs 2.4, before 1.92); mu40 changes nothing.
  bench_mu.sh, bench_mu.py (bench_mu.txt); gen_antiplane.py has --mu, --cs. The larger cases (N 4 against 2) decide.
- Their Fig. S3 solid curve is reproduced within 0.02 at 11 crack lengths with k passed as the parameter k^2 of the elliptic integral: phi 0.62, not 0.71.
- To do: len40 above 2000 cells; bench_cattania.py, bench_text.tex, Table n4, abstract, conclusions, README.

### 08:05 (2026-12-26)
- FD a/b 0.2, W/L_inf 80 finished (22 events, 17 full): onset 64 to 80 confirmed; fd_runs.txt, figures updated, asterisk removed in report.tex.
- bench_mu.txt, 59 cases: same class 53 (len40), 49 (mirror), 48 (mu40). N 4 against 2: len40 repairs a/b 0.375 (80.6) only, not 0.225 (62.8) or
  0.525 (46.1), and gives 4 at 0.15 (76.5) where they have 2. mu40 has more radiation damping relative to b sigma and N 4 at 0.3 (101), 3.5 at 0.525 (91.6).
- Running on jackie: bench_mu.sh len40 with up to 14000 cells, len40_cs3000 and len40_cs1732 (their c_s is not stated; damping mu/(2 cs)).
- report.tex: 1.3774 L_b explained, creeping part and phi corrected. Not yet rebuilt: benchmark section, table n4, abstract, conclusions wait for these runs.

### 10:00 (2026-12-26): Cattania comparison redone
- c_s 3000 and 1732 m/s (len40): N unchanged at the 2/4 cases tested, class 54 and 53 of 57 against 53. Damping is not the reason there.
- Reading adopted: their W in m with 30 GPa in the runs, 40 GPa only in L_inf (mu/(1-nu), nu 0.25, would give 40). Inferred, not stated by their. Cycle
  times at a/b 0.75 agree at the five sizes finished. bench_cattania.py now uses bench_len40 (main) and bench_mirror; bench_fix is no longer used.
- len40, 75 of 88: class 69 of 73, N 28 of 36. N jumps from 2 to more in their interval in 4 of 9 series, earlier in 2 (b 0.02), later in 3 (b 0.01). Open.
- Running: 8 len40 cases on jackie, mirror 0.75 (213, 416), 0.9 (66.7) on smokey. Not started (above 14000 cells): len40 0.75 (213, 416), 0.825 (97.3),
  0.9 (33, 66.7). When they finish: bench_cattania.py, bench_mu.py, counts in bench_text.tex, abstract, conclusions, README.

# Log of 2026-12-26 to 2026-12-29

## Remaining differences from Cattania (2019), under test since 2026-12-26 11:00

- Differences (their W in m, our N): onset one step earlier here at a/b 0.15, 0.3, 0.525, 0.675; change from 2 to more earthquakes per cycle earlier at
  0.15, 0.3 (b 0.02), later at 0.225, 0.525, 0.675 (b 0.01). For equal a/b and W/L_inf, b enters our equations only through the damping.
- Not the reason: merging of events (0 s to 1 h), wave speed where tested, a different length for one b (L_inf in their Fig. S2 has 40 GPa for both b).
- Slow transients here: a/b 0.3, W/L_inf 12.5 has full ruptures only after 14 events (as theirs); 0.675, 41.9 drifts from 3 to 2 (theirs 4).
- a - b 0.01 in the creeping part of all cases gives theirs at 0.225 (62.8) and 0.675 (10.7), but not a better agreement overall.
- Running: runs/bench_test.sh (sets swap, ab0.005, ab0.02, ab0.05 on knox; ic3, vsW2 on smokey) -> bench_test.py; runs/bench_sizes.sh (sizes in between, jackie)
  -> bench_sizes.py. The symbols at b 0.01 in Fig. S2 have L_inf up to 7 percent apart within one a/b (11.1 to 12.0, 24.2 to 24.7, 82 to 90 m), so their a may
  not be exactly that of the series: not tested.

### Test started 2026-12-26 14:18: one creeping part for all cases
Seen in bench_test (three classes: full ruptures only, up to 2.5, more than 2.5 per cycle; cases above 5 L_inf finished so far):
a - b 0.005 in the creeping part gives their class in 21 of 21 cases at b 0.02 (17 with the mirrored value), 16 of 21 at b 0.01;
a - b 0.02 in 14 of 21 at b 0.02 and 19 of 21 at b 0.01 (16 mirrored). Picked after seeing the results, from four values per b.
A single creeping part with a 0.025 would have a - b 0.005 at b 0.02 and 0.015 at b 0.01. It contradicts SI "(a-b)vs = (b-a)vw",
except at a/b 0.75, b 0.02, the case given in the main text.
Prediction, written before the runs: `runs/bench_creep.sh` with 0.005 at b 0.02 (a/b 0.15@150,297; 0.3@204; 0.6@133; 0.9@8.13,16.6,
none of them used above) and 0.015 at b 0.01 (all up to 5000 cells) agrees better with their N than bench_len40 on the same cases.
0.525@46.1 and 0.675@41.9 (theirs 4, here 2) are not repaired by any a - b tried. `fine` (15.4 cells, to 5400 cells) started on knox and `vsW2` up to 5400 cells on smokey at 17:15.
Interim 17:15: b 0.01 with 0.015: full/partial class 31 of 31 (29 mirrored), rms of ln N 0.323 (0.409); not independent, since 0.01
and 0.02 had been seen. New cases at b 0.02 with 0.005: 0.15@150 2.97 (theirs 3.53, mirrored 3.51), 0.9@8.13 1.20 (theirs 1.43, mirrored
1.46): both slightly worse than mirrored. Four of the six still running.
19:55: 0.3@204 (0.005) 4.00, theirs 3.91, mirrored 4.00. `fine`: onsets at 0.15, 0.525, 0.675 unchanged, 0.225@62.8 goes from 2.00 to 3.96 (theirs
3.91): cases next to a change depend on the cell size. Their event threshold (0.1 m/s) is ours. Started on jackie: `runs/bench_num.sh`
abshift (bench_abshift.py) and rtol6 (bench_test.py), log bench_num.log.
2026-12-27 01:30: rtol 1e-6, 15.4 cells and a/b +-0.015 at the same W remove none of the onset differences at 0.15, 0.525, 0.675, and
0.525@46.1 stays at 2; 0.675@41.9 is 3.05 with a/b 0.66. Against one creeping part: 0.375@164 with 0.015 gives 7.85 (theirs 4.02,
mirrored 4.00). Started: `runs/bench_damp.sh`, wave speed 346 to 34640 m/s (damping 10 to 0.1 times ours) for the nine cases that
differ (bench_damp_jackie.log, bench_damp_knox.log).
02:15: damping 10 to 0.1 times ours does not explain the differences either; early cycles (bench_early.py) neither, except 0.675@41.9, which
has 3 per cycle for the first 7 to 17 cycles. Report section 3.1 and README updated. Still to add: 0.6@133, 0.15@297, 0.9@16.6 with 0.005,
rest of vsW2.
02:45: cells twice as large in the creeping part (gen_antiplane.py --vs_cell 2, set vscell2): no difference removed except 0.3@12.5; 0.675@41.9
3.00. One creeping part, new cases at b 0.02: 0.6@133 3.00 (theirs 3.91, mirrored 3.46); 0 of 4 closer to theirs than mirrored, 3 further away:
the prediction failed. bench_len40: 83 of 88 finished; 0.825@47.7 2.15 (theirs 4.02) is a tenth case that differs, not tested further.
02:50: runs/bench_tenth.sh on jackie: 0.825@47.7 with six of the changes (bench_tenth.log).
05:20: vscell2 complete (68 cases, class 65, bench_len40 64). Started runs/bench_dense.sh (knox) and runs/bench_tenth_h.sh (jackie, knox).
05:30: dense against H-matrix: 0.3@101 3.94 and 3.94, 0.675@41.9 2.44 and 2.38, so the table of tests is not affected; larger cases of the control still computing.
07:38: stopped the six dense runs of 0.825 (47.7) (runs/bench_tenth.sh, superseded by bench_tenth_h.sh), agreed; files kept in bench_test/<set>. bench_test/dense complete.
07:45: bench_len40 0.825@97.3 done, 3.49 (theirs 4.04): 84 of 88 finished, class 78 of 82, N 34 of 45. Report and README updated, report built.
09:25: tenth case 0.825@47.7 (theirs 4.02, here 2.15): ab0.005 3.87, ab0.01 4.48, ab0.02 4.00; ic2 2.15, rtol6 2.12, vscell2 2.09: only the
creeping part changes it. 0.9@33 3.06 (theirs 4.14), jump in their interval. 0.15@297 with 0.005 3.96 (theirs 4.14, mirrored 5.00). vsW2 0.45@125 4.00.
13:00: vsW2 complete: 0.15@150 4.00 (theirs 3.53, W 3.51), 0.375@164 4.00; fixes 0.225@62.8, 0.3@12.5, 0.525@11.6, loses partial ruptures at 0.45@15.6 and 0.6@8.2; class 65 of 69 (64 of 68). In report.
21:20: bench_len40 0.75@213 done: 6.96 (theirs 7.12), cycle 11.54 yr (theirs 11.27 to 13.10): 86 of 88, class 80 of 84, N 35 of 47. Left: ab0.005 0.9@16.6 on knox (93 percent). Then the final report and the email.
03:00: ab0.005 0.9@16.6 2.29 (theirs 2.40, mirrored 2.00). Six new cases at b 0.02: 3 further, 1 equal, 2 closer. All benchmark runs done, final report built.
2026-12-28: Gu et al. (1984) and Becker (2000) read, in papers/, cited. Becker eq. 10 lacks a plus sign before the root in print; gen_antiplane.py and ode_2sv_rsf have it right
(checked against Gu eq. 12b and Table 1 and eigenvalues). All 114 two-state runs: critical stiffness and fracture energy equal to the one-state slip law.
SEAS paper (Erickson et al., 2020) in papers/, cited. BP1-QD over 3000 yr 78.34 yr (the 78.2 quoted before was the second interval of a short run); BP2-QD 21 events as
Cattania's code (bench_seas.txt). READMEs of the repository updated, rsf_solve_help.txt regenerated; fully_dynamic/docs left to the session working there.

## Runs and results of 2026-12-28 and 2026-12-29

Started 2026-12-28 19:42, to close the gaps named in the review of the report before it is sent out:
- jackie, runs/mixed_law.sh (mixed_*.log): different evolution laws in the locked and creeping part, mixed_as_* (locked aging, creeping slip, all
  a/b), mixed_sa_* (locked slip, creeping aging, a/b 0.5), each for a - b 0.0015, 0.005, 0.015. Controls: creep_*. Read with onsets_of.py.
- jackie, since 08:27: review_slip, slip law a/b 0.875, W/L_inf 32 and 45 (onset predicted at 59 for beta 1, 26 for beta 1.5; partial if N > 1.05).
- smokey, runs/start_states.sh (start_states*.log): largest size with full ruptures only, started from an alternating state, as long as the standard runs.
  "p" in the name: the state before a partial rupture of the source.
- smokey, runs/long_aging.sh: aging law on both sides of each onset, three times as long.
- knox, fd_check/long.sh (fd_check/long.log): both sides of the FD onsets, three times as long. a0.3_45_c15v1long is done: 44 full ruptures after the first
  quarter, so the onset there is 45 to 64, not 38 to 45 (one early partial rupture).
- knox, runs/fine_slip_0.3_0.4.sh (slip_fine_n.log): slip law 0.3@362, 0.4@256 with 30.8 cells from the standard start, starts when cores are free.
- smokey, start_states.sh ... fine: queued behind the other two (start_states_fine.log).
Results 2026-12-28 23:00: long_aging leaves the seven onsets done (a/b 0.1 to 0.75) as they are. Alternating start: aging returns to full only at all eight
  a/b. FD long: 0.4 (32 to 38), 0.5 (23 to 27), 0.625 (13.5 to 16), 0.75 (9.5 to 11) confirmed. mixed_as_0.005 is one (a/b 0.1, 0.5) or two steps (0.2, 0.3,
  0.4, 0.625, 0.75) above the one-law aging onset, a factor of 1.2 to 1.4 between the interval centres; mixed_sa a/b 0.5: 64 to 90, 152 to 181, 90 to 128 for 0.0015, 0.005, 0.015 (one law: 128 to 152, 181 to 215, 128 to 152).
  Stopped at 22:56, far above the onset, to free cores: mixed_sa_0.0015 256, mixed_sa_0.015 215 and 256 (FAILED in the logs, files kept).
  2026-12-29 01:13: mixed_as_0.0015 and 0.015 run side by side (mixed_as_rest.log), mixed_law.sh changed accordingly. Slip law 0.4 at 256 partial also with 30.8
  cells; slip law 0.875 at 32 full ruptures only.
  03:50: slip law 0.875: full only at 32, partial at 45 (half finished, period of 4: FFFp): onset 32 to 45. Alternating start: slip law 0.2, 0.3, 0.4 full only.
  slip_fine_n: 0.3 at 362 and 0.4 at 256 partial with 30.8 cells. analyze() leaves out the first quarter; count early events from rsf_catalog.dat.
  report.tex has markers ...PENDING where runs are missing; none may be left when it is sent.
  2026-12-29 05:25: FD a/b 0.2 at 64 (15.4 cells), full only in the standard run after the first quarter (16 events), has partial ruptures at 0.38 and 0.41 of the
  long run (42 percent done): onset 54 to 64 or 64 to 80, open. Started on knox: fd_check/new_a0.2_54_c8v1long. FD 0.1 at 45: 36 of 36 full (long, done).
  Locked aging, creeping slip, a - b 0.0015: 0.875 full only up to 13.5; only 0.75 at 54 still runs. Slip law 0.5 at 181, alternating start, 30.8 cells:
  one partial rupture, then full only (11 percent done).
  05:20: jackie, runs/long_creep.sh (long_creep.log; creep_long_0.0015, creep_long_0.015): both sides of the aging-law onsets of Table tab:vs, three times as long.
  08:25: long_creep done, no onset changes (onset_quality.txt now uses these runs). long_aging 0.875 at 8 done, 41 full only; 9.5 still runs. All mixed_as sets done.
  The user holds the report until the morning of 2026-12-30.
  08:33: jackie, runs/mixed_check.sh sets (mixed_check.log: mixed_long_*, mixed_fine_*) and start (mixed_start.log): tests of Table tab:mixed. mixed_fine_0.015
  done: a/b 0.3 partial at 16, full only at 19, partial at 23 also with 30.8 cells. knox: fd_check/a0.75_16_c15v1long (partial ruptures end at a third of the run).
  08:45: audit of the report by a reader without the conclusions; 23 findings, corrected in report.tex, bench_text.tex, bench_app.tex, README.md.
- 10:50: starting-state tests with two laws done (mixed_start): a - b 0.015, a/b 0.3, W/L_inf 16 has full ruptures only from the full state of 19, alternation from the
  standard start; the sizes with full ruptures only above the onset (19; 23 and 27 at a - b 0.0015, a/b 0.75) stay full from both kinds of start. One law, aging: a/b 0.625 at 9.5
  also has both (start_states/aging_0.625_9.5_above*; alternation from the standard start), 11 only alternation. Running: `runs/mixed_check.sh onsets 4` (jackie, mixed_onsets.log),
  `runs/start_states.sh ... above` and `... creep` (knox, start_above.log, start_creep.log), long_aging_fine 0.625@9.5 with 30.8 cells (jackie).
  Report: STARTPENDING2 and MIXSTARTPENDING mark the sentences to be rewritten.
- 12:35: starting-state tests of all onsets done (sequences: next line when a table is written). Both sequences next to an onset: one law, aging: a/b 0.625, 0.875 at a - b 0.005;
  0.2, 0.4, 0.625 (upper side full from a full state) and 0.875 (lower side alternating from an alternating state) at 0.015; none of six at 0.0015. Two laws: 0.1, 0.4 at 0.005;
  0.1, 0.2, 0.3, 0.4, 0.625 at 0.015. Two laws, a - b 0.0015, a/b 0.75, W/L_inf 23: FFFp repeating with 30.8 cells, full only with 15.4 (80 events); 27 full with both.
  The aging onsets had never been run with 30.8 cells. Running: `runs/fine_onsets.sh one` and `two` (jackie, fine_one.log, fine_two.log), `runs/mixed_check.sh next` (mixed_next.log),
  `runs/start_states.sh ... next` (knox, start_next.log). Then rewrite section 3 "Starting state", the two-law paragraph, table captions, abstract and conclusions.
- 13:20: FD: new_a0.875_11_c8v1long done, FFp to the end. new_a0.2_54_c8v1long done: 2 partial of 61 (0.54, 0.71 of the run), N 1.047: just below the limit, "any partial" would put the
  onset below 54. Started new_a0.2_54_c15v1long (knox, 8 threads, about a day). a0.2_64_c15v1long at 57 percent: partial ruptures recur, so 64 is the partial side: onset 54 to 64
  by N. Expected left at 13:15: 0.3@64 3 h, 0.75@16 9 h, 0.2@64 13 h, 0.1@64 48 h, 0.2@80 63 h. mixed_finer 23 about 17:30.
- 13:20: `start_table.py` (start_table.txt) summarises all starting-state runs; report sections "Starting state" (new table), two laws, abstract, conclusions and README rewritten.
  Left: FINER23PENDING (mixed_finer_0.0015, 61.6 cells), cell check of the onsets (fine_aging_*, fine_mixed_*; a - b 0.005 done for seven a/b, no change). New for git: start_table.py,
  start_table.txt, runs/fine_onsets.sh.
- 17:00: a/b 0.75, a - b 0.015: onset 13.5 to 16 (30.8 and 61.6 cells, 90 recurrence estimates), and 16 stays full from full ruptures: 7 of 22 one-law series have both. tab:vs, tab:start, README changed;
  first_events.py, update_figures, onset_quality.py now read the fine_aging_* sets (not yet rerun: first_events.py, update_figures, late_events.py; do so when fine_aging_0.0015 0.875 is in).
  Two laws, a - b 0.015, a/b 0.1: with 30.8 cells 23 and 27 are partial from full ruptures as well: not a series with both states; 6 of 17 after the runs below. Started:
  jackie `runs/mixed_check.sh fine_all 8` (mixed_fine_all.log; 3 at a time since 16:50, xargs -USR1 raises it) and smokey `runs/start_states.sh ... fine_all` (start_fine_all.log): all starting-state tests
  with 30.8 cells; then start_table.py, tab:start and text (5 places: abstract, starting state, two laws, conclusions, README) for 30.8 cells.
  jackie `runs/fine_lower.sh slip`, knox `runs/fine_lower.sh two` (fine_lower_slip.log, fine_lower_two.log): largest full-only sizes of the slip and two-state law with 30.8 cells, 3 to 9 h each.
- 16:15: cell check of the one-law and two-law aging onsets with 30.8 cells: a - b 0.005 complete (8 of 8, both laws all but 0.875 with two laws, running), a - b 0.015 two laws 7 of 7 unchanged,
  one law 7 of 8 unchanged; **a/b 0.75, a - b 0.015: alternation at 16 with 30.8 cells, full only with 15.4 (also three times longer)**: onset below 16, tab:vs has to change. Running: knox, `runs/fine_onsets.sh next`
  (fine_aging_0.015_next: 9.5, 11, 13.5 with 30.8 cells; finer_aging_0.015: 16 with 61.6; fine_next_knox.log); jackie, `... long` (fine_aging_long_0.015, 16, 90 recurrence estimates);
  smokey, `runs/start_states.sh ... cells` (start_cells.log). fine_aging_0.0015 half done. The lock of run_phase_diagram.py is per host: never two hosts on one directory
  (finer_aging_0.015/*.failed.1 is a duplicate stopped after a minute). mixed_finer 23 with 61.6 cells: FFFp to the end, as with 30.8. FD 0.3 at 64 long done: 22 partial of 58, onset 45 to 64 stays.
- 10:50: `report_checks.py` (report_checks.txt): error of K, time of afterslip, merging of events; the statement that merging changes almost no case was wrong and is corrected. New for git: report_checks.py, report_checks.txt.
onset_quality.py lists what each onset rests on (events, late partial ruptures, cells); FD a/b 0.1 at 64 has none in the last quarter either.
Done: two-state law a/b 0.5, W/L_inf 215: partial ruptures, onset 181 to 215 as for the slip law. creep_work.py: g changes little with a - b of the
creeping part. late_events.py: the quasi-dynamic onsets hold to the end of the runs. -state_law_file (rsf_solve) with one law gives the same catalogs as -state_law.
When done: fd_check/fd_table.py, update_figures, first_events.py, late_events.py, onsets_of.py, then the report (Tables 6 to 8, sections 4, 5.2, open points).

Nothing of the benchmark is running.

bench_len40 has the hmmvp H-matrix (1e-3) above about 2000 cells, the sets of bench_test have the dense matrix; bench_test/dense separates the two.
Not run: bench_len40 0.75 (416) and 0.9 (66.7), about 43000 cells each. Stopped on 2026-12-26 (FAILED in the logs), files and checkpoints kept:
bench_fix and bench_mirror 0.75 (416) and 0.9 (66.7), not used in the report.
