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
