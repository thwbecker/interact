# Hand-off: state of the 2-D antiplane study

State of 2027-01-02. README.md: setup and scripts; runs/README.md: sets of runs and their settings; report/report.md and RESULTS.md: results;
accuracy/README.md: time steps and rounding; old/HANDOFF_history.md: log until 2026-12-31.

## Where things stand

| part | state |
|---|---|
| benchmark, Cattania (2019) | done, runs repeated with exact cells and tight matrix: same kind of sequence in 81 of 84 cases, earthquakes per cycle within 25 percent in 36 of 47 (RESULTS.md). The report still has the numbers of the first runs |
| benchmark, Wu & Chen (2014) | kinds as in their Fig. 9 but for three sizes next to a change; last repeat running; section of the report to be rewritten |
| onset maps, aging law | done; repeat with a tight matrix (16 runs next to an onset) not started |
| onset maps, slip law and two state variables | done with a loose H-matrix; runs next to the onsets are being repeated, no onset has moved so far |
| fully dynamic, aging law | done but for one run at a/b 0.1 |
| theory | aging law: plate motion over S_c is about 1 at the onset. Slip laws: not explained (Open, 2) |
| report | on hold until the slip-law repeats are done |

## Rules

Running programs
- Ask before stopping a process, deleting or moving run directories, `--redo_coarse`, committing or pushing. Never stop all rsf_solve processes.
- One scheduler directory on one host only (the lock does not work between hosts); `--ncpus` is the budget of the whole host.
- Never edit a script that is running in place: write a new file and `mv` it over the old one.
- Long sets use a copy of rsf_solve outside bin/, as `make` replaces bin/ under running jobs: these may stop with a bus error and the next ones of the set get the new program.
- Never put runs with other cell size, seed or amplitude into slip_space. Slip law: at least 15.4 cells per min(L_inf, L_b).
- LaTeX is on walter. Papers (papers/) and run directories stay out of git.

Settings of new runs
- Matrix: hmmvp 1e-9, dense for uniform faults without a creeping part; never above 1e-6 (../../test_hmatrix/README.md).
- Time steps: 5dp with 1e-7; 1e-12 and several starts for uniform faults (accuracy/README.md).
- Cells in geom.in to all digits, from gen_antiplane.py; input of fully dynamic runs only with fd_check/mkfd.py, and the log must say `1 segments`.
  Limit the memory (`ulimit -v`) of those on shared hosts.
- After a change of rsf_solve: accuracy/compare_programs.py.

Results
- One definition for text, table and plot; the definitions are in README.md and antiplane.py. A run is done by its closing
  "wall" line only, and not if it was killed (antiplane.run_finished); call a run "running" only after looking at its process and the end of its log.
- An onset or class needs at least 10 full ruptures after the first quarter, at least 3 partial ones on the partial side, partial ruptures in the
  last quarter, and the finest cells from the standard start on that side (onset_quality.py). Otherwise the report says what it rests on.
- Compare runs one to one with the same definitions, and say what was not checked. A cause is reported only after a test.
- Vary each arbitrary choice (reference time, zone, threshold, window) before interpreting a number, and look at single events before medians.
- Repeating cycles are one sample: count runs, not events. Test a measured input (g, L_n) at the size where it is used.
- Each number in the report comes from a script for exactly the condition in the text; "all", "none", "confirmed" need the list of cases.
- After new runs: `./update_figures`, then compare each table of the report with its file, and audit the whole report.

## Running

| host | log | what | then |
|---|---|---|---|
| jackie, smokey | exact_h_slip2.log (hmat_test/slip_queue.sh), exact_h_slip_smokey.log | slip and two-state runs next to an onset again in exact_h, with 3bs and 1e-5 as before: 12 going, two_fine_h a/b 0.3 at 362 and slip_x512 a/b 0.1 at 724 waiting. bin/ was rebuilt on 2027-01-02 09:29, so these two will have the new program. If one of the others stops with a bus error, continue it from rsf_checkpoint.bin with hmat_test/rsf_solve_before_f0, the same version | `exact_geometry.py exact_h`, then exact_h into the maps and the bench scripts |
| jackie | hmat_test/ts_slip.log | slip law next to an onset with 5dp and a tight tolerance: a/b 0.5 at 128 finished, kind unchanged; 0.5 at 152 and 0.4 at 181 going | against exact_h |
| knox | wuchen_models2.log | Wu & Chen with the rsf_solve of 2027-01-01 (`runs/wuchen_models.sh 48 20 /tmp/twb_f0/bin/rsf_solve wuchen_models2`) | `bench_wuchen.py wuchen_models2`, section of the report |
| jackie | fd_check/long_new.log | fully dynamic, a/b 0.1 at 64, 15.4 cells, corrected version (new_*). The others are done and moved no onset. The older version (finished) has only full ruptures there after the first quarter, which would make the onset 64 to 90; the corrected one has 3 partial among 27 events at 66 percent of its length, so this is open until it is done | update_figures, fd_versions.txt, section on elastodynamics |

slip_profiles/ (534 GB, series of all cells, H-matrix at 1e-3) is to be removed once all new runs are analyzed (agreed 2027-01-02), not before: nucleation_length.py, tip_table.py
and report_checks.py read it, and start_states.txt, ktip_runs.sh and the scripts in Open, 2 use it. First keep the scripts in it, and decide which of their results need series from new runs.

After these: the 16 aging-law runs of exact_h. wuchen_starts.log is kept only because slip_queue.sh reads it.

## Open

1. Benchmark: cases with another kind than in Cattania (2019), each with two kinds of cells, two time-step settings and four starts, 11 runs each (hmat_test/class_cases.log).
   Partial in all runs, published full: a/b 0.15 (inferred W), 0.525 and 0.675 (both sets). Full in all runs, published partial (equal W/L_inf): a/b 0.225 at 15.1,
   0.6 at 8.2, 0.75 at 6.33. a/b 0.15 at 18.9 (equal W/L_inf) has both kinds, depending on the start. The change from 2 to more earthquakes per cycle comes at another size in 6 of
   11 series. Not known from the paper: moduli and widths, b across the transition, how full ruptures are identified and merged, the elliptic
   parameter behind Fig. S3.
2. What decides whether a slip-law rupture stops near the onset; drag behind the tip with the slip laws; effect of the creeping part on the onset.
   Found on 2026-12-31 (maps and stored series with the H-matrix at 1e-3 or 1e-2, to be repeated on the new runs; scripts in hmat_test/, not in git):
   - waiting_time.py: above W/L_inf of about 11 the plate motion S between a full rupture and the next event hardly grows with W, while S_c grows
     about as W^(1/2). Aging law: S/S_c reaches about 1 at the onset. Slip and two-state laws: S/S_c is still 1.9 to 3.4 in the largest runs with
     full ruptures only (a/b 0.3 to 0.75), then S drops to less than half in one step of W. The threshold S/S_c of 1.4 separates the two groups
     but does not give the onset.
   - failed_starts.py: no failed acceleration in the locked part near that smaller S in the runs just below the onset.
   - creep_depth.py: depth to which the locked part still creeps (faster than v_pl/10) at S = 25 dc after a full rupture, in L_inf: at most 2.7
     before full ruptures, 2.7 to 5.1 before those that stop; 3.3 separates 134 of 135 intervals of the slip and two-state laws (33 series, cycles
     repeat). Also with S = 10 and 50; not with v_pl/3 or v_pl/100 at all times. Found by looking at the same data; not a cause yet: the test is a
     run restarted after a full rupture with the stress and state near the transition exchanged. Not checked for the aging law.
3. Slip law with full elastodynamics; slip law at a/b 0.875 with finer cells.
4. Uniform fault at W/hc 63: why 5dp and the 8th-order method differ by 3 to 5 percent in the recurrence time (accuracy/README.md).
5. Then fault networks, with quasi-dynamic ruptures and the aging law.
