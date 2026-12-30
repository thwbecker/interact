# Hand-off: state of the 2-D antiplane study

State of 2026-12-29, evening. README.md: setup and scripts; report/report.md and RESULTS.md: results; old/HANDOFF_history.md: log up to now.

## Rules

Running programs
- Ask before stopping a process, deleting or moving run directories, `--redo_coarse`, committing or pushing. Never stop all rsf_solve processes.
- One scheduler directory on one host only (the lock does not work between hosts); `--ncpus` is the budget of the whole host.
- Never edit a script that is running in place: write a new file and `mv` it over the old one.
- Never put runs with other cell size, seed or amplitude into slip_space. Slip law: at least 15.4 cells per min(L_inf, L_b).
- LaTeX is on walter. Papers (papers/) and run directories stay out of git.

Results
- One definition for text, table and plot; the definitions are in README.md and antiplane.py. A run is done by its closing "wall" line only.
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
| jackie | fine_one.log | last aging-law onset with 30.8 cells (a/b 0.875, a - b 0.0015, W/L_inf 13.5) | update_figures |
| jackie, smokey | mixed_fine_all.log, start_fine_all.log | all starting-state tests with 30.8 cells | start_table.py, Table tab:start |
| jackie, knox | fine_lower_slip.log, fine_lower_two.log | largest full-only sizes, slip and two-state law, 30.8 cells | run_sets.py, update_figures |
| jackie | mixed_check.log | two laws, longer and finer | onsets_of.py, Table tab:mixed |
| jackie | review_slip | slip law a/b 0.875, W/L_inf 45 | update_figures |
| knox | fd_check/long.log | fully dynamic: a/b 0.1 at 64, 0.2 at 54, 64 and 80, 0.75 at 16 | update_figures, section on elastodynamics |
| knox, smokey | start_states/ | slip law a/b 0.625 at 181 (above) and 128 (30.8 cells) | start_table.py |

report.tex has markers ...PENDING where runs are missing.

## Open

1. Benchmark: the change from 2 to more earthquakes per cycle comes at another size than in Cattania (2019) in 6 of 11 series; bench_len40 a/b 0.75
   (W/L_inf 416) and 0.9 (66.7), about 43000 cells each, were not run. Not known from the paper: moduli and widths, b across the transition, how full
   ruptures are identified and merged, the elliptic parameter behind Fig. S3.
2. What decides whether a slip-law rupture stops near the onset; drag behind the tip with the slip laws; effect of the creeping part on the onset.
3. Slip law with full elastodynamics; slip law at a/b 0.875 with finer cells; onset of Wu & Chen (2014).
4. Then fault networks, with quasi-dynamic ruptures and the aging law.
