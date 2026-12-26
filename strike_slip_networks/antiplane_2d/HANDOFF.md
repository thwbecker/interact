# Hand-off: state of the 2-D antiplane study

State of 2026-12-26. README.md and report/report.md have the results, old/HANDOFF_history.md the log up to now.

## Rules

- Ask before stopping a process, deleting or moving run directories, --redo_coarse, committing or pushing. Never stop all rsf_solve processes.
- Never put runs with other cell size, seed or amplitude into slip_space. Slip law: at least 15.4 cells per min(L_inf, L_b).
- One scheduler directory on one host only; --ncpus is the budget of the whole host (ranks of other drivers are counted).
- Compare runs one to one with the same definitions, and say what was not checked. A cause is reported only after a test.
- LaTeX is on walter. Papers (papers/) and run directories stay out of git.

## Running

| host | runs | log |
|---|---|---|
| jackie | bench_len40: a/b 0.15 (W/L_inf of Cattania 297, 602), 0.675 (169), 0.75 (103, 213), 0.825 (47.7, 97.3), 0.9 (16.6, 33) | bench_len40_l.log, bench_len40_xl.log |
| jackie | bench_var/fine 0.75 (52.4), dense matrix | bench_variants.log |
| smokey | bench_mirror 0.75 (213, 416), 0.9 (66.7) | bench_mirror.log |
| knox | slip_fine_l: slip law, a/b 0.2, 512, 30.8 cells | gaps_fine5.log |
| knox | bench_fix 0.75 (416), 0.9 (66.7): not used any more | bench_fix.log |

Not run: bench_len40 0.75 (416) and 0.9 (66.7), about 43000 cells each. bench_mirror 0.75 (416), with fewer cells, needs about eight days.

## Next

1. When bench_len40, bench_mirror 0.75 (213) and slip_fine_l are done: ./update_figures 1, then the counts in report/bench_text.tex, the abstract, the
   conclusions and open points in report/report.tex, and README.md; report/make_report walter.
2. Open: jump from 2 to more earthquakes per cycle at another size than Cattania in 5 of 9 series; onset of Wu & Chen (2014); drag behind the tip with
   the slip laws; slip law at a/b 0.875 near W/L_inf 59; effect of the creeping part on the onset.
3. Then fault networks, with quasi-dynamic ruptures and the aging law.
