# Hand-off: state of the 2-D antiplane study

State of 2026-12-27. README.md and report/report.md have the results, old/HANDOFF_history.md the log up to now.

## Rules

- Ask before stopping a process, deleting or moving run directories, --redo_coarse, committing or pushing. Never stop all rsf_solve processes.
- Never put runs with other cell size, seed or amplitude into slip_space. Slip law: at least 15.4 cells per min(L_inf, L_b).
- One scheduler directory on one host only; --ncpus is the budget of the whole host (ranks of other drivers are counted).
- Compare runs one to one with the same definitions, and say what was not checked. A cause is reported only after a test.
- LaTeX is on walter. Papers (papers/) and run directories stay out of git.

## Running

Started 2026-12-28 08:27 after a review of the report (predictions and rules fixed before the start):
- jackie, runs/review_runs.sh (logs review_*.log): slip law a/b 0.875, W/L_inf 32 and 45 (review_slip; onset_theory.txt gives an onset of 59 for beta 1
  and 26 for beta 1.5; partial if N > 1.05); two-state law a/b 0.5, W/L_inf 215, 30.8 cells (review_two).
- knox: fd_check/a0.3_45_c15v1long, FD aging, input of a0.3_45_c15v1, three times as long (the onset there rests on 1 partial of 15 events).
When done: first_events.py (reads review_*), update_figures needs the two directories added, then Tables 6 and 8, section 5.2 and the open points of the report.
Not done from the review: different evolution laws in the locked and creeping part (needs a per-cell law in rsf_solve); Yun & Fialko (2025) not read, not cited.

Nothing of the benchmark is running.

bench_len40 has the hmmvp H-matrix (1e-3) above about 2000 cells, the sets of bench_test have the dense matrix; bench_test/dense separates the two.
Not run: bench_len40 0.75 (416) and 0.9 (66.7), about 43000 cells each. Stopped on 2026-12-26 (FAILED in the logs), files and checkpoints kept:
bench_fix and bench_mirror 0.75 (416) and 0.9 (66.7), not used in the report.

## Next

1. Benchmark complete except for the two cases not run; report final for this state. Questions for Cattania: modulus, wave speed and the
   creeping part of each simulation.
2. Open: jump from 2 to more earthquakes per cycle at another size than Cattania in 6 of 11 series; onset of Wu & Chen (2014); drag behind the tip with
   the slip laws; slip law at a/b 0.875 near W/L_inf 59; effect of the creeping part on the onset.
3. Then fault networks, with quasi-dynamic ruptures and the aging law.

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
