# Hand-off: state of the 2-D antiplane study

State of 2026-12-31, evening. README.md: setup and scripts; report/report.md and RESULTS.md: results; old/HANDOFF_history.md: log up to now.

## Rules

Running programs
- Ask before stopping a process, deleting or moving run directories, `--redo_coarse`, committing or pushing. Never stop all rsf_solve processes.
- One scheduler directory on one host only (the lock does not work between hosts); `--ncpus` is the budget of the whole host.
- Never edit a script that is running in place: write a new file and `mv` it over the old one.
- Never put runs with other cell size, seed or amplitude into slip_space. Slip law: at least 15.4 cells per min(L_inf, L_b).
- LaTeX is on walter. Papers (papers/) and run directories stay out of git.

Results
- One definition for text, table and plot; the definitions are in README.md and antiplane.py. A run is done by its closing
  "wall" line only, and not if it was killed (antiplane.run_finished); call a run "running" only after looking at its process and the end of its log.
- An onset or class needs at least 10 full ruptures after the first quarter, at least 3 partial ones on the partial side, partial ruptures in the
  last quarter, and the finest cells from the standard start on that side (onset_quality.py). Otherwise the report says what it rests on.
- Compare runs one to one with the same definitions, and say what was not checked. A cause is reported only after a test.
- Vary each arbitrary choice (reference time, zone, threshold, window) before interpreting a number, and look at single events before medians.
- Repeating cycles are one sample: count runs, not events. Test a measured input (g, L_n) at the size where it is used.
- Each number in the report comes from a script for exactly the condition in the text; "all", "none", "confirmed" need the list of cases.
- Cells in geom.in to all digits. Until 2026-12-30 gen_antiplane.py wrote 9, which leaves gaps between the cells; without a creeping part
  this started earthquakes too early and gave partial ruptures that are not there (Wu & Chen setup, W/hc 31.5 and 42).
- H-matrix (hmmvp) tolerance 1e-9 (runs/common.sh), never above 1e-6: above 1.2e-6 hmmvp stores the matrix in single precision, which gave
  partial ruptures that the dense matrix does not have (Wu & Chen setup; best practice, tests and timings in ../../test_hmatrix/README.md).
  All map runs of the slip and two-state laws so far had 1e-3 or 1e-2 and are repeated.
- Input of the fully dynamic runs only with fd_check/mkfd.py; the log must say `1 segments`. Limit the memory (`ulimit -v`) of runs on shared hosts.
- After new runs: `./update_figures`, then compare each table of the report with its file, and audit the whole report.

## Running

| host | log | what | then |
|---|---|---|---|
| jackie, smokey, knox (done) | exact_h_slip.log (knox), exact_h_slip2.log (jackie, hmat_test/slip_queue.sh), exact_h_slip_smokey.log | slip and two-state runs next to an onset again, 33 in all, cells to all digits and H-matrix 1e-9, time steps as before (3bs, 1e-5). The aging part (16 runs, creep_long etc.) is not started | `exact_geometry.py exact_h`; the report is on hold until the slip and two-state laws are confirmed |
| knox | exact_h_bench_len40.log (three runs left), exact_h_bench_mirror.log (hmat_test/cattania_mirror.sh) | Cattania benchmark again, all 86 and 88 runs, cells to all digits and H-matrix 1e-9. bench_mirror has the new time steps (5dp, 1e-7), bench_len40 those of before | `exact_geometry.py exact_h`, then bench_cattania.py and the others on the new runs |
| done | - | bin/ was rebuilt on 2026-12-31 16:49 with the new defaults (`5dp`, rtol 1e-7; -imex 1e-4); `../../test_hmatrix/test_sequence_2d.sh` passes with it: the default tolerances of all three packages give the sequence of the dense matrix, the loose ones of hmmvp and HTOOL do not | - |
| done or stopped | exact_aging*.log, exact_slip*.log | the same with the H-matrix still at 1e-3 (exact/): cell positions alone change no kind of sequence in 51 runs. The dense ones are final, the others are replaced by exact_h/ | exact_geometry.txt |
| jackie | hmat_test/ts_slip.log | time steps: the settings are decided (`5dp`, rtol 1e-7, set in run_phase_diagram.py and runs/common.sh; accuracy/README.md). The Cattania set keeps its kinds (57 runs), so the runs with 3bs and 1e-5 stay in use with a creeping part. Three slip-law runs next to an onset are still being repeated. Wu & Chen's fault has to be run again with 5dp and rtol 1e-10 and several disturbances; its c50 runs with 3bs and 1e-7 are not to be used | `ts_slip` against exact_h, then rewrite the section on Wu & Chen, then the aging part of exact_h (not started) |
| jackie | wuchen_starts.log | Wu & Chen (2014) in a whole space with 5dp, rtol 1e-10 and several starts, cells of hc/20, hc/50 and hc/100 (runs/wuchen.sh, wuchen_starts/). The paper has the same sensitivity (section 6.4) and accepts a run if the recurrence time changes by less than 1 percent with half the cell size. wuchen/ has the runs with 3bs, replaced. Result so far: recurrence times and starting ends of this fault are set by rounding errors in the matrix; with an exactly symmetric one the recurrence time at 31.5 is that of the paper, 0.89 (accuracy/symmetry.py, accuracy/README.md). At 42 and 50 only full ruptures; at 63 partial ones are rarer the smaller the errors (13, 12, 6 or 2 of 20 events for 1e-10, 1e-14, none), see the end of this entry. rsf_solve: partial ruptures at 63 from all six starts, N 3.2 to 3.6 with the limit of 0.9 W, but lengths are spread from 0.8 W to W and N is 1.7 to 2.0 with 0.5 W and 4.2 to 5.0 with 0.95 W; give the lengths. At 90 (six starts) one full and two partial ruptures per cycle, as in the paper. Without matrix errors and with tolerance 1e-12 there are only full ruptures at 63 (three starts, 30 events each), with 1e-10 still 1 to 6 of 30 partial: the difference from the paper there is numerical. Cells of hc/40 at 63: also full only. At 90 and 105 one full and two partial ruptures remain without errors. At 75 partial ruptures of the whole fault do not depend on tolerance or cells, but the mirrored half has full ruptures only up to 85. The paper has runs at b/a 2 up to about 60 and at 105 only (Fig. 9), and its b/a 3 and 4 are models E (b 0.003) and D (b 0.004), not b 0.016 as in runs/wuchen.sh: bench_wuchen.py compares b/a 2 only, with the points of Fig. 9. With the parameters of the paper the kinds agree for E at 42.7 and 60 and D at 50; D at 40 is irregular here and full in the paper. This holds with finer cells and tolerance. B agrees at 125.7 and is irregular at 83.8, full in the paper. The partial ruptures of the whole fault begin at W/hc 65 to 67 (b/a 2), 42.7 to 45 (b/a 3, b 0.016), 31.5 to 36 (b/a 4). Going on knox: B at 83.8 with finer cells and tolerance, B at 63 and 70, b/a 1.27 at 112: accuracy/symmetry_b.log | bench_wuchen.py, rewrite the section, replace old/comparison* and old/parameter_map* of that setup |
| done | hmat_test/rounding.log | rsf_solve without rounding of the coordinates (accuracy/README.md): 0.885 yr at W/hc 31.5 as in the paper, 0.820 before. At 63 only full ruptures with exact coordinates and 1e-12 (two starts, 0.940 yr), partial ones with exact coordinates and 1e-10, or rounded ones and 1e-10 (rounded with 1e-12: not run yet). Both remedies are in the source and in gen_antiplane.py; bin/ was rebuilt with them on 2027-01-01 07:45, gives the same matrix as the tested copy; runs started before go on with the old program (if one on knox or smokey stops with a bus error, continue it from rsf_checkpoint.bin). These runs use the copy /tmp/twb_round/bin | if only full ruptures at 63: repeat wuchen_starts with the new generator, dense, 1e-12, with the models D and E of the paper |
| done | hmat_test/solvers.log, hmat_test/solvers/cause | why `rsf_solve` gives 2 to 3 percent shorter times than `accuracy/symmetry.py` on uniform faults: stress and state stored in full, and the constant rounding error of the loading (accuracy/README.md). Tried in a copy, patch in hmat_test/solvers/cause; not in the source | decided 2027-01-01: the source stays as it is, its equations and rates are right; times of uniform faults without a creeping part are quoted to a few percent |
| knox | wuchen_models.log | Wu & Chen (2014) again (`runs/wuchen_models.sh 24 20 /tmp/twb_round/bin/rsf_solve`): exact coordinates, dense, 1e-12, a and b of their models A to E at the sizes of their Fig. 9, three starts each, hc/50 for four of A. Also going: hmat_test/rounding2.log, rounded coordinates with 1e-12 at 63 | `bench_wuchen.py` compares them with Fig. 9, then rewrite the section of the report; wuchen_starts, runs/wuchen.sh and its log are then replaced by these (ask before deleting runs) |
| done | - | the other kernels checked against quadruple precision (2027-01-01), in the source, bin/ not rebuilt with it yet: `dc3dmod.F` lost digits along the strike and dip of a cell (mirrored form in DCCON2), `tdd_coeff.F` has the products of `eval_2dsegment.c`, the triangles the full digits of pi; pi for Fortran is in `src/includes/fortran_constants.h`. Same formulas: old and new agree in quadruple precision. The 2-D antiplane runs here do not use any of them | rebuild bin/ when no runs depend on it |
| knox | fd_check/long.log | fully dynamic: a/b 0.1 at 64 (older version, rsf_fd2) and 0.2 at 80 (corrected, rsf_fd3); 0.2 at 64 is done | update_figures, section on elastodynamics |
| done | fd_check/new_a0.2_54_c15v1long | fully dynamic, a/b 0.2 at 54, 15.4 cells: 45 full ruptures in a row after the first quarter, so that the onset is 54 to 64 | section on elastodynamics |
| jackie | fd_check/long_new.log | long runs with 15.4 cells of the older version again with the corrected one (new_*): still 0.1 and 0.2 at 64. Done, no onset moved: 0.3 at 45 and 64, 0.4 at 38, 0.5 at 27, 0.625 at 16, 0.75 at 11 and 16. At 0.1 the older version has only full ruptures after the first quarter at 64 so far (43, 90 percent done): the onset there is then 64 to 90 | update_figures, compare fd_versions.txt with the section on elastodynamics |

fd_check/long.sh has started the long dynamic runs that are still going and can be deleted when they are done; run_fd.sh does the same.

## Open

0. Benchmark cases with another kind than in Cattania (2019), each with two kinds of cells, two time-step settings and four starts (hmat_test/class_cases.sh, class_table.py):
   the kind is the same in all 11 runs for 8 of 10. a/b 0.3 at 12.5 (len40) has partial ruptures only at the start, full ones later, as published. a/b 0.15 at 18.9
   (mirror) has both kinds, depending on the start. Partial in all runs, published full: a/b 0.15 (len40), 0.525 and 0.675 (both sets).
   Full in all runs, published partial (mirror): a/b 0.225 at 15.1, 0.6 at 8.2, 0.75 at 6.33.
1. Benchmark: the change from 2 to more earthquakes per cycle comes at another size than in Cattania (2019) in 6 of 11 series; bench_len40 a/b 0.75
   (W/L_inf 416) and 0.9 (66.7), about 43000 cells each, were not run. Not known from the paper: moduli and widths, b across the transition, how full
   ruptures are identified and merged, the elliptic parameter behind Fig. S3.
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
3. Slip law with full elastodynamics; slip law at a/b 0.875 with finer cells; onset of Wu & Chen (2014).
4. Then fault networks, with quasi-dynamic ruptures and the aging law.
