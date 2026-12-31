# Sets of runs

Each script started one group of run directories (in the directory above) and is kept as the record of its settings; finished runs are
skipped, so a script can be started again. The text at the top of each script has the details. Binaries are copies of rsf_solve in /tmp of
the host, given as an option or set in the script. Scripts with `-hmmvp_tol 1e-3` are the record of runs made until 2026-12-30;
use 1e-9 for new runs (common.sh has it; reasons: ../../../test_hmatrix/README.md). "cells" are per min(L_inf, L_b). ../run_sets.py lists the directories used in the maps.

| script | runs | directories |
|---|---|---|
| **maps** | | |
| ../run_phase_diagram, ../run_convergence | first grid of all laws; both sides of the onsets with finer cells | slip_space, slip_conv |
| gaps_aging_grid.sh | aging-law grid with 15.4 cells | aging_half |
| gaps_aging.sh, gaps_two.sh | sizes near the onsets that were missing, second starting states | slip_conv, slip_ic2, two_ic2 |
| gaps_grid.sh | two-state law matched to the slip law, whole grid | two_grid |
| gaps_fine.sh, gaps_fine2.sh to gaps_fine5.sh, fine_slip_0.3_0.4.sh | partial side of the onsets of the slip and two-state law, 30.8 cells | slip_fine_*, two_fine_*, creep_fine_* |
| fine_onsets.sh | both sides of the aging-law onsets, 30.8 and 61.6 cells | fine_aging_*, finer_aging_*, fine_mixed_* |
| fine_lower.sh | largest sizes with full ruptures only, slip and two-state law, 30.8 cells | fine_lower_*, two_fine_lower |
| long_aging.sh, long_creep.sh | both sides of the aging-law onsets, three times as long | long_aging, creep_long_* |
| slip724.sh, review_runs.sh | slip law at a/b 0.1, W/L_inf 724 and at a/b 0.875; two-state law at a/b 0.5, W/L_inf 215 | slip_x512, review_slip, review_two |
| **creeping part** | | |
| creep_test.sh, creep_test2.sh | other a - b in the creeping part | creep_aging_*, creep_slip_* |
| mixed_law.sh | other law in the creeping part than in the locked part | mixed_as_*, mixed_sa_* |
| mixed_check.sh | the same, longer and with finer cells | mixed_long_*, mixed_fine_* |
| **starting state** | | |
| start_states.sh, start_states.txt | from the state of another run, one line per run in the table | start_states, mixed_start |
| **tip of the rupture** | | |
| ktip_runs.sh | runs repeated or continued with the series of all cells | slip_profiles |
| **benchmark** | | |
| ../bench_cattania.sh, ../bench_mu.sh | cases of Cattania (2019) Fig. 2a | bench_fix, bench_mirror; bench_mu40, bench_len40* |
| bench_test.sh, bench_creep.sh, bench_num.sh, bench_damp.sh, bench_dense.sh, bench_tenth.sh, bench_tenth_h.sh | one change at a time | bench_test/*, bench_test_abshift |
| bench_sizes.sh | sizes between the published ones | bench_test_sizes |
| bench_seas.sh | SEAS BP1-QD and BP2-QD | bench_seas |
| wuchen.sh | Wu & Chen (2014), uniform fault in a whole space | wuchen |
| **repeated runs** | | |
| exact_geometry.sh | existing runs again, with cells to all digits and the H-matrix at 1e-9 | exact_h/* |
| bench_variants.sh, bench_variants2.sh to bench_variants5.sh | tests at equal W/L_inf, before the published length was understood (../old/bench_variants.py) | bench_var, bench_strong |

common.sh has the functions shared by start_states.sh, mixed_check.sh, fine_onsets.sh, wuchen.sh and exact_geometry.sh. gaps_fine.sh and gaps_two.sh call mklarge.py, now
../map_state.py. The fully dynamic runs are started with ../fd_check/run_fd.sh.
