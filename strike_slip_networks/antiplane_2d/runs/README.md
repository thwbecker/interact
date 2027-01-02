# Sets of runs

`sets.txt` lists the runs of the onset maps, their tests and the benchmark against Cattania (2019), one line per setting: law, cells,
length, start, options, and the cases a/b and W/L_inf. `start_sets.py` starts them; finished runs are skipped.

    runs/start_sets.py long_aging --dry          # which runs of a set are missing
    runs/start_sets.py long_aging --cores 40     # start them (rsf_solve and mpirun from the PATH or ../../config.sh)
    runs/start_sets.py all --check               # make all inputs again and compare them with those in the run directories, about a minute

`--check` agrees for all 2836 runs (2027-01-02). To add a set, add a line. Use a new directory for another cell size, seed or amplitude: run_phase_diagram.py
tells runs apart by law, b, a/b and W/L_inf only. ../run_sets.py lists the directories that are used in the maps.

| what | files | runs |
|---|---|---|
| maps, tests, benchmark | start_sets.py, sets.txt | directories named in the table |
| other starting states, one line per run | start_states.sh, start_states.txt | start_states, mixed_start |
| series of all cells next to the onsets | ktip_runs.sh | slip_profiles |
| Wu & Chen (2014), uniform fault in a whole space | wuchen_models.sh | wuchen_models, wuchen_models2 |
| SEAS BP1-QD and BP2-QD | bench_seas.sh | bench_seas |
| existing runs again with exact cells and the H-matrix at 1e-9 | exact_geometry.sh | exact_h |
| fully dynamic runs | ../fd_check/run_fd.sh, long.sh | fd_check |

common.sh has the matrix and the time steps for new runs and starts one run; the three scripts that need it source it.

## Which settings the runs have

| runs | cell positions | H-matrix | time steps |
|---|---|---|---|
| until 2026-12-30 (sets.txt, start_states, slip_profiles) | 9 digits | hmmvp or HACApK 1e-3, some 1e-2; dense below 1500 cells | 3bs, 1e-5 |
| exact_h, slip and two-state laws and bench_len40 | all digits | 1e-9 | 3bs, 1e-5 |
| exact_h/bench_mirror | all digits | 1e-9 | 5dp, 1e-7 |
| wuchen_models | exact | dense | 5dp, 1e-12 |
| wuchen_models2 | exact | dense | the same, with the rsf_solve of 2027-01-01 (stress and state without f0) |
| new ones | exact | 1e-9 | 5dp, 1e-7 |

What these differences do: ../accuracy/README.md and ../../../test_hmatrix/README.md. Each set had a script of its own until 2027-01-02 (git history); sets.txt was made from
the run directories. ../removed_runs.txt lists the runs that were deleted, and why.
