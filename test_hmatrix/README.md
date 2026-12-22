# H-matrix tests: settings for small cycle runs, and where the tests are

Start here for the choice of the interaction matrix in `rsf_solve`; the
evidence is in the documents listed below.

## Rules for many small cycle runs

**Scope.** These rules are for ensembles of small quasi-dynamic cycle runs
on planar faults with a regular grid, about 1,000 to 16,000 cells, on one
shared-memory machine, as in the earthquake complexity tests of
`../strike_slip_networks`. They are not a general recommendation. For
large problems, fault networks and irregular grids (e.g. the UCERF
geometries) another package or tolerance may be better: test on that
geometry (last section), and see `large_grids.md` for what was found there.

1. **Package.** hmmvp with its block-relative norm, `-use_hmatrix 4
   -hmmvp_tol 1e-3 -hmmvp_inorm 1` (the defaults of backend 4). It stores
   least, builds quickly, on 4 to 6 ranks was as fast as the best
   alternative at 5,576 cells, and was fastest at 15,770 cells (2-D).
2. **Do not use hmmvp's matrix-relative norm (`-hmmvp_inorm 3`) for
   cycles.** It drops weak far-field blocks, which changes the response to
   uniform slip and with it the recurrence times. Tests before 2026-06-27
   used it.
3. **Alternatives.** HTOOL (`-use_hmatrix 1`, 1e-4) was fastest in 2-D at
   5,576 cells on 12 and more ranks; its build is expensive in 3-D (42 s at
   16,000 cells). HACApK (`-use_hmatrix 3`, `-hacapk_ztol` 1e-1 to 1e-4) has the
   cheapest build and a result that does not depend on the number of
   ranks. Dense (`-use_hmatrix 0`) serves for a few hundred cells and as
   the reference.
4. **Tolerances** are not comparable between packages; compare measured
   errors. Tighter values than above did not change the event statistics.
5. **Ranks.** Parallel efficiency is lost beyond about 8 ranks: run more
   cases side by side rather than one case on more ranks.

   | cells | efficiency (matrix product or step, against 1 rank) | ranks for many runs |
   |---|---|---|
   | 4,000 (3-D, HACApK, five data sets) | 0.95 on 4, 0.73 on 8, 0.47 on 16 | 4 to 8 |
   | 5,576 (2-D, HACApK 1e-6; hmmvp) | 0.94; 0.91 on 4, 0.77; 0.74 on 6, 0.40; 0.41 on 16 | 4 to 6 |
   | 16,000 (3-D, HACApK, six data sets) | 0.82 on 4, 0.72 on 8, 0.56 on 16 (0.34 to 0.75) | 8 |

   For about 1,000 cells and fewer use 1 or 2 ranks (not measured). HTOOL
   keeps gaining to 24 ranks, partly because it is slow on one rank. A
   single urgent run may still gain from up to about 16 ranks.
6. **Threads.** `export OMP_NUM_THREADS=1`, one rank per physical core.
7. **Accuracy needed.** Compare the statistics of the sequence (number of
   events, events per full-rupture cycle, CV of the intervals), not single
   event times: a sequence that does not repeat amplifies any difference.

The 2-D timings are single measurements on a loaded machine.

## Documents

| topic | document |
|---|---|
| method (comparison at equal measured error), norm modes, 3-D one and two faults, 2-D antiplane speed, storage and cycle statistics | `hmat_backend_evaluation.md` |
| two interacting faults, full cycles against dense | `two_fault_cycle_sweep.md` |
| clustering by fault or jointly | `cluster_compression.md` |
| BP5 cycles: tolerance sweep, 1,000 to 64,000 cells | `../scaling_tests/rsf_solve_compression.md` (hmmvp there in mode 3) |
| forward operator, parallel scaling, linear solves | `../scaling_tests/compress_interaction_matrix.md` (hmmvp there in mode 3 where not stated) |
| scripts for scaling tests | `../scaling_tests/README.md` |
| BP5 single-core and MPI scaling on six hosts | `../rsf_solve.md`, sections on benchmarks and parallel scaling |
| comparison with HBI | `../hbi_tests/rsf_solve_vs_hbi_scaling.md` |
| large grids: UCERF (265,464 triangles), rough faults | `large_grids.md` |
| solves on fault networks, preconditioners | `../ucerf/SOLVER_NOTES.md` |
| building the packages | `../hmat/HACApK/README.md`, `../hmat/hmmvp/README_hmmvp_mpi_build.md` |

BigWham and H2OPUS are not recommended for cycle runs
(`../scaling_tests/bigwham_status_note.md`,
`../scaling_tests/compress_interaction_matrix.md`).

## Checks for a new geometry

- Operator error and storage: `sweep_hmat_bAx.sh` (one fault),
  `sweep_hmat_bAx_2fault.sh`, `sweep_coherent_error.sh`. The error for
  uniform slip (coherent error) should be about 1e-5 or smaller.
- Cycle statistics against a dense run with the same input:
  `sweep_rsf_hmatrix.sh` (3-D), or for 2-D
  `../strike_slip_networks/antiplane_2d/test_hmat/run_hmat_check`.
