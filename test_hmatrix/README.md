# H-matrices in interact and rsf_solve: best practice, and where the tests are

Start here to choose the interaction matrix. The evidence is below and in
the documents listed further down. `rsf_solve -h` prints the options with
their default values; the defaults are set in one place,
`set_hmat_defaults_and_options` in `../src/petsc_matrix_operations.c`.

## Best practice

| problem | matrix |
|---|---|
| below about 2,000 cells, and every reference | dense, `-use_hmatrix 0` |
| earthquake sequences, 2-D | hmmvp, `-use_hmatrix 4 -hmmvp_tol 1e-9` (default 1e-6); a tight tolerance costs next to nothing |
| earthquake sequences, 3-D, to 16,000 cells | HTOOL `-use_hmatrix 1` (1e-6), or HACApK `-use_hmatrix 3` (1e-8): the defaults. hmmvp at 1e-6 has the smaller error, but builds 17 times slower than HTOOL |
| earthquake sequences, 3-D, larger, or fault networks | open: start from the defaults and test. HTOOL took over an hour to build at 64,000 cells with the settings of June 2026 (`../scaling_tests/rsf_solve_compression.md`) |
| one solve for slip on a large network | hmmvp, `-use_hmatrix 4 -hmmvp_tol 1e-3`, given explicitly (`large_grids.md`, `../ucerf/SOLVER_NOTES.md`) |

1. **Keep the default tolerances for earthquake sequences**, or use tighter
   ones. Errors of the matrix of about 1e-6 gave partial ruptures that the
   dense matrix does not have (next section).
2. **Never run hmmvp above 1.2e-6 for sequences.** It then stores the whole
   matrix in single precision, whatever the precision of the program.
   `rsf_solve` prints a warning.
3. **Do not use hmmvp's matrix-relative norm (`-hmmvp_inorm 3`) for
   sequences.** It drops weak far-field blocks, which changes the response to
   uniform slip and with it the recurrence times. It was also stored in
   single precision at 1e-7 in our test. Tests before 2026-06-27 used it.
4. **Compare measured errors, not tolerances**: the same number means
   errors that differ by orders of magnitude between packages and norms. The
   error for uniform slip should be about 1e-7 or smaller.
5. **Before using a looser tolerance**, compare the sequence itself with that
   of the dense matrix, for a fault near a change of behavior. Small errors
   of the product, or of a few event times, do not show the problem.
6. **Repeat a surprising result** with the dense matrix, finer cells and
   another time-step tolerance. Close to a change of behavior the sequence
   depends on all of them, not on the matrix alone.
7. **Give positions in geom.in to all digits** (`%.17e`). Rounding to 9 digits
   leaves gaps between the cells, which had the same effect as a loose matrix.
   Best are cell sizes with few binary digits, so that distances are exact
   (`gen_antiplane.py`, cells on a line).
8. **Ranks: 4 to 8 per run**, and more runs side by side (table below).
   `export OMP_NUM_THREADS=1`, one rank per physical core.
9. **Compare statistics** (number of events, events per full rupture, CV of
   the intervals), not single event times: a sequence that does not repeat
   amplifies any difference.

Scope: measured for quasi-dynamic runs on planar faults with a regular grid,
1,000 to 20,000 cells, on shared-memory machines. Other problems need their
own test (last section).

| cells | parallel efficiency (product or step, against 1 rank) | ranks for many runs |
|---|---|---|
| 4,000 (3-D, HACApK, five data sets) | 0.95 on 4, 0.73 on 8, 0.47 on 16 | 4 to 8 |
| 5,576 (2-D, HACApK 1e-6; hmmvp) | 0.94; 0.91 on 4, 0.77; 0.74 on 6, 0.40; 0.41 on 16 | 4 to 6 |
| 16,000 (3-D, HACApK, six data sets) | 0.82 on 4, 0.72 on 8, 0.56 on 16 (0.34 to 0.75) | 8 |

For about 1,000 cells and fewer use 1 or 2 ranks (not measured). HTOOL keeps
gaining to 24 ranks, partly because it is slow on one rank. A single urgent
run may still gain from up to about 16 ranks. HACApK gives the same result on
any number of ranks; hmmvp and HTOOL differ by rounding.

## Which faults are sensitive (2026-12-31)

Velocity-weakening faults without a creeping part amplify small errors
exponentially before an earthquake, by five orders of magnitude or more. With a
creeping part they do not: a tolerance of 1e-6 (hmmvp) shifted events by less than 1e-6
of a cycle, against 0.1 to 0.5 cycles without one (W/L_inf 22; mechanism, tests and time
steps in `../strike_slip_networks/antiplane_2d/accuracy/README.md`). The next section is for a fault
without a creeping part, the most sensitive case found. The defaults are chosen for it.

## Tolerance: errors of 1e-6 can change the sequence (2026-12-31)

A uniform antiplane fault in a whole space without creeping parts, after
Wu and Chen (2014), just below the size at which partial ruptures begin:
W/hc 42 with b/a 2 (2,100 cells) and W/hc 31.5 with b/a 3 (1,575 cells).
Same input, only the matrix changed.

| matrix | stored as | ruptures on both faults |
|---|---|---|
| dense | double | full |
| hmmvp 1e-3, 1e-5, 1.3e-6 | **single** | **full and partial** |
| hmmvp 1e-6, 1e-7, 1e-9 | double | full |
| HTOOL 1e-4 | double | **full and partial** |
| HTOOL 1e-6, 1e-8 | double | full |
| HACApK 1e-2, 1e-4 | double | full |

`./test_sequence_2d.sh` repeats the main part of this in one to two minutes
(W/hc 31.5, first two cycles) and tests any other setting:

    ./test_sequence_2d.sh rsf_solve 5 4 "-use_hmatrix 3 -hacapk_ztol 1e-1"

- hmmvp switches to single precision when the tolerance (block-relative norm)
  is above 10 times the single precision epsilon, 1.2e-6
  (`Compressor::FinalizeTol`). The error then stays at 2e-6 to 2e-5 however
  tight the tolerance. This also explains the error floor of hmmvp in older
  tables, where 1e-4 and 1e-5 have the same error.
- What counts is the error, not the precision as such: HTOOL at 1e-4 is in
  double precision, has an error of 6e-7 to 2e-6 and fails too.
- Faults with a creeping part were less sensitive: 11 benchmark cases
  (2,076 to 3,368 cells, aging law) have the same kind of sequence with 1e-3
  and dense, 8 of them with every event of the same kind.
- The dense matrix agrees with the exact kernel to 1e-12 per entry, and to
  4e-10 for uniform slip (2,500 cells). It does not make a sequence certain:
  at W/hc 50 (b/a 2) partial ruptures appear with the dense matrix and a
  time-step tolerance of 1e-7, but not with 1e-5 (hmmvp 1e-9). Being tested.
- Not tested: whether sequences in 3-D or on fault networks change. Results
  there with looser values are open in this respect.

2-D, half-space, time per product in ms on 4 ranks of knox (single
timings, scatter up to a factor of about 1.5) and error for one smooth
slip vector:

| cells | dense | hmmvp 1e-3 | 1e-7 | 1e-9 | HACApK 1e-8 | HTOOL 1e-8 | error of hmmvp 1e-3; 1e-7; 1e-9 |
|---|---|---|---|---|---|---|---|
| 1,000 | 0.035 | 0.051 | 0.059 | 0.082 | 0.053 | 0.036 | 2e-6; 2e-12; 3e-14 |
| 2,000 | 0.13 | 0.17 | 0.16 | 0.11 | 0.12 | 0.087 | 3e-6; 4e-12; 5e-14 |
| 5,000 | 3.6 | 0.40 | 0.44 | 0.39 | 0.32 | 0.22 | 7e-6; 2e-11; 1e-13 |
| 10,000 | 13 | 1.0 | 0.79 | 0.85 | 0.76 | 0.46 | 1e-5; 2e-11; 3e-13 |
| 20,000 | 41 | 1.4 | 1.2 | 2.1 | 1.8 | 1.0 | 2e-5; 3e-11; 4e-13 |

So in 2-D a tight tolerance costs next to nothing. In 3-D it does (BP5
grid, 16,000 cells, 8 ranks of a loaded host; dense about 41 ms per product):

| setting | build (s) | product (ms) | numbers stored, dense/stored | error |
|---|---|---|---|---|
| hmmvp 1e-3 (single) | 4.4 | 3.8 | 18 | 9e-6 |
| **hmmvp 1e-6** | 135 | 16 | 3.9 | 3e-9 |
| **HTOOL 1e-6** | 7.9 | 9.7 | - | 5e-8 |
| **HACApK 1e-8** | 23 (4 ranks) | 26 (4 ranks) | 4.2 | 3e-9 at 4,000 cells |
| HACApK 1e-4 | 6.4 (4 ranks) | 14 (4 ranks) | 12 | 5e-4 at 4,000 cells |

Bold: defaults. For large 3-D grids HTOOL or HACApK build much faster at
this accuracy.

**Storage.** `report_hmat_storage` in the logs counts 4 or 8 bytes per number
since 2026-12-31. Before, it assumed 8, so the megabytes given for hmmvp above
1.2e-6 in the older tables are twice the real ones.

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
  uniform slip (coherent error) should be about 1e-7 or smaller.
- Kind of sequence next to a change of behavior: `test_sequence_2d.sh` (2-D).
- Cycle statistics against a dense run with the same input:
  `sweep_rsf_hmatrix.sh` (3-D), or for existing 2-D runs
  `../strike_slip_networks/antiplane_2d/test_hmat/run_hmat_check`.
