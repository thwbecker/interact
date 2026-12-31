# H-matrix performance on large and complex grids (UCERF)

Results for fault networks with 10^5 and more triangles, collected from
`../ucerf`. They are separate from the rules for small cycle runs in
`README.md`: size, geometry and use (mostly single solves) are different.
No cycle run on these grids has been compared with a dense run.

## Cases

| case | triangles | where |
|---|---|---|
| UCERF, full set | 265,464 | `../ucerf` |
| UCERF, first 100,000 triangles | 100,000 | `../ucerf/solve_test`, `../ucerf/load_test` |
| UCERF, first 15,129 and 44,940 triangles (whole faults) | | `../ucerf/accuracy_test` |
| rough faults, seven models (hmmvp only) | 145,908 and 333,696 | `../ucerf/rough_faults` |

## Storage and time, UCERF full set

64 ranks, `../ucerf/sweep_hmat_storage.sh`, results in
`../ucerf/hmat_storage.dat`, figure `../ucerf/hmat_storage_ucerf.pdf`.
Dense: 560 GB, assembly 6835 s, product 2129 ms.

| package, norm | eps | GB | dense/stored | product (ms) | assembly (s) |
|---|---|---|---|---|---|
| hmmvp, block-relative | 1e-3 | 6.4 | 82 | 32 | 201 |
| hmmvp, block-relative | 1e-4 | 9.0 | 58 | 36 | 242 |
| hmmvp, block-relative | 1e-6 | 15.0 | 35 | 89 | 357 |
| HACApK, inorm 1 | 1e-3 | 7.2 | 73 | 60 | 151 |
| HACApK, inorm 1 | 1e-4 | 9.9 | 53 | 73 | 221 |
| HACApK, inorm 1 | 1e-6 | 16.3 | 32 | 111 | 356 |
| HTOOL | 1e-3 | 22.2 | 24 | 142 | 414 |
| HTOOL | 1e-4 | 29.0 | 18 | 171 | 548 |
| HTOOL | 1e-6 | 45.0 | 12 | 219 | 873 |
| hmmvp, matrix-relative | 1e-3 | 1.8 | 300 | 20 | 82 |
| hmmvp, matrix-relative | 1e-6 | 6.0 | 88 | 30 | 181 |

- At equal nominal tolerance hmmvp (block-relative) stores least and has the
  fastest product, HACApK stores 9 to 11 % more, HTOOL about three times more.
  The nominal tolerance is not the error; see the next section.
- Times are single measurements. Other runs of the same sweep (logs
  `../ucerf/log.<eps>.*`; `../ucerf/before_jacobi`, 48 ranks) differ by up to
  a factor of about 2.5. In both of them HACApK assembles 2.4 to 3.4 times
  faster than hmmvp; in the table above the advantage is at most 1.3. The
  order of the products (hmmvp, HACApK, HTOOL) is the same in all three.
- The matrix-relative hmmvp entries look best only because of their larger
  error.

## Error

100,000 triangles, solve for uniform stress drop: slip with hmmvp,
block-relative 1e-3, differs from the dense solution by 2.8e-6 (relative L2,
`../ucerf/solve_test/summary.dat`). The other packages were not compared
at this size.

Smaller parts, all packages: `../ucerf/accuracy_test/run_accuracy_test`,
results there in `hmat_coherent.u15k.dat` (uniform and random slip) and
`accuracy.u45k.dat` (oscillating slip).

15,129 triangles (dense: 1746 MB), 4 ranks; the times are single
measurements on a loaded machine:

| package | norm mode | eps | error, uniform slip | error, random slip | MB | product (ms) |
|---|---|---|---|---|---|---|
| hmmvp | 1 | 1e-3 | 1.1e-6 | 4.6e-7 | 74 | 3.0 |
| hmmvp | 1 | 1e-4 | 3.2e-7 | 1.2e-7 | 97 | 3.1 |
| hmmvp | 1 | 1e-5 | 3.2e-7 | 1.2e-7 | 120 | 3.5 |
| HACApK | 1 | 1e-3 | 3.9e-5 | 9.5e-6 | 86 | 2.7 |
| HACApK | 1 | 1e-4 | 2.4e-6 | 6.1e-7 | 110 | 3.3 |
| HACApK | 1 | 1e-5 | 1.9e-7 | 4.8e-8 | 138 | 4.2 |
| HACApK | 3 | 1e-3 | 2.7e-7 | 6.6e-8 | 146 | 4.6 |
| HACApK | 3 | 1e-4 | 1.1e-8 | 2.7e-9 | 173 | 5.2 |
| HACApK | 3 | 1e-5 | 1.9e-9 | 4.5e-10 | 200 | 6.1 |
| HTOOL | 1 | 1e-3 | 4.7e-5 | 1.2e-5 | 123 | 10.6 |
| HTOOL | 1 | 1e-4 | 2.0e-6 | 4.9e-7 | 157 | 8.0 |
| HTOOL | 1 | 1e-5 | 1.4e-7 | 3.5e-8 | 191 | 9.8 |
| hmmvp | 3 | 1e-3 | 2.0e-3 | 4.9e-4 | 28 | 1.9 |
| hmmvp | 3 | 1e-4 | 4.8e-4 | 1.2e-4 | 40 | 2.8 |
| hmmvp | 3 | 1e-5 | 1.0e-4 | 2.4e-5 | 53 | 2.6 |

(Mode 1 is block-relative for hmmvp and HTOOL and absolute for HACApK; mode 3
is relative to the whole matrix.)

- For an error of about 1e-6 for uniform slip hmmvp (mode 1, 1e-3) stores
  least: 74 MB, against 110 MB for HACApK (mode 1, 1e-4, error 2e-6) and
  157 MB for HTOOL (1e-4, 2e-6). HACApK's product is about as fast.
- At the same nominal tolerance of 1e-3 the error of hmmvp is 34 to 42 times
  smaller than that of HACApK (mode 1) and HTOOL. The full-set table above
  is thus unfavorable to hmmvp.
- hmmvp (mode 1) does not get below about 3e-7: from 1e-4 to 1e-5 storage
  grows by 24 % and the error stays the same, because hmmvp stores the matrix
  in single precision above 1.2e-6 (README.md). For smaller errors use 1e-6,
  or HACApK mode 3.
- hmmvp mode 3 has errors of 1e-4 to 2e-3 and is not suited, as for the
  small grids.

44,940 triangles (dense: 15.0 GB), one dense product for an oscillating slip
vector (which tests neighbouring cells more than the loading by uniform
slip, so the values are not comparable to the uniform-slip errors above):

| package | norm mode | error at 1e-3, 1e-4, 1e-5 | dense/stored at 1e-3, 1e-4, 1e-5 |
|---|---|---|---|
| hmmvp | 1 | 3.3e-7, 7.0e-8, 6.6e-8 | 42, 31, 24 |
| HACApK | 1 | 2.6e-6, 1.7e-7, 1.6e-8 | 37, 28, 22 |
| HACApK | 3 | 2.3e-10, 3.5e-11, 3.3e-12 | 20, 17, 14 |
| HTOOL | 1 | 1.9e-6, 1.2e-7, 6.7e-9 | 24, 18, 14 |
| hmmvp | 3 | 3.8e-5, 5.5e-6, 8.3e-7 | 132, 92, 67 |

- The order is the same as at 15,129 triangles: hmmvp (mode 1) has the
  smallest error for its storage down to about 1e-7, and again no gain from
  1e-4 to 1e-5.
- For errors below about 1e-7 HACApK mode 3 is the choice: 2e-10 at 1e-3 with
  less storage than HTOOL at 1e-5 (7e-9).

So for these grids hmmvp, block-relative, 1e-3 is the first choice for solves for
slip (for earthquake sequences see README.md, not tested on these grids), and HACApK
mode 3, 1e-3 where a smaller error is needed. Both are based on parts of the
network, not on the full set.

## Rough faults

hmmvp only, `../ucerf/rough_faults/hmat_compression.csv`. Block-relative 1e-3:

| triangles | dense/stored | product (ms) |
|---|---|---|
| 145,908 | 41 to 47 | 14 to 16 |
| 333,696 | 78 to 96 | 35 to 41 |

Storage grows as the small-scale roughness cutoff decreases, by 22 % from 4.0
to 0.57 at 333,696 triangles. The unpreconditioned solves in these files
stopped at 10,000 iterations: `per_solve_s` there is not a time to solution.

## Solves

The preconditioner matters more than the package: near-field ASM with LU
reduces 501 iterations to 20 at 100,000 triangles (hmmvp 1e-3, 16 ranks: 16 s
to 1.3 s after 112 to 120 s of assembly). See `../ucerf/SOLVER_NOTES.md`. The
solve times in `hmat_storage.dat` are without preconditioner and their
iteration counts scatter (4,200 to 6,800), so they do not rank the packages.

## Not tested

- cycle runs on these grids, and rank scaling (all full-set times are for 48
  or 64 ranks)
- error of the full 265,464-triangle operator
