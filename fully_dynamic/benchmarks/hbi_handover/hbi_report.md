# Two memory/threading bugs in HBI (master cb08d70, version 2026.10.0; also branch dilatancy)

Tested with gfortran 11.4 and Open MPI on x86-64 Linux, unmodified source, `examples/2dp.in`. Patch: `hbi_2026.10_fixes.patch`.

## 1. Results change from run to run with two or more OpenMP threads

`examples/2dp.in`, nstep 2000, -O3 -march=native -fopenmp, one MPI rank. Time reached:

| threads | master | patched |
|---|---|---|
| 1 | step 2000, 69.15941162 yr (every run) | the same |
| 2 | stops at step 400, 48.8 yr; next run step 453, 49.4 yr | step 2000, 69.15941162 yr (every run) |
| 4 | reaches tmax at step 533; stops at step 482, 39.0 yr; tmax at step 316 | step 2000, 69.15941162 yr (every run) |

Four MPI ranks with 2 or 4 threads (allocation of bug 2 corrected): stops early or 5.8 yr at step 2000; patched 69.1678077 to 69.1678086 yr (one thread: 69.16780861).

Cause: `HACApK_adot_lattice_hyp` (m_HACApK_solve.f90, lines 262 and 287) calls `HACApK_adot_body_lfmtx_hyp_contiguous` inside `!$omp parallel` with `st_au%vs(nbndsl:)` or `wws(nbndsl:)`.
The dummy argument `zau` is declared `contiguous` (line 2111), the actual argument is not known to be contiguous at compile time (pointer component, assumed-shape array).
The compiler may then pass a temporary copy, and gfortran does (`-Warray-temporaries` reports it at both lines). Each thread adds to its own copy and copies it back, so the contributions of the other threads are lost; the `!$omp atomic` acts on the private copy.

Fix: remove `contiguous` from the declaration of `zau, zu` at line 2111. Declaring the pointer component `vs` contiguous is enough for one rank, but not with MPI and threads (`wws`).
The same declaration is in `HACApK_adot_body_lfmtx_hyp_nopointer` (line 2053), which HBI does not use now.
Other compilers were not tested; one that makes no copy here would not show the error.

## 2. Write past the end of `lnmtx`

m_HACApK_use.f90, lines 160 and 286: `allocate(lnmtx(3))`, but `HACApK_generate_frame_blrleaf` and `HACApK_generate_frame_LH` (m_HACApK_base.f90, lines 658 and 416) declare `lnmtx(4)` and set `lnmtx(1:4)`.
With `-fsanitize=address`, `examples/2dp.in`: heap-buffer-overflow, WRITE of size 16 to a 12-byte region, m_HACApK_base.f90:708 called from m_HACApK_use.f90:171, allocated at m_HACApK_use.f90:160.
In an older version (2026.2.0) this showed as an occasional abort, "corrupted size vs. prev_size".

Fix: `allocate(lnmtx(4))` in both places. With both fixes `2dp.in` (allocation fix alone) and `bp3dip30thrust.in` run without a report from the address sanitizer.

## Small

`examples/bp3dip30thrust.in` needs `examples/bp3dip30thrust_param.dat`, which is not in the repository (there is a `bp3_dip30thrustparam.dat` in another format); `bp3dip30thrust_param.py` writes it.
