# Hand-off: fully dynamic (FD) extension of rsf_solve

Rewritten 2026-12-28, sections 2 and 3 on 2027-01-02; replaces the versions of 2026-10-29 and 2026-12-21, whose status and task lists
are out of date (they are in git, and every step with its numbers is in `fd_plan.md`).

| question | file |
|---|---|
| what is validated, against what, how well; what is open | `fd_2d_validation_matrix.md` |
| rules for checking a result, from the mistakes made | `fd_checking_rules.md` |
| how to run it: options, resolution, cost, sem2dpack settings | `fd_2d_best_practices.md` |
| 2-D Cascadia, QD against FD | `cascadia_2d_qd_fd.md` (start with the summary at its top) |
| 3-D: what works, cost, comparison with other codes, order of work | `fd_3d_notes.md` |
| options and formulation for users | `../../rsf_solve_fd.md` |
| design of the C code; running record | `fd_c_design.md`; `fd_plan.md` |
| older plan and results of the 2-D validation | `history/fd_2d_validation_plan.md`, `history/fd_2d_validation.md` |

## 1. Goal

Earthquake cycles with full inertia, first in 2-D, then 3-D: slow slip is integrated quasi-statically, each earthquake is a dynamic phase
(boundary integrals with precomputed space-time tables) that hands back to the QD integrator. Science: how much inertia changes event size,
recurrence and splay activation on Cascadia sections, and rupture jumps between faults.

## 2. State (2027-01-02)

- **2-D benchmarks are finished.** One page at the top of `fd_2d_validation_matrix.md`, with the few open differences. Slip and stress of single ruptures agree with other codes to about 1 percent or better at dips of 10 to 90 degrees; long cycles settle to the same interval for all time steps and element sizes tried.
- All in-plane half-plane FD results from before 2026-12-24 are void (windows, near-surface elements, head wave, floor).
- Restarts are exact; long runs save a tenth of the former output; inside-phase snapshots and movies exist for single events.
- **Cascadia 2-D**: summary at the top of `cascadia_2d_qd_fd.md`. Runs going (fd_checks/cascadia_active; log there): `c7199_g250_h125/fd_mpi` (walter, 36 ranks, to 20,000 yr), `mega_h250/fd_mpi` (donny, 16 ranks, to 20,000 yr), `a1661_g250_h62/fd_mpi` and then `r_g250_h62/fd_mpi` (theo3, 62.5 m), `q_*/qd` (QD to 50,000 yr).
  Those with a checkpoint are continued by the same `run_case.sh` line (first line of their run.log); the 62.5 m ones have none.

## 3. Next

1. Why FD events start shallow and QD events deep (before 3-D: it decides the direction of rupture).
2. 3-D, in the order of `fd_3d_notes.md`, section E.

Rules for comparisons (Thor's standing request): list the definitions on both sides (units, moment convention, time windows, spatial domain, thresholds) and make them identical or say so;
match one to one and look at the largest outliers individually; say whether each difference exceeds the expected numerical noise and whether processing could cause it; end with what was
and was not checked.

## 4. Where things are

- Checkpoints: `src/rsf_solve/rsf_checkpoint.c`; output: `rsf_output.c`, inside phases `rsf_fd_output.c`.
- C code: `src/rsf_solve/fd_*.c` (2-D marcher `fd_march.c`, kernels `fd_kernels.c`
  and `fd_series_coeffs.c`, tables `fd_tables.c`, half-plane reflected waves `fd_hpcdh.c`
  (Cagniard-de Hoop, default) and `fd_hpdwn.c` (discrete wavenumbers), FFT, band solves, options
  `fd_opts.c`), `src/rsf_solve/fd3d_*.c` (3-D, split by part of the method on 2027-01-02), `src/rsf_solve/rsf_fd.c` (hand-over with the QD
  integrator, set-up from interact's geometry, the 2-D and 3-D phase loops); headers
  `src/includes/fd*.h`. Inactive without `-fd_mode 1`.
- Geometry conventions: in 2-D a segment with dip 90 is plane strain (in-plane, mode II), dip
  -90 antiplane (mode III). `-full_space 1` gives a whole space (plane), otherwise a half space
  with the free surface at y = 0 (antiplane: exact image; in-plane: exact half-plane kernels,
  reflected waves from fd_hpcdh/fd_hpdwn).
- Tests: `src/testing/rsf_solve/run_tests.sh [tiers]`, tiers unit (C modules, about 1 min),
  ruptures (test drivers, about 5 min), rsf (rsf_solve end to end, 3 min on walter with 16 threads),
  mpi; default unit,ruptures. The half-plane table checks need `TDD_LIB` (a shared library
  built from `src/green/tdd_coeff.F`, see section 5), else they are skipped.
- Test drivers (no PETSc needed): `bin/fd_dynamic` (single ruptures with slip-weakening
  friction: `tpv205` 2-D in-plane whole plane, `hd` Harris and Day 1993 two segments, `fsrup`
  in-plane half plane), `bin/test_fd_hpdwn_batch` (half-plane tables, DWN or CdH, dip as the
  sixth argument), `bin/fd3d_test` (3-D), and others in `src/testing/rsf_solve/`.
- Benchmark and study scripts: `fully_dynamic/benchmarks/` (run_bp1_fd.sh, run_bp3.sh,
  bp3_summary.py, run_thomas2014.sh, plot_thomas2014.py, run_orient2d.sh, orient2d_summary.py,
  tpv14_stcmp.py, sem2dpack_bp3/: BP1/BP3 cycles against sem2dpack, cmp_event1.py, cmp_onset.py,
  cmp_afterslip.py, mk_bp3_dip_2s.py for dipping BP3; sem2dpack_rupture/: single ruptures,
  sem_fsrup.py vertical, sem_fsrup_dip.py dipping, cmp_fsrup.py), `fully_dynamic/subduction2d/` (Cascadia: run_2d_cascadia.sh,
  run_cascadia_cycles.sh, plot_cascadia_cycles.py, plot_cascadia_compare.py,
  make_2d_subduction.py, compare_runs_2d.py; run_case.sh, start_state.py, event_table.py, movie_event.py, wavefield_2d.py), `fully_dynamic/proto/` (Python prototypes; they
  share derivations with the C code, so agreement with them is not an independent check).

## 5. Build and run

    export PETSC_DIR=... PETSC_ARCH=...          (walter: PETSc 3.25 with Fortran bindings)
    make bin/rsf_solve rsf_testing
    gfortran -O2 -shared -fPIC -cpp -DUSE_DOUBLE_PRECISION -Isrc/includes \
        src/green/tdd_coeff.F -o /tmp/tdd/libtdd.so
    TDD_LIB=/tmp/tdd/libtdd.so src/testing/rsf_solve/run_tests.sh unit,ruptures

sem2dpack (cycle branch, details in `../benchmarks/sem2dpack_bp3/HANDOFF_sem2dpack.md`):

    git clone https://github.com/jpampuero/sem2dpack.git && cd sem2dpack
    git checkout -b cyc origin/cycle_TP_ndof2
    git apply <interact>/fully_dynamic/benchmarks/sem2dpack_bp3/sem2dpack_petsc_ge322.patch
    cp <interact>/fully_dynamic/benchmarks/sem2dpack_bp3/Makefile.sem2dpack SRC/
    cd SRC && make -f Makefile.sem2dpack PETSC=<PETSc prefix>

For single dynamic ruptures use the master branch (no PETSc; the cycle branch builds a PETSc
matrix even in dynamic runs, which overflows at 100 m): on walter in ~/progs/src/sem2dpack_master
(a worktree of the same clone), built with
`make F90=gfortran OPT="-O3 -fopenmp" EXEC=$PWD/sem2dsolve`; inputs and comparison in
`fully_dynamic/benchmarks/sem2dpack_rupture/` (README there).

The comparison script of the last runs, which reuses results already present:
`fully_dynamic/benchmarks/sem2dpack_bp3/run_fd_checks.sh [sem2dpack binary] [threads]`
(output fd_checks/sem2dpack_bp3/summary.txt; on walter the results of 2026-12-20 are there).

Run directories (2026-12-20): all FD check runs and the test scratch directories are under
fd_checks/ in the repository root (not under git): bp3/, orient2d/, thomas2014/ (written by
run_bp3.sh, run_orient2d.sh, run_thomas2014.sh), sem2dpack_bp3/ (run_fd_checks.sh),
sem2dpack_rupture/ (single-rupture comparison), tpv14/, tests/ (run_tests.sh and the e2e
scripts, formerly tmp_* in the root), and validation/ (the 2-D validation of 2026-12-21: s1 to s7,
runs.txt). fd_checks/README.md lists them, with the BP3 runs.

walter is shared: keep about 12 cores free (Thor's own jobs take up to 12 more), count every
job's threads, and do not pin OpenMP threads (OMP_PROC_BIND, taskset) while others run; at most
10 to 16 OpenMP threads per job.

Runs that take long: tables of in-plane half-plane cases scale with N^2 times the window
(800 elements of 50 m: 3.5 GB of lag data since the window fix of 2026-12-20, 2 GB before;
phase 1 of BP3 at 90 degrees took 560 s of wall time on walter before the fix); the DWN reflected tables at 50 m did not finish in days. Table builds use OpenMP threads (OMP_NUM_THREADS); the
history products in a phase can use MPI (`mpirun`).

## 6. Conventions and Thor's preferences

- Changes are delivered as a patch against the current GitHub master (thwbecker/interact)
  that applies with `git apply --index` on a clean clone; in Claude Code on his machine, commits
  on a branch or a patch file, as he prefers (ask).
- C style: variables declared at the beginning of each routine, one statement per line, loops on
  separate indented lines, long routines split into helpers.
- No settings through environment variables; options (`-fd_*`), set in fd_opts.c, documented in
  rsf_solve_fd.md.
- MPI preferred over OpenMP.
- Concise answers, no guesses stated as facts, numbers flagged when uncertain; comparisons as
  at the end of section 4.
- Normal stress: interact's In is compression positive, the tables' tn tension positive.
- Results at round-off level change with compiler and flags; `-ffp-contract=off` makes builds
  reproduce each other.

## 7. Earlier conventions that still apply (from the hand-off of 2026-10-29)

- 3-D element order `i*nz + j` (i along strike, j down dip); `-fd_stations` takes these indices.
- 3-D surface cells: cS dt/hs must stay away from 0.85 to 1.05; traces and fault ends on cell
  boundaries.
- Dense lag tables are partitioned and compressed; changes must keep the per-entry verification
  (`-fd3d_dp 0` gives the unpartitioned reference).
- MPI: receiver rows computed whole on their owner and gathered, so results do not depend on the
  number of ranks (the mpi tier checks 1, 2, 4 ranks).
