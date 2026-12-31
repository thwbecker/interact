# fully_dynamic: the fully dynamic extension of rsf_solve

The C code is in `src/rsf_solve/` (`fd*.c`, `rsf_fd.c`, option `-fd_mode` of `rsf_solve`); its
user documentation is `../rsf_solve_fd.md` and its tests are in `../src/testing/rsf_solve/`
(`run_tests.sh`). This directory holds everything else.

| folder | contents |
| --- | --- |
| `docs/` | `fd_plan.md` (plan, decisions and results, the running record), `HANDOFF.md` (state and how to resume), `fd_c_design.md` (design of the C port), `fd_2d_validation_matrix.md` (what is validated, against what, and what is open: read this first), `fd_2d_best_practices.md` (options, resolution, comparing cycles, cost), `cascadia_2d_qd_fd.md` (Cascadia sections, QD against FD), `fd_3d_notes.md` (3-D), `fd_2d_validation_plan.md` and `fd_2d_validation.md` (older plan and results) |
| `proto/` | the Python prototypes (2-D and 3-D kernels, time marching, half-plane DWN and Cagniard-de Hoop, virtual surfaces), the generators of C code and reference data, and the drivers of the benchmark runs; `proto/README.md` describes them |
| `proto/tests/` | tests of the prototypes; `run_proto_tests.sh [quick\|all]` |
| `subduction2d/` | 2-D subduction sections with rsf_solve: `make_2d_subduction.py` (idealized sections), `coarsen_2d.py` (resampling), `check_2d_resolution.py` (Lambda0 and h* per element), `run_2d_cascadia.sh` (QD and FD runs of one section, summary), `run_cascadia_cycles.sh` (all sections and variants, with the figures of `plot_cascadia_cycles.py` and `plot_cascadia_compare.py`), `make_rooted_splays.py` (sections with simple splays that root just above the megathrust), `plot_cascadia_overview.py` (geometry, magnitudes and cumulative moment, QD against FD, one column per case), `compare_runs_2d.py` (events and phases, QD against FD) |
| `stepover/` | two-segment stepover sequences with rsf_solve: `gen_step.py`, `run_step_fd.sh`, `run_many_stepover`, `summarize_rsf_step.py` |
| `benchmarks/` | SEAS BP1, BP3 and BP4 with rsf_solve (`run_bp1_fd.sh`, `run_bp3.sh`, `run_bp4_qd.sh`), SCEC TPV14 station comparison (`tpv14_stcmp.py`); `sem2dpack_bp3/` (BP1/BP3 cycles against sem2dpack, vertical one- and two-sided and dipping two-sided: `mk_bp3_dip_2s.py`; comparisons `cmp_event1.py`, `cmp_onset.py`, `cmp_afterslip.py`), `sem2dpack_rupture/` (single in-plane ruptures against sem2dpack, vertical `sem_fsrup.py` and dipping `sem_fsrup_dip.py`, compared by `cmp_fsrup.py`), `fd_exact/` (exact linear response and Laplace integral of the reflected waves), the spectral code `sbi_thomas2014.c`, Thomas et al. (2014) and Romanet and Ozawa (2021) set-ups; `benchmarks/README.md` lists all |
| `tools/` | `regress_rsf.sh` (bit identity and timing of rsf_solve against a reference binary), `SANDBOX.md` (build recipe without H-matrix libraries) |

Scripts are run from the repository root unless their header says otherwise. Paths changed on
2026-11-20 (see `docs/fd_plan.md`, "Layout of 2026-11-20"); older entries of the plan use the
former flat layout.

## Performance against sem2dpack (2-D, 2026-12-31)

Wall time, slip error in percent (rms, reference in `docs/fd_2d_best_practices.md`, section 4, with all runs, memory and conditions). sem2dpack runs on one core; machines were partly shared.

| problem | ours, 100 m | ours, 50 m | sem2dpack, h0 0.2 km (nodes 50 m) |
|---|---|---|---|
| 60 degrees, one event and the year after it | 9.5 min on 8 threads, 0.4 to 0.6 | 1.8 h on 8 threads (14 core hours), 0.06 to 0.2 | 4.6 h, 0.06 to 0.2 |
| 15 degrees, the same | 7.4 min on 4 threads, 0.7 | 41 min on 8 threads (5.5 core hours), 0.3 | 17.6 h, 0.4 |
| 60 degrees, slip law, cycle with 2 (ours 3 and 4) events | 16 min on 5 threads, 1.0 | 2.5 h on 12 threads (30 core hours), 0.2 | 21 h, 0.05 to 0.2 |

In short: ours at 100 m gives about 1 percent in minutes; at 50 m the wall time is shorter than sem2dpack's because ours is parallel; in core time sem2dpack is cheaper at steep dips and ours at
shallow ones (10 and 15 degrees), where sem2dpack's elements flatten. Halving our element size costs 7 to 10 times the time and memory (25 m: more than 200 GB). sem2dpack also treats
off-fault material and heterogeneous media, which ours cannot.

Status (2026-12-28): the 2-D FD code is validated for single ruptures and the stress they leave, to about 1 percent in slip
(`docs/fd_2d_validation_matrix.md`, open points included); the 2-D Cascadia comparison of QD and FD is prepared (`docs/cascadia_2d_qd_fd.md`, section 8);
3-D: `docs/fd_3d_notes.md`. Run output goes to `../fd_checks` (not under git, `../fd_checks/README.md`).
