# fd_checks: run directories of the fully dynamic (FD) checks

Run output only, not under git. The scripts that write here are in fully_dynamic/benchmarks and
src/testing/rsf_solve; all are run from the repository root. Reorganised on 2026-12-20 (before then
these directories were in the repository root, the test scratch directories as tmp_*).

| directory | written by | contents |
|---|---|---|
| bp3/ | fully_dynamic/benchmarks/run_bp3.sh (also run_orient2d.sh th*, run_fd_checks.sh) | BP3 runs bp3_<sense>_<dip>_dz<dz>[_<tag>], each with qd/ and fd/ |
| orient2d/ | fully_dynamic/benchmarks/run_orient2d.sh | orient2d_ss90 (BP1, antiplane) and orient2d_mv* runs |
| thomas2014/ | fully_dynamic/benchmarks/run_thomas2014.sh | thomas2014_dx<dx><tag>: tags _G36 (36 GPa), _th<yr> (uniform initial state), _L26 (L 26 mm), _tol<t>; sem_G36_* the same in sem2dpack (sem2dpack_bp3/mk_sem_thomas.py; cmp_sem_thomas.py compares); ens_table.py pools the statistics |
| sem2dpack_bp3/ | fully_dynamic/benchmarks/sem2dpack_bp3/run_fd_checks.sh | sem2dpack BP3/BP1 cycle runs (sem_*), logs, summary.txt, e1_*.png; semruns/: earlier sem2dpack runs (2026-12-19, h0 0.2 and 0.4 km) |
| sem2dpack_rupture/ | fully_dynamic/benchmarks/sem2dpack_rupture/sem_fsrup.py, bin/fd_dynamic fsrup -fd_fsrup_out | single-rupture comparison of 2026-12-20: sem2dpack g_<half/whole>_h<h> (graded mesh), fd_dynamic *_st.dat, *_slip.dat |
| tpv14/ | scec_tpv14/run_test (bin/fd3d_test tpv14) | 3-D TPV14/15 branch runs against the SCEC stations |
| validation/ | the 2-D validation of 2026-12-21 (fully_dynamic/docs/fd_2d_validation_plan.md) | runs.txt (every run: command, wall time); s1 fsrup timings (tables against marching), s2 sem2dpack single-rupture timings and the 50 m references (sem_half_h50_t1, sem_whole_h50_t1), s2t fd_dynamic timing series 200 to 25 m (also the step 3 accuracy runs), s2b BP3 timings, s4 dipping single ruptures (run_sem.sh, run_sem30.sh, run_fd.sh; sem_<th/no><dip>_t<top>_h<h>, f_s<sense>_d<dip>_t<top>_r<h>_tol<tol>), s5 BP1 cycles (bp1_dz100, bp1_dz50) and run logs, s6 BP3 onset and afterslip figures |
| romanet2021/ | fully_dynamic/benchmarks/run_romanet2021.sh, romanet2021_deep.py | curved fault against Romanet and Ozawa (2021): A<bump m>_dx<dx><tag>, A300_deep_dip<dip> (half plane, 40 km deep), step<side>_t<tol> (stepover, tolerance); sweep1 to 3.sh, .log |
| cascadia/ | run_sens.sh, run_sens2.sh (fully_dynamic/subduction2d/run_2d_cascadia.sh) | 2d_<section>_<sigma/nosigma>_<h>m_<yr>yr; sens_table.py prints recurrence and slip of all; flipped_splays_*: void (coarsen_2d.py before 2026-12-22 20:00) |
| tests/ | src/testing/rsf_solve/run_tests.sh (tests/fd_dynamic) and e2e/test_fd*.sh (tests/<name>) | test scratch, deleted and rebuilt by each run |

## BP3 runs (fd_checks/bp3), 90 degrees thrust; first event mean slip from fd/run.log

sem2dpack (one-sided, h0 0.2 km): station slip 3.99/4.00/3.85/3.29/2.40 m (see fd_plan.md).

| run | dz | options / code state | phase 1 mean slip |
|---|---|---|---|
| dz100_fix | 100 m | code before the window fix (2026-12-19) | 1.0265 m |
| dz100_v_ref, _v_coarse0, _v_xi05, _v_nosig | 100 m | variants before the fix: no change | 1.0265 m |
| dz100_v_kmax1 | 100 m | aborted (MPI abort, no phase) | - |
| dz100_v_tol4 | 100 m | every lag (window tolerance 1e-4, before the fix) | 1.5224 m |
| dz100_w_tol2, _w_tol3, _w_tol4 | 100 m | reflected-window fix only, tolerance 1e-2/1e-3/1e-4 | 1.229/1.265/1.405 m |
| dz100_w_tail2 | 100 m | both fixes, first tail version | 1.5056 m |
| dz100_tail | 100 m | both fixes (-fd_tail 1, the default), tolerance 1e-2 | 1.5088 m |
| dz100_fs_tol2, _fs_tol4 | 100 m | whole plane (-full_space 1), tolerance 1e-2/1e-4 | 0.7800/0.7801 m |
| dz50_fix | 50 m | before the fix (run_fd_checks.sh) | 1.0917 m |
| dz50_tail | 50 m | both fixes, to 300 yr (finished 2026-12-20; event 2 at 275.62 yr, 0.9503 m) | 1.5173 m |
| dz50_dwn, _fullsp, _kmax1 | 50 m | older runs of 2026-12-17 (DWN tables, whole plane, kmax1); dwn and kmax1 stopped before phase 1 | -/0.7940/- m |

Note (2026-12-20): the process of dz50_fullsp (rsf_solve, started 2026-12-17) still runs but its
working directory had already been deleted and recreated before this move, so it writes nowhere
visible; dz50_dwn's run_bp3.sh waits on a defunct rsf_solve. Neither was started by this session.

## Added 2026-12-21

- bp3/: bp3_thrust_90_dz100_c600 and _dz50_c600 (to 600 yr), _dz100_rtol8 (-rtol 1e-8, to 420 yr),
  bp3_thrust_60_dz100_fix1221 and bp3_thrust_30_dz100_fix1221 (dipping, QD and FD to 600 yr; made at 19:58, BEFORE
  -fd_hp_keep: superseded, the 30 degree one wrong by 7 percent in slip and 20 yr at event 2). Use
  bp3_thrust_{60,30}_dz100_fixed (2026-12-23), dz50_c300 (50 m, two events).
- sem2dpack_bp3/: sem_bp3_90_h0.2_600 (to 600 yr), sem_bp3_90_2s_h0.2_420, sem_bp3_90_h0.1_420,
  sem_bp3_th60_2s_h0.2 and sem_bp3_th30_2s_h0.2 (dipping, mk_bp3_dip_2s.py, to 400 yr).

## Added 2026-12-29

- build_prep/, build_merge/: private builds of fd_prep_20261228.patch on HEAD and on the working tree of 12-28.
- cascadia_250/: the prepared QD/FD set (run_set.sh, not started); cascadia_smoke*/: short tests of its scripts.
- cascadia_prep/: floor rule (PD0*_fl0 remembers, _fl1 forgets), hand-back tests (hb_*), old and new program (n13_*, s13_*).
- floor_test/: normal and shear stress of finished runs against exact statics. speed3d/: TPV101 and TPV10 timings, TPV10 against the surface margin.
- ev_all/, ev_ours/: one event at a time, sem2dpack and ours. In ev_all c0.125 is half the base step at 30 degrees, kv the damping, T the normal-stress delay in s.

Deleted 2026-12-29 (Thor's go): 20 QD series files (qd/rsf_series.bin over 1 GB) in thomas2014/, events, monitor, stations and logs kept; thomas2014_dx50_old_20261208; in cascadia/ flipped_splays_*, partial, and the PD07 *_diag*, *_stopped*, *_floorfix* runs.

2026-12-29, later: dip10 (BP3 thrust 10 and 15 degrees, 100 and 50 m), bp7 (BP7-FD-A/QD-A; hm: H-matrices, 5 and 2.5 m), cascadia_cases (megathrust and splays, QD and FD), cascadia_poly (splays FD, corrected curved geometry),
build_poly = source + fd_clean_20261229.patch, build_h = build_poly + fd_hmat_20261229.patch, cmp_clean (outputs before and after the clean-up).
