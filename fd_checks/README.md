# fd_checks: runs of the fully dynamic (FD) checks

Results only. The scripts and input here are kept in git where they are not part of `fully_dynamic/` or `src/testing/rsf_solve`; output is not.
Everything is run from the repository root. Findings are in `fully_dynamic/docs/`; this file says only what is where. Rewritten 2027-01-02; the
earlier version, with the list of the first BP3 runs, is in git.

| directory | contents | described in |
|---|---|---|
| `cascadia_active/` | splays triggered by the megathrust: PD13 splays (`dc*`, `m_*`, `r0_*`), rooted splays (`r_g<gap>_h<element>`), single events from states of other runs (`e_*`, `s*`, `a1661*`, `swA`, `swB`), long runs (`c7199*`, `mega_h250`, `q_*`), movie runs (`mv_*`); `log`: one line per run | cascadia_2d_qd_fd.md, sections 10, 11 |
| `cascadia_rooted/` | geometry of the rooted splays; `res.py` resolution, `sign.py` sense of slip | the same |
| `cascadia_250/`, `cascadia_cases/`, `cascadia_poly/`, `cascadia/` | the six sections at 250 m; megathrust alone and with splays; earlier runs | the same, sections 2 to 9 |
| `close2d/` | the last open points in 2-D: fixed normal stress (`fix_*`), slip law, shallow dips | fd_2d_validation_matrix.md |
| `ev_all/`, `ev_ours/`, `after10/`, `state10/`, `state15/`, `dip10/` | one event at a time, sem2dpack against ours, 10 to 60 degrees | the same |
| `bp3*/`, `ens_*`, `ev*_ens/`, `cfl_test/`, `xi_test/` | BP3, and sets of runs with other time steps | the same, points 3 to 7 |
| `sem2dpack_*/`, `paths/`, `hbi_slow/` | runs and builds of sem2dpack and HBI | benchmarks/README.md |
| `thomas2014/`, `ev_thomas/`, `romanet2021/`, `silver_ciardo/`, `duan2005/` | comparisons with papers | the same |
| `validation/`, `orient2d/`, `bp1_v3/`, `tpv*/` | single ruptures and BP1 | history/fd_2d_validation.md |
| `bp7/`, `speed3d/` | 3-D | fd_3d_notes.md |
| `programs/` | copies of rsf_solve used by runs that are going or may be continued | |
| `build_ckpt/` | private copy of the source in which the changes of 2027-01-02 were made and tested; can go once they are committed | |
| `tests/` | scratch of run_tests.sh | |

Removed or thinned on 2027-01-02 (230 to 69 GB): private builds and old programs; the dense QD series of superseded runs (made again in minutes by the first line of their `run.log`);
all other series above 200 MB keep every 20th coseismic step (`fully_dynamic/tools/thin_series.py`; slip per event unchanged to 0.01 percent). FD output of finished runs was not deleted, only thinned; aborted runs (`failed/`) were.
