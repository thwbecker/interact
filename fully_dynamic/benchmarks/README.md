# Benchmarks of the fully dynamic code

Comparisons with community benchmarks and published results, as opposed to the regression tests
of `src/testing/rsf_solve/run_tests.sh` (which compare the C code with the Python prototype and
with exact solutions). Status as recorded in `../docs/fd_plan.md` and `../proto/README.md`; the
audit of 2026-11-20 re-runs them with the current code and the fastest settings that keep the
results within the tolerances below.

| benchmark | reference | code and driver | recorded result | tolerance used |
| --- | --- | --- | --- | --- |
| SCEC TPV205-2D | Dunham's MDSBI 6.25 m on-fault series (untracked, `proto/ref/`) | prototype `proto/run_tpv205.py`, `proto/tests/test_stepper.py`; C `fd_dynamic tpv205` against the prototype | prototype within 0.05 m slip at three stations (100 m) | slip 0.05 m, rupture time 1 step |
| Harris and Day (1993) case D | their Fig. 7d | prototype `proto/run_hd.py`, `proto/tests/test_hd.py`; C `fd_dynamic hd` (prints the trigger) | the 0.5 km compressional step jumps, the 1 km step does not; converged from 50 m: trigger 1.79 s after fault 1 ends, at 14.8 km (theirs 1.5 s, 14.6 km); fault 1 ends at 5.26 s (theirs 5.6 s); 100 m triggers too early (0.5 s) | 50 m or finer; timings within 0.02 s of the prototype |
| Andrews (1976b), Dunham (2007) supershear transition | their transition lengths | prototype `proto/run_transition.py`, `proto/run_dunham.py` | reproduced at 38 to 40 elements per cohesive zone | within the reading of their figures |
| SEAS BP1-QD and BP1-FD | SEAS submissions (untracked, `proto/ref/`) | prototype `proto/run_bp1.py`, `proto/plot_bp1.py`; rsf_solve `benchmarks/run_bp1_fd.sh` | rsf_solve at 50 m (2026-11-20): QD events within 0.03 yr of group 4; FD (second order, default) 302.55, 421.43 yr against group 5's 302.21, 420.93 and the extrapolated 302.47, 421.24; first order 0.8 yr early and 20 percent low in peak slip rate | event times 0.1 yr (QD), 0.5 yr (FD); slip per event 0.05 m |
| Thomas et al. (2014), QD and FD cycles, 240 km antiplane fault | curves traced from their Figures 3a and 4 (`thomas2014_ref/`) | rsf_solve `benchmarks/run_thomas2014.sh`, `plot_thomas2014.py` (one event finder for all curves) | see `../docs/history/fd_2d_validation.md`: QD matched with 36 GPa (they state 30); FD first event matched, long-term statistics open (2026-12-22) | first event 1 yr, 0.05 MPa; statistics within 2 standard errors over 20 or more large events |
| Romanet and Ozawa (2021), curved fault (seamount), in-plane, rate and state, normal stress changes, QD and FD | their space-time solution, slip traced from Figure 6 (`romanet2021_ref/`) | rsf_solve `benchmarks/run_romanet2021.sh`, `plot_romanet2021.py` | 40 m: QD 0.7 % rms; FD 1.0 % rms at -fd_tol 1e-4 (default for curved faults), 0.4 % at 1e-5 | 2 % rms |
| SEAS BP4-QD (3-D) | SEAS submissions (not in the repository) | rsf_solve `benchmarks/run_bp4_qd.sh` | QD only | as in the SEAS comparison |
| SCEC TPV3 (3-D, slip weakening) | SCEC reference | prototype `proto/run_tpv3.py`; C `fd3d_test tpv3` against the prototype | C equals the prototype | 1e-8 relative (C against prototype) |
| SCEC TPV101 (3-D, rate and state) | SCEC reference | prototype `proto/run_tpv101.py`; C `fd3d_test tpv101` against the prototype | C equals the prototype | 1e-8 relative (C against prototype) |
| SCEC TPV14/15 (3-D branch, free surface) | SCEC FaultMod 100 m stations (`tpv14_stcmp.py` reads the saved HTML) | C `fd3d_test tpv14`, `benchmarks/tpv14_stcmp.py` | main fault converges (rupture times 0.13 to 0.22 s late, slip within 5 to 10 percent at 250 m); the branch outcome does not converge (fd_plan.md H13) | rupture time 0.25 s, slip 10 percent (main fault) |
| 2-D half-plane statics | Crouch and Starfield (interact's tdd_coeff) | `run_tests.sh` (unit, rsf tiers) | 1.7e-9 (Cagniard-de Hoop), 7.8e-8 (DWN) | 1e-5 |

Untracked reference data (TPV205-2D and BP1 series) live in `fully_dynamic/proto/ref/` on the
machines that have them; checks that need them are skipped elsewhere.

## SEAS BP3 (dipping fault, plane strain, half plane; QD and FD)

`run_bp3.sh [dip] [thrust|normal] [dz] [tend] [parts] [extra]` (added 2026-12-07) sets up BP3
(Erickson et al., BSSA 2023; problem description on the SEAS platform, strike.scec.org/cvws/seas):
a fault from the free surface dipping at 30, 60 or 90 degrees, rate and state down to 40 km down
dip, back-slip loading at Vp (equal to the creep below Wf for a fault reaching the surface), initial
effective normal stress 50 MPa that changes with slip (-calc_sigma_dot 1; the BP3 description's
eq. 15 includes the change, and seas_bp_tests/bp3/README_bp3.md found that runs without it go to a
different attractor; a version of this script of 2026-12-08 held the normal stress constant by
mistake, and runs from it are not BP3), and runs QD (BP3-QD, radiation damping) and with dynamic
phases (BP3-FD). Segment centres are written at full precision (the same notes: at %.6e the
centres of a dipping fault are collinear only to about 1 cm and produce a spurious normal traction
that grows as 1/dz). bp3_summary.py lists the events of both runs with the paper's long-term
metrics (time between events, moment per unit length) next to the BP3-QD results of Erickson et
al. (2023). The QD side was validated earlier at 25 m in seas_bp_tests/bp3 (dip 30 thrust within
0.23 yr of the HBI station series over 1500 yr; dip 60 thrust the four-event cycle). BP3-FD has
no community comparison in that paper. Descriptions: https://strike.scec.org/cvws/seas/download/
(SEAS_BP3.pdf), the groups' results on the SEAS online platform https://strike.scec.org/cvws/seas/. The 12 on-fault stations are written as rsf_solve stations. Checked here only as a smoke
test at 500 m (60 degrees, thrust): QD and FD run; at 500 m the events flicker across the 1e-3 m/s
threshold and the dynamic phases come in short pieces, i.e. the cell is far too large (the benchmark
suggests 25 m). No comparison with the platform's reference results yet; those need the on-fault
station files in the SEAS format (not written by rsf_solve yet) or a download of the reference
series from the platform.

## sem2dpack as an independent BP3-FD reference

`sem2dpack_bp3/` (added 2026-12-08): set-up for BP3-FD at 90 degrees with the earthquake-cycle
branch of sem2dpack (one-sided antisymmetric model, graded mesh, direct solver for the
quasi-static phases), with build notes for PETSc with Fortran bindings; see
`sem2dpack_bp3/HANDOFF_sem2dpack.md`. Dipping faults: `mk_bp3_dip_2s.py` (use Wy 7.5 or 15, even
spacing next to the fault). Results: `../docs/fd_2d_validation_matrix.md`, points 12 to 16.

`hbi_handover/` (added 2026-12-26): the slow phase between events on a dipping fault with HBI
(quasi-dynamic boundary elements), started from a state of an FD run; one thread, with
`hbi_bounds.patch`. Result: matrix, point 15. `hbi_report.md` and
`hbi_2026.10_fixes.patch`: the two errors in the current HBI version, for its authors.

## Orientation study: QD against FD for single faults

`run_orient2d.sh [cases] [dz] [tend] [s] [mpi]` (added 2026-12-08) runs QD and FD for single 2-D
faults with the BP3 friction: in cross section (half plane, back-slip) a vertical strike-slip fault
(antiplane, `ss90`) and thrusts dipping 90, 60, 45 and 30 degrees (in-plane, normal stress coupled,
`th90 th60 th45 th30`, through run_bp3.sh); in map view (full plane, in-plane) an 80 km strike-slip
fault loaded by a far-field deviatoric stress rate at 45, 30 and 60 degrees from the maximum
compression (`mv45 mv30 mv60`: maximum shear; rotated towards the compression axis, unclamping;
rotated away from it, clamping), with -rsf_stress_rate_file and -calc_sigma_dot. In a full plane a
straight fault's own slip changes no normal stress, so the angle enters only through the shear and
normal loading rates (s sin 2 theta, -s cos 2 theta). `orient2d_summary.py dirs` prints events,
mean time between events, mean moment and peak slip rate of QD and FD with their ratios.
Smoke test at 500 m, 400 yr (too coarse for conclusions): all cases run; at 30 degrees the normal
stress drops as prescribed (3.77 MPa in 150 yr).

