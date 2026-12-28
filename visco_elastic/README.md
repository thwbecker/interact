# Visco-elastic (VE) machinery of interact and rsf_solve: tests, benchmarks and runs

All visco-elastic tests, benchmarks, literature comparisons and
cycle runs are collected in this directory (moved here on 2026-12-15
from test_relax/, test_twod/anti_plane, test_twod/anti_plane_cycles
and test_twod/ve_cycle_demos).  This file is the index: for each
item it states what is compared with what, how to run it, what it
needs, the pass criterion (or that there is none) and the most recent
result.  Physics, derivations and design are in the per-directory
READMEs and in the documents listed in section 8.

Two things stay outside this directory and are referenced: the
elastic SEAS benchmark BP3-QD (../seas_bp_tests/bp3, the elastic
reference of the in-plane VE cycles) and the PSGRN/PSCMP installer
(../tools/psgrn).  The C sources are in ../src (prony_kernel.c and
relax_fault*.c in src/relax, rsf_ve.c in src/rsf_solve, the test
programs ve_check, ve_laplace_check, ve_layered_check,
ve_pom_compare*, ve_uniform_3d in src/testing, ve_sp_cycle in
src/relax).

Results marked "re-run 2026-12-15" were produced at master 6682543 or
later on a 2-core Linux container (gcc 11.4, PETSc 3.25.5 without
MPI, numpy, scipy 1.15, sympy 1.14); run times are for that machine
and indicative only.  Entries marked "not re-run" quote the README
named in the entry.  Numbers are specific to the stated
configurations.

Relaxation-time convention: interact uses t_M = eta/mu throughout
(-ve_tmaxwell_yr, the scripts' tM).  Savage-Prescott's tau_a, Rundle's
tau_a, Johnson's tR, Kato's and Miyake-Noda's t_r are 2 eta/mu.

## 1. Layout

| directory | content |
|---|---|
| kernel_checks/ | uniform-Maxwell Prony machinery (src/relax/prony_kernel.c): exactness checks, Laplace-inversion check, prescribed-slip demo, 3-D image-transplant panel |
| anti_plane/ | 2-D antiplane layered (plate over Maxwell half-space) kernels and cycles: validation ledger README_ve_antiplane.md, loading-condition map, Kato (2002) and Miyake & Noda (2019) replications, Savage-Prescott cycle, off-fault stress cross sections |
| anti_plane_cycles/ | general 2-D antiplane cycle suite (single and multi-fault, elastic and VE), including the elastic SEAS BP1-QD anchor; README_cycles2d.md |
| inplane_ve_proto/ | 2-D plane-strain plate-over-Maxwell kernels with buoyancy gravity: python solver, gate suite T0-T7, Rundle (1982) comparisons, the -ve_prony_file generator bp3_ve_kernels.py for rsf_solve -ve_mode 3 |
| ve_surface/ | an independent 2-D code for surface displacements of a thrust over a Maxwell half-space |
| psgrn_rundle/ | the 2-D codes against PSGRN/PSCMP and Rundle (1982) |
| ve_cycle_demos/ | rsf_solve VE cycle demos and the BP3 VE sweep: Miyake-Noda (antiplane, -ve_mode 1) and BP3 dipping fault over a Maxwell half-space (-ve_mode 3), restart and resolution tests |
| ve3d_uniform/ | 3-D benchmark: finite faults in a uniform Maxwell half-space against PSGRN/PSCMP; status of 3-D layered kernels |
| plate_over_maxwell_c/ | C port of Johnson's plate-over-Maxwell propagator codes (3-D surface fields; reference for the transplant panel) |
| rsf_ve_test_ledger.md | dated ledger of the VE implementation and its validation |
| run_all_ve_tests | runs the automated tests and prints a PASS/FAIL summary |

## 2. Running the tests

    make bin/rsf_solve bin/interact bin/makefault testing relax
    cd visco_elastic
    ./run_all_ve_tests            # quick: about 3 min
    ./run_all_ve_tests full <psgrn_bin_dir>   # about 30 min, PSGRN optional

run_all_ve_tests runs each driver from its own directory, collects the
output in run_all_ve_tests.log and prints one line per test.  Its
quick level (re-run 2026-12-15, all PASS, 182 s):

| test | time |
|---|---|
| kernel_checks/run_ve_tests | 0.3 s |
| anti_plane/run_test | 0.1 s |
| anti_plane/run_bp2d_cycle_test | 4 s |
| anti_plane/run_sp_cycle_test | 71 s |
| anti_plane/run_kato02_replica_test | 52 s |
| anti_plane_cycles/run_cycles2d_test | 8 s |
| inplane_ve_proto/run_tau_scaling_test | 21 s |
| inplane_ve_proto/run_ve_normal_test | 25 s |

The full level adds inplane_ve_proto/run_inplane_proto_test (about
7 min), anti_plane/run_noda_test (about 4.5 min),
kernel_checks/run_pom_transplant_test (26 s) and, with a PSGRN bin
directory, ve3d_uniform/run_ve3d_uniform (about 8 min).  Building
without MPI: at current master src/includes/fd3d.h includes mpi.h, so
a PETSc build with --with-mpi=0 needs
C_INCLUDE_PATH=$PETSC_DIR/include/petsc/mpiuni when compiling.

## 3. Uniform Maxwell medium: kernel machinery (kernel_checks/)

| test | compares | pass criterion | re-run 2026-12-15 | time |
|---|---|---|---|---|
| run_ve_tests: ve_check (2-D segments, Okada rectangles, triangles) | Prony amplitudes summed vs the direct elastic kernel; held-out Laplace samples; vanishing relaxed stress; relaxed displacement vs s -> 0 evaluation | 1e-9 | 2e-14 / 5e-14 / 1e-15 / 4e-13, PASS | 0.3 s total |
| run_ve_tests: relax_fault_ve (step and ramp, 2-D and 3-D) | three time-integration routes (closed form, RK4, exact step) agree | amplitude residual below 1e-8 (warning only) | runs | |
| run_ve_tests: ve_laplace_check | Prony time histories vs Gaver-Stehfest numerical Laplace inversion | program's own tolerance | 5.7e-5 of coseismic, PASS | |
| run_fault_relax_test | prescribed-slip relaxation of a 2-D fault, stress through time and surface displacement (relax_fault vs relax_fault_ve) | none (GMT and gnuplot figures) | not re-run | |
| run_pom_transplant_test | 2-D image construction transplanted to 3-D vs the Johnson propagator (plate_over_maxwell_c), five mechanisms | none (table); documents why the transplant is not a 3-D kernel | table reproduced (strike slip on vertical planes partly recovered, dip slip not) | 26 s |

run_ve_tests was extended on 2026-12-15 to include ve_laplace_check
and to return a nonzero exit status on failure (it previously printed
FAILURES but exited 0).

## 4. 2-D antiplane (anti_plane/, anti_plane_cycles/)

Details and the history of each validation: anti_plane/README_ve_antiplane.md
(ledger), anti_plane/noda_mn_tests.md, anti_plane_cycles/README_cycles2d.md.

| test | compares | pass criterion | re-run 2026-12-15 | time |
|---|---|---|---|---|
| anti_plane/run_test | screw-dislocation surface profile of interact's antiplane element vs the closed form | 1e-6 (numerical check added 2026-12-15; previously plot only) | 2.9e-8, PASS | 0.1 s |
| anti_plane/run_sp_cycle_test | (1) layered image kernel vs the Rybicki series, Prony fit vs Nur-Mavko (ve_layered_check, plot_layered_relaxation.py); (2) Savage-Prescott cycle at T/tau_r = 0.2, 1, 5: h-state Prony machinery vs exact Erlang superposition and an independent analytic (ve_sp_cycle, sp_analytic.py) | per-stage tolerances in the programs | Rybicki 1e-14; velocity 4e-3 to 9e-3 V_pl, stress 5e-3 to 6e-3 of the swing, PASS | 71 s |
| anti_plane/run_layered_test | the same layered-kernel checks for three rigidity ratios plus gnuplot figures (layered_*.pdf) | ve_layered_check PASS line | not re-run; stage (1) of run_sp_cycle_test covers equal rigidity | |
| anti_plane/run_bp2d_cycle_test | rsf_solve: elastic BP5-style baseline; VE elastic limit (huge t_M); locked-fault hereditary loading vs closed form; sustained plate-over-Maxwell cycles and uniform-Maxwell saturation | four gates | 4 events arrested; 4e-5 yr; 3.1e-3 of 22 MPa; 14 events / 0 events, PASS | 4 s |
| anti_plane/run_kato02_replica_test | Kato (2002) elastic replica (Tcy) and rsf_solve -ve_mode 2 vs an exact Erlang-chain integrator of Kato's equations | Tcy within 1 yr of 137.9; chain deviation within the script's limit | 137.86 yr; 1.4 percent, PASS | 52 s |
| anti_plane/run_noda_test | the two Kato gates above plus the single-family signature, and Miyake & Noda (2019): elastic recurrence, VE vs exact chain, stuck class | six gates | 137.86 yr; 1.4 percent; 0.14 percent; 12.44 yr; 0.9 percent; stuck, PASS | 266 s |
| anti_plane_cycles/run_cycles2d_test | SEAS BP1-QD elastic anchor (200 m) and 100 m convergence; VE single-fault regression; two-fault smoke test | interval in [75.7, 78.7] yr; 1 percent; 253.5 +- 1.5 yr; events and frames on both faults | 77.20 yr; 77.68 yr; 254.6 yr; PASS | 8 s |
| anti_plane/run_xsection | off-fault stress cross sections for elastic and five Maxwell times with built-in consistency checks (on-fault kernel, free surface, interface continuity) | checks printed by plot_xsection.py | not re-run (spins up several models; long) | |

run_noda_test repeats the two Kato gates of run_kato02_replica_test;
the quick level runs only the latter.  The 200 m BP1-QD interval of
run_cycles2d_test (77.20 yr) differs from the 77.88 yr quoted in its
header and in README_ve_antiplane.md; both are inside the gate, and
the difference has not been investigated.

## 5. 2-D in-plane (plane strain, dip slip): inplane_ve_proto/, ve_surface/, psgrn_rundle/

### 5.1 Kernel machinery gates (automated, pass/fail)

Driver: `inplane_ve_proto/run_inplane_proto_test` (runs the
scripts below in order from their own directory, exits nonzero on any
failure).  Python only, except T1a.  Total about 7 min.

| gate | script | compares | pass criterion in the script | re-run 2026-12-15 | time |
|---|---|---|---|---|---|
| T0 | t0_basis.py | analytic layer basis vs the ODE; source jumps, free surface, interface continuity in the matcher | ODE residual < 1e-6; jumps 1e-7; continuity 1e-8 | residual 6.4e-10, PASS | 0.5 s |
| T1a | t1_elastic.py | k-domain elastic stresses vs interact's Okada kernels (4000 km long vertical dip-slip fault, mid-strike) | rel. misfit < 1e-2 per component | sxx 2.8e-3, szz 1.8e-3, sxz 6.8e-3, PASS | 19 s (with T1b) |
| T1b | t1_elastic.py | same vs the bilinear FEM in fem2d.py | < 15 percent (soft; the FEM shear-locks at depth) | 2.5 / 9.3 / 8.8 percent, PASS | |
| T2 | t2_maxwell_corr.py | uniform Maxwell medium: stresses vs the exact correspondence factor (sympy) at 0.3, 1, 3 tau_M | < 2e-2 | worst 2.8e-9, PASS | 76 s |
| T3 | t3_plate_maxwell.py | plate over Maxwell: t -> 0+ vs layered elastic; t = 300 tau_M vs relaxed (mu2 -> 0) elastic; interface traction continuity in time; monotonic plate stress | 5e-3; 5e-2; 1e-6; monotonic | 2.2e-4; 3.1e-3; 7.5e-12; monotonic, PASS | 93 s |
| T4 | t4_gravity.py | buoyancy rows: elastic fields barely change; relaxed limit vs direct buoyant-flexure solve; suppression of the through-plate zero-energy mode at small k | 2e-2; 5e-2; ratio > 10 and growing toward k -> 0 | 2.2e-3; 3.9e-7; 6.1e5 at k = 1e-6, PASS | 14 s |
| T5 | rundle_relax_test.py | surface uplift change of a 30 deg surface-breaking thrust to 0.5 H vs points digitized from Rundle (JGR 1982) Figs. 2 (no gravity) and 3 (gravity) at 5 and 45 tau_a; gravity suppression of the 45 tau_a basin | rms over abs(x) <= 2.5 H below 15 percent of peak for each of the four profiles; basin ratio grav/nog in (0.45, 0.75) | 6.5 / 13.7 / 8.9 / 6.6 percent; basin -87.3 -> -44.4 (Rundle -75 -> -45), PASS | 201 s |
| T6 | t6_tau_scaling.py | Maxwell-time scaling dK(t; tau) = dKtilde(t/tau) for shear and normal families, gravity on and off | samples < 1e-9 of the relaxed limit; relaxed limit < 1e-13 | shear 2e-13, normal 1.8e-12, relaxed limit 0, PASS | 1.4 s |
| T7 | t7_batched_fields.py | batched kernel-generation path vs the per-wavenumber reference path and vs fields_xz | 1e-13 / 1e-7 / 1e-10 / 1e-10 (sub-gates a to d) | 4.6e-16 / 7.2e-11 / 1.9e-13 / 4.4e-14, PASS | 0.8 s |

Notes.
- T1a is SKIPPED, not failed, when bin/interact is not built, and the
  driver then still prints "ALL GATES PASS".  The Okada anchor is only
  exercised with a built bin/interact; check for "T1a SKIPPED" in the
  output.
- T5 was listed as "never run" in earlier notes because it exceeded a
  sandbox per-command limit; it was run to completion on 2026-12-15
  (above).  The no-gravity 45 tau_a profile passes with little margin
  (13.7 against 15 percent).  That residual is attributed to Rundle's
  finite fault length (section 5.3, PSCMP at his length), so the
  tolerance accommodates a known 2-D vs 3-D difference rather than a
  numerical error.
- Several thresholds are much looser than the values obtained (T2,
  T4b).  The values in the "re-run" column are the more informative
  numbers; a regression that stays inside the threshold would not be
  flagged.

### 5.2 Kernel files for rsf_solve -ve_mode 3 (automated, pass/fail)

| test | how to run | compares | pass criterion | re-run 2026-12-15 | time |
|---|---|---|---|---|---|
| S1 / S2 / S3 | `inplane_ve_proto/run_tau_scaling_test [dir]` | one sampling pass emits files for several Maxwell times (cache reuse, 0 resamples); a ladder-scaled file vs a directly generated one; with and without gravity | ladder ratio 1e-7; K0/N0 gate blocks 1e-14; amplitude blocks 1e-7 of their scale (tau_scale_compare.py) | amplitudes 1e-11 (shear, g on), 1.6e-9 (normal, g on), 6e-13 / 3e-13 (g off); ladder 2.2e-9 (8-digit file format); ALL GATES PASS | 22 s |
| N1 / N2 / N3 | `cd inplane_ve_proto; ./run_ve_normal_test [dir]` (needs bin/rsf_solve; must be run from its directory) | shear-only file with -calc_sigma_dot is refused; two-family file without it ignores the normal blocks; K0 vs assembled Is and N0 vs assembled In; normal family off is bit-identical to a shear-only file | K0, N0 deviation < 5 percent; catalogs identical (cmp) | K0 0.68 percent, N0 1.16 percent, bit-identical, ALL GATES PASS | 26 s |
| held-out fit residual | printed by bp3_ve_kernels.py for every file | fitted Prony ladder vs one sample not used in the fit, per traction family | none (printed only, not enforced) | ds = 1 km, gravity: 4.6e-4 shear, 1.1e-3 normal; ds = 5 km, no gravity: 2.6e-2 shear, 4.9e-2 normal | |
| runtime K0 / N0 gate | inside rsf_solve -ve_mode 3 at start-up | file's elastic K0 (N0) block vs the assembled Is (In), off-diagonal entries with abs(i-j) > 2 | relative norm below -ve_prony_k0tol (default 0.05); a pure sign error reads 2.0 | see N2 | |

The N1 refusal path aborts rsf_solve on purpose; the shell then prints
an "Aborted" line, which is expected.

### 5.3 Literature and code-to-code comparisons (no automated pass criterion)

These scripts write figures and numbers; agreement is judged by
reading them.  Numbers are specific to the stated configuration.

| comparison | where | reference | recorded result | status |
|---|---|---|---|---|
| Rundle (1982) Fig. 2, no gravity | inplane_ve_proto/rundle82_compare.py -> rundle82_fig2_compare.png | digitized points, 5 and 45 tau_a (tau_a = 2 tau_M) | 5 tau_a 5.8 percent rms of peak; 45 tau_a basin -87 vs his -75 (his finite fault, see PSCMP row) | not re-run |
| Rundle (1982) Fig. 3, gravity | inplane_ve_proto/rundle82_fig3_compare.py -> rundle82_fig3_compare.png | digitized points | 45 tau_a basin -44.4 vs -45.0; 5 tau_a 9 percent rms | not re-run; T5 covers the same data automatically |
| independent 2-D code | ve_surface/ve_thrust_relax.py vs inplane2d.py | the same physics, written independently | postseismic change within 1e-3 slip; peaks -27.1/-27.2, -87.1/-87.3 (no g), -23.8/-23.9, -44.2/-44.4 (g) | not re-run; the comparison script is not in the repository (README_ve_thrust_relax.md, Verification) |
| coseismic vs triangular dislocations | ve_surface/ve_thrust_relax.py vs cutde | Nikkhoo and Walter, 6000 km rectangle | 4.6e-5 slip | not re-run; one-off check, no script in the repository |
| PSGRN/PSCMP 2-D limit (L = 2000 km), corrected depth grid | psgrn_rundle/run_psgrn_rundle.sh, run_psgrn_convergence.sh, psgrn_rundle_compare.py, psgrn_convergence_compare.py | Wang et al. PSGRN/PSCMP 2020 (tools/psgrn/install_psgrn) | no gravity: -0.2 percent at 10 tau_M, +0.5 percent at 90 tau_M; gravity: PSCMP 4.5 percent deeper at 10 tau_M, 1.3 percent shallower at 90 tau_M | not re-run (needs PSGRN, tens of minutes to an hour per Green's function set) |
| PSCMP at Rundle's fault length (L = 200 km) | same | Rundle Figs. 2/3 | -25.1 / -73.6 vs his -26 / -75; with gravity -42.6 vs -45 | not re-run |
| older PSGRN comparison, 8-depth grid | inplane_ve_proto/psgrn_compare.py -> psgrn_compare.png | PSCMP, L = 600 km | 1 to 3 percent of peak; superseded by the corrected-grid rows above (the templates now carry the corrected grid, the PNG does not) | superseded |
| lineage figure | inplane_ve_proto/demo_lineage.py -> inplane_lineage.png | Okada coseismic, uniform-Maxwell factor, flexure scaling, transient | qualitative | not re-run (needs bin/interact) |

### 5.4 Elastic reference: SEAS BP3-QD (../seas_bp_tests/bp3)

seas_bp_tests/bp3 (README_bp3.md).  `run_bp3 ds_km dip vpl outdir stop
sense "extra"`.  Recorded at 25 m, rtol 1e-5, -calc_sigma_dot: dip 30
thrust within 0.23 yr of the HBI (Ozawa) onsets over 1500 yr, 2-cycle
{86.58, 64.65} vs {86.58, 64.68}; dip 60 thrust settles on the 4-cycle
{63.3, 87.1, 91.1, 97.5}; dip 90 89.83 yr.  These are the elastic
references of the viscoelastic sweep.  Not re-run on 2026-12-15 (hours
per case at 25 m).  There is no automated pass criterion; comparison
is against the SEAS community data.

## 6. Cycle runs (ve_cycle_demos/, anti_plane_cycles/)

visco_elastic/ve_cycle_demos (README_ve_cycle_demos.md).

| item | how to run | what it checks | pass criterion | recorded result | status |
|---|---|---|---|---|---|
| demo | `./run_bp3ve_demo [dir] [tmlist] [stop] [sigma] [ds] ...` | runs the elastic reference and VE cases end to end and plots recurrence | none (demo) | 2 km, tM 45 and 200, 1500 yr: completes, 27 s | re-run 2026-12-15 (smoke test only; 2 km is far from converged) |
| sweep | `./run_many_bp3ve_demo ...` then `bp3ve_analyze.py` | settled attractor and recurrence change vs tM for three coupling cases, both branches, dips 60 and 30 | none (science result) | README_ve_cycle_demos.md section 2 | not re-run (25 m, 15000 yr) |
| restart fidelity | `ve_cycle_demos/test_restart_ve.sh` (check_restart.py) | continuous vs checkpoint-extended catalog | same event count, no duplicates, onsets within tol (0.05 yr) | 100 m, tM 50: identical to printed precision (2026-10-04) | not re-run |
| coarse-state resolution | `ve_cycle_demos/run_res_test.sh` (bp3ve_compare.py) | 50 m vs 25 m: period, members within 3 yr, recurrence change within 2 points and same sign, comparable run length | exit 0 if all tags agree | agree for tM 50 and 250, both branches (2026-10-05) | not re-run |
| hereditary integration vs kernel file | recorded in working notes (2026-09-16), not in the repository | locked-fault response of rsf_solve vs the analytic ramp response of the kernel file, both families | none | four digits at 100, 300, 600 yr | no script in the repository |

bp3ve_compare.py reads every catalog row as an event and has no
event-size filter (bp3ve_analyze.py has min_ncell).  It is meant for
the 25 m and 50 m runs, where the catalog rows are system-size
events; at demonstration resolution (hundreds of metres to km) the
catalogs are dominated by small events and its verdicts are not
meaningful.

Antiplane cycle drivers that are demonstrations rather than tests:
ve_cycle_demos/run_mn19_demo (Miyake-Noda sweep with -ve_mode 1,
about 15 min, figure mn19_demo.png), anti_plane_cycles/run_cycles2d
(single and multi-fault experiments, README_cycles2d.md) and
anti_plane_cycles/run_multi_fault_cycles (2 to 64 faults, elastic and
VE, long).

## 7. 3-D (ve3d_uniform/, plate_over_maxwell_c/)

| test | compares | pass criterion | re-run 2026-12-15 | time |
|---|---|---|---|---|
| ve3d_uniform/run_ve3d_uniform | ve_uniform_3d (exact three-pole Prony kernels, Okada rectangles) vs PSGRN/PSCMP for a vertical strike-slip fault and a 30 deg thrust in a uniform Maxwell half-space: surface displacements and horizontal stresses to 12 t_M | coseismic below 1e-3; postseismic below 1e-2 of the postseismic change at stations at least 5 km from the fault; ve_uniform_3d's own exactness checks | coseismic 1e-4; postseismic 0.57 / 0.63 percent (ss), 0.46 / 0.27 percent (thrust), PASS | about 8 min (PSGRN) |
| plate_over_maxwell_c/run_verification.sh | C port vs the original MATLAB codes under Octave | scaled differences printed | not re-run (needs octave); about 1e-9 per README | |
| plate_over_maxwell_c/run_sp_test.sh | layer code vs the Savage-Prescott series; confirms tR = 2 eta/mu | prints PASSED or FAILED | PASSED; -0.2 to -4.5 percent from 2 to 50 tR at nk 1000 | 3 min |
| plate_over_maxwell_c/run_pom_interior_test | interior stresses of the maxwell code vs finite differences of its own displacements | 1e-4 relative | worst 0.76: FAILS as documented (open defect for azimuthal order 1: dip slip, strike slip on dipping planes) | 0.2 s |

ve3d_uniform needs matching PSGRN's low-pass smoothing of the
postseismic part and gives PSGRN's source depths as range edges; both
are explained in ve3d_uniform/README_ve3d_uniform.md, section 2.
rsf_solve itself has no 3-D VE generator: -ve_mode 1 and 2 accept
only 2-D antiplane elements.

3-D LAYERED VISCOELASTIC KERNELS ARE TO BE DEVELOPED.  A possible
route (uniform 3-D kernels through -ve_mode 3 first, then PSGRN/PSCMP
sampling, fit, gates and acceptance against the uniform case) is in
ve3d_uniform/README_ve3d_uniform.md, section 6.

## 8. Documents

- rsf_ve_test_ledger.md (this directory): dated implementation and
  validation ledger, 3-D findings, the in-plane and BP3 sweep updates.
- anti_plane/README_ve_antiplane.md: antiplane validation ledger;
  anti_plane/ve_loading_conditions.md: loading regimes;
  anti_plane/noda_mn_tests.md: Kato and Miyake-Noda replications.
- inplane_ve_proto/README_inplane_ve_proto.md, ve_surface/
  README_ve_thrust_relax.md, psgrn_rundle/README.md: in-plane physics,
  numerics and comparisons.
- ve_cycle_demos/README_ve_cycle_demos.md: cycle demos and the BP3 VE
  sweep results.
- ve3d_uniform/README_ve3d_uniform.md: 3-D benchmark and the 3-D
  kernel roadmap; plate_over_maxwell_c/README.md: the Johnson port.
- ../src/relax/: rsf_ve_theory_and_status.md (theory),
  rsf_ve_implementation_plan.md (build order), relax_fault_ve.md
  (prescribed-slip testbed), ve-note-v6 (theory note);
  ../rsf_solve.md: solver options for VE.

## 9. Known gaps and open items

- No committed, automated test reproduces the ve_surface verification
  numbers (independent-code agreement, cutde comparison, limits,
  Saint-Venant offsets, convergence); they are recorded in
  README_ve_thrust_relax.md only.
- The locked-fault check of the hereditary integration in rsf_solve
  against the kernel file's analytic response is not in the
  repository as a script.
- The PSGRN comparisons have no pass criterion and need an external
  build; they are documented as one-off validations.
- PSGRN 2020 reads the source-depth line as range edges, so the
  "29 0.5 14.5" templates put sources at 0.741 to 14.259 km rather
  than on the 0.5 to 14.5 km patch centres stated in
  psgrn_rundle/README.md (see ve3d_uniform/README_ve3d_uniform.md,
  section 2).  The effect on the quoted 0.2 to 0.5 percent has not
  been checked.
- No independent cycle-level benchmark exists for the in-plane VE path
  (the kernel is validated, the cycle results are not compared with
  another code).
- bp3_ve_kernels.py prints but does not enforce its held-out fit
  residual.
- ve3d_uniform: a smooth residual of about 0.5 percent of the
  postseismic displacement change against PSGRN that none of the
  PSGRN parameters tried changes; not explained.
- plate_over_maxwell_c: interior stresses fail for azimuthal order 1
  (run_pom_interior_test) and the dip-slip orientation on dipping
  planes is an open question (its README).
- Not re-run on 2026-12-15 and recorded only in the READMEs: the
  PSGRN comparisons of psgrn_rundle, the 25 m BP3 VE sweep,
  test_restart_ve.sh and run_res_test.sh, run_xsection,
  run_mn19_demo, run_verification.sh.
- No automated test covers rsf_solve -ve_mode 3 cycles beyond
  run_ve_normal_test's 300 yr regression; the cycle results rest on
  the sweep's own restart and resolution checks.
