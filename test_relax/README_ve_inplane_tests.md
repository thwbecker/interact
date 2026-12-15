# In-plane (plane-strain, mode II) viscoelastic thrust cases: test and benchmark index

This file lists every test, benchmark and literature comparison that
exists for the 2-D in-plane viscoelastic machinery (elastic plate over
a Maxwell half-space, optional interface-buoyancy gravity, dip-slip
faults in cross section) and for the rsf_solve -ve_mode 3 cycle runs
built on it.  For each entry it states what is compared, against what,
how to run it, what it needs, the pass criterion (or that there is
none), and the last recorded result.  Physics and design are described
in the per-directory READMEs referenced below; this file only indexes.

The "re-run 2026-12-15" column was produced at master 6682543 on a
2-core Linux container (gcc 11.4, PETSc 3.25.5 without MPI, numpy,
scipy 1.15, sympy 1.14).  Run times are for that machine and are
indicative only.  Entries marked "not re-run" quote the number from
the README named in the entry and have not been reproduced since.

The antiplane counterpart is test_twod/anti_plane/README_ve_antiplane.md.
The 3-D benchmark (finite faults in a uniform Maxwell half-space
against PSGRN/PSCMP) and the status of 3-D layered kernels, which do
not exist yet, are in test_relax/ve3d_uniform/README_ve3d_uniform.md.

## 1. Kernel machinery gates (automated, pass/fail)

Driver: `test_relax/inplane_ve_proto/run_inplane_proto_test` (runs the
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
  finite fault length (section 3, PSCMP at his length), so the
  tolerance accommodates a known 2-D vs 3-D difference rather than a
  numerical error.
- Several thresholds are much looser than the values obtained (T2,
  T4b).  The values in the "re-run" column are the more informative
  numbers; a regression that stays inside the threshold would not be
  flagged.

## 2. Kernel files for rsf_solve -ve_mode 3 (automated, pass/fail)

| test | how to run | compares | pass criterion | re-run 2026-12-15 | time |
|---|---|---|---|---|---|
| S1 / S2 / S3 | `test_relax/inplane_ve_proto/run_tau_scaling_test [dir]` | one sampling pass emits files for several Maxwell times (cache reuse, 0 resamples); a ladder-scaled file vs a directly generated one; with and without gravity | ladder ratio 1e-7; K0/N0 gate blocks 1e-14; amplitude blocks 1e-7 of their scale (tau_scale_compare.py) | amplitudes 1e-11 (shear, g on), 1.6e-9 (normal, g on), 6e-13 / 3e-13 (g off); ladder 2.2e-9 (8-digit file format); ALL GATES PASS | 22 s |
| N1 / N2 / N3 | `cd test_relax/inplane_ve_proto; ./run_ve_normal_test [dir]` (needs bin/rsf_solve; must be run from its directory) | shear-only file with -calc_sigma_dot is refused; two-family file without it ignores the normal blocks; K0 vs assembled Is and N0 vs assembled In; normal family off is bit-identical to a shear-only file | K0, N0 deviation < 5 percent; catalogs identical (cmp) | K0 0.68 percent, N0 1.16 percent, bit-identical, ALL GATES PASS | 26 s |
| held-out fit residual | printed by bp3_ve_kernels.py for every file | fitted Prony ladder vs one sample not used in the fit, per traction family | none (printed only, not enforced) | ds = 1 km, gravity: 4.6e-4 shear, 1.1e-3 normal; ds = 5 km, no gravity: 2.6e-2 shear, 4.9e-2 normal | |
| runtime K0 / N0 gate | inside rsf_solve -ve_mode 3 at start-up | file's elastic K0 (N0) block vs the assembled Is (In), off-diagonal entries with abs(i-j) > 2 | relative norm below -ve_prony_k0tol (default 0.05); a pure sign error reads 2.0 | see N2 | |

The N1 refusal path aborts rsf_solve on purpose; the shell then prints
an "Aborted" line, which is expected.

## 3. Literature and code-to-code comparisons (no automated pass criterion)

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

## 4. Elastic in-plane benchmark: SEAS BP3-QD

seas_bp_tests/bp3 (README_bp3.md).  `run_bp3 ds_km dip vpl outdir stop
sense "extra"`.  Recorded at 25 m, rtol 1e-5, -calc_sigma_dot: dip 30
thrust within 0.23 yr of the HBI (Ozawa) onsets over 1500 yr, 2-cycle
{86.58, 64.65} vs {86.58, 64.68}; dip 60 thrust settles on the 4-cycle
{63.3, 87.1, 91.1, 97.5}; dip 90 89.83 yr.  These are the elastic
references of the viscoelastic sweep.  Not re-run on 2026-12-15 (hours
per case at 25 m).  There is no automated pass criterion; comparison
is against the SEAS community data.

## 5. Viscoelastic cycle runs and their supporting tests

test_twod/ve_cycle_demos (README_ve_cycle_demos.md).

| item | how to run | what it checks | pass criterion | recorded result | status |
|---|---|---|---|---|---|
| demo | `./run_bp3ve_demo [dir] [tmlist] [stop] [sigma] [ds] ...` | runs the elastic reference and VE cases end to end and plots recurrence | none (demo) | 2 km, tM 45 and 200, 1500 yr: completes, 27 s | re-run 2026-12-15 (smoke test only; 2 km is far from converged) |
| sweep | `./run_many_bp3ve_demo ...` then `bp3ve_analyze.py` | settled attractor and recurrence change vs tM for three coupling cases, both branches, dips 60 and 30 | none (science result) | README_ve_cycle_demos.md section 2 | not re-run (25 m, 15000 yr) |
| restart fidelity | `./test_restart_ve.sh` (check_restart.py) | continuous vs checkpoint-extended catalog | same event count, no duplicates, onsets within tol (0.05 yr) | 100 m, tM 50: identical to printed precision (2026-10-04) | not re-run |
| coarse-state resolution | `./run_res_test.sh` (bp3ve_compare.py) | 50 m vs 25 m: period, members within 3 yr, recurrence change within 2 points and same sign, comparable run length | exit 0 if all tags agree | agree for tM 50 and 250, both branches (2026-10-05) | not re-run |
| hereditary integration vs kernel file | recorded in working notes (2026-09-16), not in the repository | locked-fault response of rsf_solve vs the analytic ramp response of the kernel file, both families | none | four digits at 100, 300, 600 yr | no script in the repository |

bp3ve_compare.py reads every catalog row as an event and has no
event-size filter (bp3ve_analyze.py has min_ncell).  It is meant for
the 25 m and 50 m runs, where the catalog rows are system-size
events; at demonstration resolution (hundreds of metres to km) the
catalogs are dominated by small events and its verdicts are not
meaningful.

## 6. Known gaps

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
