# rsf_solve visco-elastic implementation: test ledger and status

TWB / Claude, August 24, 2026. Supersedes the status portions of
rsf_ve_theory_and_status.md; the theory sections there remain valid.
Companion: rsf_ve_layered_fit_design.md (7b fit design),
relax_fault_ve.md (testbed usage), ve-note-v5/v6 (theory note).
Numbers are specific to the tested configurations named below.

## What is validated, with the numbers

Uniform Maxwell half space (the exact case; steps 1 and 2):
- Three-pole Prony representation of all stress kernels (rates t_M,
  1.8 t_M, 1.2 t_M at nu = 1/4), amplitudes from sampled
  effective-moduli assemblies: elastic-sum, held-out-pole, and
  relaxed-limit identities pass at rounding (1e-13 to 1e-15) on
  Okada, plane-strain, and triangular kernels (ve_check), including
  a nu = 0.35 cross-check; displacement kernels carry no t_M pole
  and relax to the nu = 1/2 field.
- Time histories against Gaver-Stehfest numerical inversion at 8e-5
  (ve_laplace_check; the inverter floors near 1e-4).
- Prescribed-slip testbed (relax_fault_ve): closed-form route
  1.5e-14; interior stresses are exact by the same machinery. The
  section-1 effective-modulus scheme (relax_fault) is a
  one-relaxation-time approximation (late e-folding 1.005 t_M vs the
  exact 1.8 t_M) and is retained for comparison only.
- rsf_solve step 3 plumbing (delivered as a patch; adoption status
  to confirm): -maxwell_time sampling, SI scaling, matvec
  verification shared by dense, hmmvp, and HACApK paths at 4e-14 to
  2.5e-7 depending on tolerance; option-absent runs byte-identical.

2-D antiplane layered (elastic plate over Maxwell substrate; exact):
- His dip = -90 screw element verified against the closed-form
  surface profile at 2e-8 (visco_elastic/anti_plane/run_test, corrected).
- Image machinery through the element against the independent
  Rybicki arctan series at 1e-15 to 2e-15, all anchors and Gamma in
  [-1, 1], general rigidity contrast Gamma(s) = Gamma_0 +
  (1 - Gamma_0) b / (s + b).
- Prony fits against the independent Nur-Mavko time series: np =
  2..6 gives 3e-2 / 4e-3 / 6e-4 / 1.4e-4 / 1.4e-5 of coseismic on
  the [b/15, 1.5b] ladder; ladder floor and image truncation are
  paired (n_img 40 to 80 with that floor). Profile figures
  (run_layered_test): elastic dots exact at print precision,
  displacement 1 to 2e-4 per curve, velocity 2e-4 to 5e-3 per curve
  via the velocity-consistent s-domain fit (absolute 1e-5 level).

3-D layered, what the truth looks like (Kaj propagator, surface):
- True relaxation spectrum: three real branches over kH; the slow
  flexural branch reaches rate 0 at k = 0, so any finite exponential
  set truncates the far field.
- Shared-rate fits of the true responses: over 24 mechanisms/depths
  x 20 stations x 3 components (1140 signals), one optimized
  six-rate ladder (0.038, 0.186, 0.441, 0.909, 1.542, 2.459 in
  units of a = 1/(2 t_M)) fits at median 1.2e-4, worst 3.2e-3; the
  plain geometric [a/30, 2a] is within a factor two; np = 4 median
  1.5e-3. The ladder transfers across H = 10/20/40 unchanged in
  a units. Velocities consistent with finite differences at 1e-3.

## What does not work, deliberately on the record

- The scalar image construction (2-D-exact) transplanted to 3-D:
  recovers 5 to 66 percent of the true transient amplitude, thrust
  horizontals with near-zero shape correlation; relaxed mid-plate
  strike slip 3 percent vs the true 73 percent of coseismic. Not
  usable as a 3-D layered kernel at any tested depth fraction or
  mechanism. ve_pom_compare.c documents this.
- Rate ladders placed on the cubic-root branches: worse than blind
  geometric (amplitude weighting, not root support, governs).
- np = 8 on the fixed 2-D ladder span: degrades (basis crowding).

## Interior stresses (the current work front)

The pom maxwell propagator extension (-zr): interior transient
displacements plus szz, sxz, syz from the state vector, propagation
direction and physical z-up conventions established by derivation
from the generator matrix and finite-difference calibration.
- VALIDATED at the FD floor (1e-6): strike slip on vertical planes
  and tensile sources (azimuthal orders 0 and 2), t = 10/100/500 yr,
  zr = 2/8/14 km in a 20 km plate; free-surface tractions vanish at
  zr -> 0; t -> 0 null.
- OPEN DEFECT: azimuthal order |M| = 1 content (dip slip on any
  plane, strike slip on dipping planes) fails at the 0.1 to 0.9
  level. Two candidate fixes tested negative (removing the M = -1
  synthesis flips; a diag(1,-1,1,-1) parity conjugation, which
  improved syz twentyfold while worsening szz). Next: mask azimuthal
  orders one at a time in the wavenumber loop and read the required
  transform off measured per-order ratios, or derive the convention
  from pom_source_vectors against the m-file. Until fixed, interior
  stresses are trusted only for the validated content classes.
- Not yet built: in-plane components sxx, syy, sxy (ingredients
  already synthesized in code: the horizontal divergence, the uz
  gradient, and the generator row-2 identity for sxx); interface
  continuity check at z = H; the uniform-Maxwell interior anchor
  against the exact three-pole stresses (needs the layer variant
  extended with tR1 = tR2, or an independent route); finite-fault
  quadrature (the layer code's Gauss template).

## What to do next with rsf_solve, in order

1. Close the |M| = 1 defect and add sxx/syy/sxy; then the
   uniform-Maxwell anchor decides whether the interior extension is
   trusted (acceptance: match the exact three-pole interior stresses
   at the fit-accuracy level over the time grid).
2. Confirm/apply the step 3 plumbing patch in rsf_solve (dense and
   H-matrix verification banner; np > 1 H-matrix check on a real
   host is still pending from the container-only test).
3. Implement the -ve_prony_file route: header (np, shared rates),
   per-pair amplitude rows, held-out TIME samples in the
   verification banner. Generator script wraps the extended pom for
   layered 3-D; the uniform case needs no file (exact poles).
4. Step 4 proper: per-pole state vectors h^(p) (np = 6 layered, 3
   uniform), exact-exponential update, checkpoint layout sized by
   VE_MAX_NP = 6; slider and small-array regression against the
   elastic path and against relax_fault_ve limits.
5. First layered cycle applications in 2-D antiplane (exact
   machinery, already validated end to end) while 3-D interior
   kernels mature; Savage-Prescott as the cycle benchmark.


## UPDATE, 2026-08-26 (appended; supersedes specific rows above)

1. 2-D antiplane layered numbers above are PRE-FIX: the layered
   construction (ve_layered_antiplane_sample, ve_rybicki_antiplane_uz,
   ve_nur_mavko_uz/vz) carried only one image family per reflection
   order; the second family (depths 2nH - [c2, c1]) was added after
   validation against a finite-difference solve and a k-space closed
   form (order-unity far-field effect: through-plate relaxed offset
   du/4 instead of du/2).  Corrected np table (held-out / time-domain
   of coseismic, [b/45, 1.5b] ladder, n_img 600): np = 2..6 gives
   2.1e-2/9.5e-2, 8.8e-4/1.7e-2, 1.1e-4/4.2e-3, 2.4e-5/1.0e-3,
   1.2e-6/1.1e-4.  np = 7/8 overfit (held-out improves, time-domain
   degrades); defaults stay np = 6, VE_NIMG_DEF 600.

2. The 3-D scalar-transplant row under "what does not work" was
   measured WITH the missing family and overstated the failure.
   Re-measured with both families (ve_pom_compare2,
   visco_elastic/kernel_checks/run_pom_transplant_test): the construction is SH-exact
   and P-SV-deficient; vertical strike-slip recovers 0.46-0.82
   amplitude at 0.78-0.88 shape correlation, dip-slip/tensile/dipping
   mechanisms remain at 15-50 percent.  Verdict unchanged in
   substance (not a 3-D kernel route; useful SH prior), severity
   corrected.

3. "What to do next" items 2, 4 (step-5 form), and 5 are DONE: the
   plumbing became -ve_mode 1/2 in src/rsf_ve.c; the exact-exponential
   h mode runs with STAGE-CONSISTENT sink forcing (-ve_h_stage 1
   default; the lagged variant biases relaxation-critical recurrence
   by tens of percent, found via exact-Erlang-chain cross-checks); the
   2-D antiplane cycle applications include the Savage-Prescott
   benchmark, BP5-style cycles, the Kato (2002) and Miyake & Noda
   (2019) replications, and the SEAS BP1-QD elastic anchor (78.3 yr
   over 3000 yr; the codes of Erickson et al., 2020: about 78.3 to 78.8 yr).  Entry point:
   visco_elastic/anti_plane/README_ve_antiplane.md.  Items 1 (|M| = 1
   interior stresses plus sxx/syy/sxy) and 3 (-ve_prony_file) remain
   the open 3-D front; in-state h (step 4 proper) remains the
   robustness upgrade.

4. New machinery findings on the record: (a) restart chaining wrote a
   checkpoint at the restart step with an invalid dt (fixed); (b) the
   -ve_mode 2 assembly caches samples by (x_i - x_j, z_i, z_j)
   (exact; 8x at 16 faults); (c) -field_stress adds shear-stress
   field frames alongside the slip-rate frames.

## UPDATE, 2026-10-06 (appended): in-plane plate-over-Maxwell surface displacements

Validation chain for the physics behind -ve_mode 3 kernels
(inplane_ve_proto), established with surface displacements of a
surface-breaking 30 deg thrust to 0.5 H (Rundle 1982 geometry), no
gravity and interface-buoyancy gravity.  Details and numbers in
visco_elastic/psgrn_rundle/README.md and visco_elastic/ve_surface/
README_ve_thrust_relax.md.

- Two independent 2-D codes (inplane2d.py; ve_surface/
  ve_thrust_relax.py, written independently, closed-form half-space
  part, graded k grid with Filon rule): postseismic change agrees to
  1e-3 slip at 10 and 90 tM, gravity on and off.  Coseismic field vs
  cutde (Nikkhoo triangular dislocations): 5e-5 slip.  Relaxed
  far-field offset = Saint-Venant value exactly in four geometries.
- PSGRN/PSCMP (3-D, 2-D limit with L = 2000 km), no gravity: -0.2
  percent at 10 tM, +0.5 percent at 90 tM once the PSGRN source
  depths sit on the patch centres; insensitive to every other PSGRN/
  PSCMP numerical parameter.  Rundle (1982) Fig. 2 reproduced by
  PSCMP at his fault length (-25.1/-73.6 vs -26/-75); the 2-D
  infinite-fault basin is 15 percent deeper at 45 tau_a for that
  reason only.
- Gravity: interface buoyancy (ours) vs PSGRN full gravity: factor
  ~2 overstatement of the early-time gravity effect (4.5 percent of
  the basin at 10 tM), agreement late (1.3 percent at 90 tM); dropped
  term rho g div u, relative size rho g H/mu = 0.03.  A pre-stress-
  advection variant without self-gravitation is ill-posed at long
  wavelength; the proper fix is the 6x6 system with the potential.
  For cycles this is a few percent of the gravity part of the
  relaxation, itself a 1-2 point recurrence modifier.
- Relaxation-time conventions: interact uses tau_M = eta/mu
  throughout (-ve_tmaxwell_yr, inplane2d tau, bp3_ve_kernels tM).
  Johnson's plate_over_maxwell codes (and their C port) use tR =
  2 eta/mu = Savage-Prescott tau_a; verified by an exact test
  (plate_over_maxwell_c/run_sp_test.sh) and now stated in that
  README and help.  Rundle's tau_a, Kato's and Miyake-Noda's t_r are
  also 2 eta/mu, as the respective notes say.
- plate_over_maxwell_c: the original 100-point wavenumber grid is 7
  to 12 percent low at 50 tR (option -nk added); the dip-slip field
  on a dipping plane matches the 2-D codes only with the mirrored
  moment tensor (open item, in that README); it is not a reference
  for dipping faults until resolved.

## UPDATE, 2026-10-24 (appended): BP3 viscoelastic cycle sweep complete

The 25 m, 15000 yr sweep of visco_elastic/ve_cycle_demos (dip 60 and 30,
thrust and normal, three coupling cases, twelve Maxwell times) is
complete and read; results and their interpretation are in
visco_elastic/ve_cycle_demos/README_ve_cycle_demos.md section 2.  In one
line: simple cycles (dip 30) change recurrence by at most a few
percent with a smooth t_M dependence and only through the
normal-stress channel; the near-bifurcation dip-60 cycle switches
attractor (-5 percent thrust, -8 percent normal) for every t_M up to
12 T with a switching time that grows linearly with t_M.  Verification
of the machinery used: restart (bitwise), resolution (50 vs 25 m
within a cycle), tolerance (rtol 1e-6 and dt_max unchanged),
kernel physics vs PSGRN (0.5 percent, no gravity).

## UPDATE, 2026-12-15 (appended): in-plane test index

The in-plane tests, comparisons and their pass criteria are indexed
in visco_elastic/README.md, with a re-run of the
automated gates at master 6682543 (run_inplane_proto_test including
T5, run_tau_scaling_test, run_ve_normal_test: all pass).  T5
(rundle_relax_test.py), previously recorded as never run, completed
in about 200 s.

## UPDATE, 2026-12-15 (appended): 3-D uniform-Maxwell benchmark

visco_elastic/ve3d_uniform: the exact three-pole Prony kernels of
prony_kernel.c, evaluated for finite rectangular faults (new binary
ve_uniform_3d), against PSGRN/PSCMP for a vertical strike-slip fault
and a 30 deg thrust in a uniform Maxwell half-space.  Coseismic
agreement 1e-4; postseismic displacement and surface stress within
0.3 to 0.7 percent of the postseismic change at stations at least
5 km from the fault, larger next to the fault ends (PSGRN point-source
discretization).  Requires matching PSGRN's low-pass smoothing of the
postseismic part.  rsf_solve does not use the 3-D three-pole form;
3-D layered kernels are not implemented (README_ve3d_uniform.md,
section 6, lists a possible route).

## UPDATE, 2026-12-15 (appended): one directory for all VE tests

test_relax/ (inplane_ve_proto, plate_over_maxwell_c, psgrn_rundle,
ve_surface, ve3d_uniform, the loose scripts now in kernel_checks/,
this ledger) and test_twod/anti_plane, anti_plane_cycles and
ve_cycle_demos moved to visco_elastic/, with every reference in the
repository updated.  visco_elastic/README.md is the single index
(supersedes README_ve_inplane_tests.md); visco_elastic/run_all_ve_tests
runs the automated tests (quick level: 8 tests, 182 s, all PASS at the
move).  Fixes made while re-running everything from the new location:
run_ve_tests exits nonzero on failure and includes ve_laplace_check;
anti_plane/run_test has a numerical pass criterion (2.9e-8 against the
closed form) and works without gnuplot; pom_interior_fdcheck.py no
longer hardcodes the author's path; run_sp_test.sh and
run_pom_interior_test build pom themselves.
