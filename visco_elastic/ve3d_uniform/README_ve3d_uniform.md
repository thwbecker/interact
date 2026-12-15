# 3-D viscoelastic benchmark: finite faults in a uniform Maxwell half-space, interact vs PSGRN/PSCMP

Set up 2026-12-15.  This is the first comparison of interact's 3-D
viscoelastic kernels with an independent code.  It covers the
UNIFORM Maxwell half-space only; 3-D layered kernels do not exist yet
(section 6).  Numbers below are for the stated configuration and
should not be read as general error bounds.

## 1. What is compared

Medium: homogeneous half-space, vp 5.2223, vs 3.0151 km/s, rho 3300
kg/m3 (mu = lambda = 30 GPa, nu = 0.25), Maxwell in shear and elastic
in bulk everywhere including the surface, Maxwell time
t_M = eta/mu = 1 yr, no gravity.

Faults (uniform slip of 1 m applied at t = 0, 2 x 1 km patches):

- ss: vertical right-lateral strike-slip fault, strike N, 40 km long,
  surface to 16 km depth (320 patches);
- thrust: 30 deg thrust dipping E, strike N, 40 km long, 20 km down
  dip from 2 km to 12 km depth (400 patches).

Observables: the three displacement components and the horizontal
stresses sxx, sxy, syy at 420 surface stations (x = +-2.5 to +-47.5 km,
y = -50 to 50 km, 5 km spacing), at t = 0, 0.5, 1, 2, 3, 5, 8, 12 t_M.

interact side: `ve_uniform_3d` (src/testing/ve_uniform_3d.c, new),
which evaluates the exact three-pole Prony representation of
src/relax/prony_kernel.c (relaxation times t_M, 1.8 t_M, 1.2 t_M at
nu = 1/4, plus the relaxed constant) with Okada's rectangular
dislocations at correspondence-principle moduli.  It checks itself
against the direct elastic evaluation (t = 0), held-out Laplace
samples, the vanishing relaxed stress and the relaxed (nu = 1/2)
displacement; all at 2e-10 or better here.

Reference: PSGRN/PSCMP 2020 (Wang et al. 2006), built with
tools/psgrn/install_psgrn, point-source Green's functions on a
distance and depth grid, superposed over the same patches.

Scope note: rsf_solve does not use the 3-D three-pole representation
yet.  Its -ve_mode 1 is the single-pole 2-D antiplane special case
(src/rsf_solve/rsf_ve.c), so this benchmark validates the kernel
machinery that a 3-D implementation would use, not a 3-D cycle code.

## 2. Two PSGRN conventions that matter for the comparison

Both were found while setting this up; neither is described in the
PSGRN input-file comments in a way that makes the consequence
obvious.

Source-depth grid.  PSGRN 2020 reads `nzs zs1 zs2` as the edges of
the depth range and places the sources at zs1 + (k + 1/2)(zs2 -
zs1)/nzs (psggetinp.f).  gen_ve3d_uniform.py therefore gives the
fault's top and bottom depth, which puts the sources at the patch-row
centres.  (The templates in visco_elastic/psgrn_rundle and
inplane_ve_proto/psgrn_inputs use "29 0.5 14.5", which by the same
rule gives sources at 0.741 to 14.259 km, not at the 0.5 to 14.5 km
patch centres described in those READMEs.  The effect on the numbers
quoted there has not been checked.)

Low-pass source smoothing.  When the spectrum of the postseismic
response has not decayed within the allowed number of frequencies,
PSGRN multiplies it by a square half-sine wavelet of duration
4 dtg, dtg = nt dt / nfg (psgspec.f, swavelet.f).  The coseismic jump
stays a step; only the postseismic part is smoothed.  For a Maxwell
material that reaches the free surface the low-pass is active, and
at the defaults here the duration is 0.25 t_M.  Without accounting for
it the early postseismic misfit is about 10 percent (PSCMP lags by
about half the wavelet duration); `ve_uniform_3d` takes the duration
as its last argument and applies the same smoothing, and
`psgrn_rise_time.py` reads it from the PSGRN log.  The duration does
not depend on nt (nfg is set by the time window and the shortest
relaxation time, psgprocess.f), so refining the time sampling does not
remove it.

## 3. Results (2026-12-15, master 2d0a37f, defaults of run_ve3d_uniform)

Misfits are maxima over stations and components.  Coseismic: of the
largest coseismic value.  Postseismic: of the largest postseismic
change u(12 t_M) - u(0) (0.072 m and 1.90 MPa for ss, 0.053 m and
6.51 MPa for thrust), for all stations and for the stations at least
5 km from the surface projection of the fault.

| case | coseismic disp / stress | postseismic disp, all / >= 5 km | postseismic stress, all / >= 5 km |
|---|---|---|---|
| ss | 1.2e-4 / 2.1e-4 | 1.0e-2 / 5.7e-3 | 1.1e-1 / 6.3e-3 |
| thrust | 1.1e-4 / 5.7e-5 | 9.5e-3 / 4.6e-3 | 1.5e-2 / 2.7e-3 |

Pass criterion of compare_ve3d_uniform.py: coseismic below 1e-3,
postseismic beyond 5 km below 1e-2.  Both cases pass, with a margin of
less than a factor two for ss.  Controls that should fail and do (ss):
interact without PSGRN's smoothing gives 5.8e-2 / 4.8e-2 postseismic;
interact with nu = 0.3 instead of 0.25 gives 3e-2 / 1e-1 coseismic.

The largest misfits sit at the stations next to the fault ends (for ss
at x = -2.5, y = -20 km, beside the corner of the surface-breaking
fault).  Halving PSGRN's along-dip source spacing (nsub = 2) reduced
the all-station ss stress misfit from 0.11 to 0.047 and left the
beyond-5-km numbers unchanged, so the near-end misfit is attributed to
PSGRN's point-source discretization.  Increasing PSGRN's wavenumber
accuracy from 0.05 to 0.01 and doubling the number of time samples
changed nothing at the printed precision.

Not explained: a smooth residual of about 0.5 percent of the
postseismic displacement change that grows with time and does not
respond to any of the PSGRN parameters tried.  interact's relaxed
displacement agrees with a direct nu -> 1/2 Okada evaluation to 1e-14,
so the residual is either in PSGRN's late-time or near-incompressible
behaviour or in a convention not identified here.  PSCMP prints four
significant digits, which sets a floor of about 1e-3 of local values.

Figures: ve3d_uniform_ss.png, ve3d_uniform_thrust.png (in this
directory from the run above; the compare script writes them into the
work directory): postseismic displacement
change and total surface stress along y = 10 km, interact as lines,
PSCMP as symbols.

## 4. Running it

    tools/psgrn/install_psgrn <dir>                 # once, gfortran
    make bin/ve_uniform_3d                          # or: make testing
    cd visco_elastic/ve3d_uniform
    ./run_ve3d_uniform <dir>/bin                    # both cases

Positional arguments (see the script header): PSGRN bin directory,
cases ("ss thrust"), work directory (tmp_ve3d_uniform), tolerance
(0.01), PSGRN time samples (32, every 0.5 t_M), PSGRN depths per patch
row (1), exclusion distance (5 km).  Cost on one core: PSGRN about
3 min (ss) and 4 min (thrust), everything else seconds; nsub = 2
roughly doubles the PSGRN time.  Green's functions are reused when
the PSGRN input has not changed.

Files: gen_ve3d_uniform.py (inputs for both codes),
psgrn_rise_time.py (PSGRN's postseismic smoothing),
compare_ve3d_uniform.py (metrics, pass/fail, figure),
run_ve3d_uniform (driver); src/testing/ve_uniform_3d.c.

## 5. Limitations

- Uniform medium only: the poles are material constants, so this
  tests the amplitude assembly and the time functions, not a fitted
  ladder.  The layered case is where approximation enters.
- Surface observables only.  Stresses on the fault at depth, which are
  what an rsf_solve kernel needs, would need one PSGRN run per
  receiver depth (PSGRN computes Green's functions for one observation
  depth at a time).
- Prescribed slip; no cycle.
- No gravity.  PSGRN's gravity is a full treatment, interact has none
  in 3-D.

## 6. 3-D layered viscoelastic kernels: TO BE DEVELOPED

Status: not implemented.  rsf_solve has no 3-D viscoelastic kernel
generator of any kind; layered 3-D work in the repository so far
consists of the Johnson plate-over-Maxwell C port
(visco_elastic/plate_over_maxwell_c; surface displacements, verified
against the original MATLAB, with an open dip-slip orientation
question and an interior-stress defect for azimuthal order |M| = 1)
and the finding that the 2-D image construction transplanted to 3-D
is not usable for dip-slip mechanisms (visco_elastic/rsf_ve_test_ledger.md).

A possible route, using pieces that exist, in order:

1. Uniform 3-D through the file interface.  Write a -ve_prony_file
   for a 3-D patch geometry from prony_kernel.c (three shared poles,
   per-pair amplitudes resolved onto receiver slip and normal
   directions, K0 and N0 gate blocks) and run rsf_solve -ve_mode 3
   with it.  This exercises the file path in 3-D with an exact kernel
   and needs no new physics; alternatively wire the three-pole form
   into -ve_mode 1 directly.  A locked-fault hereditary check against
   ve_uniform_3d would be the acceptance test.
2. Sampling layered kernels with PSGRN/PSCMP.  For each source patch
   and slip component, PSCMP stress time series at all receiver patch
   centres, resolved onto the receivers; dK(t) = K(t) - K(0); the
   relaxed limit from a PSGRN run with nt = 2 (t -> infinity).
   Practical points known from this benchmark: one PSGRN run per
   receiver depth (cost scales with the number of depth rows), source
   depths given as range edges, and the low-pass smoothing, which
   either has to be included in the fit (as ve_uniform_3d does) or
   avoided by fitting only samples later than a few wavelet durations.
3. Fit and write.  Shared ladder with the relaxed limit as a
   constraint and a held-out gate, as bp3_ve_kernels.py does in 2-D;
   K0 and N0 gate blocks from PSCMP's t = 0 field (interact's Is is
   in the stress-drop sign convention); near-diagonal entries left to
   the assembled Is, since point-source Green's functions interpolated
   from a grid are least accurate at short range.
4. Acceptance.  The PSGRN route applied to the uniform medium of this
   benchmark must reproduce step 1's exact kernels; then the layered
   kernels are compared with direct PSCMP evaluations at held-out
   receivers.
5. Cost.  N patches give N^2 amplitudes per pole; beyond a few
   thousand patches the amplitude matrices would need the H-matrix
   compression that already exists for Is (hmmvp, HACApK); the
   -ve_mode 3 reader stores the amplitude matrices as dense PETSc
   matrices (src/rsf_solve/rsf_ve.c).

Open questions for that work: whether PSGRN's full gravity or
interact's 2-D buoyancy-row formulation should be the reference
(visco_elastic/psgrn_rundle found a factor-two difference in the early
gravity effect), the size of the residual noted in section 3, and the
memory and time cost of per-depth PSGRN runs for realistic faults.
