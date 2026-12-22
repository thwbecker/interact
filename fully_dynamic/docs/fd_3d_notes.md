# What the 2-D validation means for 3-D (notes of 2026-12-21, from the 2-D results and the 3-D code and record)

For planning; nothing in the 3-D code was changed. Record: fd_plan.md; hand-off: HANDOFF.md section 4b.

## 1. Do the 2-D errors exist in 3-D?

| 2-D error | in 3-D | basis |
|---|---|---|
| lags cut by a tolerance, remainder added too early (-fd_hp_keep) or dropped (-fd_tail) | no: 3-D responses end after the S wave, and every table's window is the S travel time over the largest distance, without a tolerance: planes (fd3d_tab_create), cross-plane tables including images (rmax/cT + 12 steps, up to twice the depth further), virtual surface and strips (Lsf in rsf_fd.c) | code read 2026-12-21 |
| compression error adding up | possible in principle: runs of lags on one quadratic, tolerance 1e-10 of the envelope, 1000 times tighter than in 2-D | -fd3d_dp 0 against 1: 2e-10 in slip rate (test suite) |
| integration too coarse for an element near its mirror image (cdh_entry_split) | not in this form: Tada's kernels are closed forms, no quadrature. But the closed forms subtract large terms close to edges and corners (offsets 1e-3 a and 1e-7 a in the code) | not measured for cells very near the surface at a shallow dip |
| damping term of the wrong sign for elements at the trace | look for it: the diagonal of the first-lag operator must be negative for every cell; in 2-D this one number would have shown the error at once | proposed check 1 |

## 2. Checks to do first, cheap to expensive

1. For every table set-up: the self term of the first lag is negative and near -eta; the sum of all lags equals the static
   operator (the static gate already does this) for shear and normal stress. A few lines in the set-up; also useful in 2-D.
2. Final state of a rupture against exact statics (Okada): the idea of static_check.py; independent of any other code.
3. Quasi-2-D: a long fault against the 2-D code, now validated to 0.5 percent, for 60, 30 and 10 degrees, buried and reaching the
   surface, one and two faults. The buried 30 degree case exists (step B6, 0.3 to 0.6 percent, against the prototype); the surface-reaching
   ones do not and are the open item of steps B5 and B7 (slow convergence at the trace). This is the best use of the 2-D work.
4. One-plane fault cut in two with a tiny kink: exists (step G1, fd3d_test multi).
5. SCEC: TPV10 and TPV101 at 250 m. TPV14: the branch at the junction.

## 3. Lessons for the method

- A match with one other code is not enough. sem2dpack was wrong by 1 to 60 percent on dipping faults with too little damping, and
  its coarse mesh moved BP3 event 3 by 23 yr. Refine the reference too, and look at the normal stress, not only at slip.
- Test over the whole parameter range used later. Every 2-D error found today was invisible at 90 degrees and grew towards the
  shallow dips that Cascadia has.
- Give ruptures a firm start where faults interact; a marginal one tests the start, not the waves.
- Two agreeing element sizes do not exclude an error common to both (the window tolerance).

## 4. Cost and speed

- Already there: MPI for tables, history and solves; early hand-back by traction difference (about 5 times less wall time per
  cycle, step L3).
- Tried twice and not usable: steps of several substeps (-fd_kmax3, damped Jacobi and Newton-Krylov). At arrest edges only the fast
  solution exists for a long step, so a better solver will not help (L1). HANDOFF.md listed this as the next speed step; it is not.
- Memory limits: dense cross tables grow about 32 times when the element size is halved (TPV14 at 250 m: 66 GB). Planar faults
  (Toeplitz) are far cheaper. On walter (1 TB): one or two planar faults at 250 m, not general geometries at 125 m.
- Cascadia-like 3-D (dip 10 degrees, 250 m, 100 km by 150 km): 240,000 cells per plane with a free surface. The mirror image is exact only for
  vertical faults, and the virtual surface adds dense couplings. Not feasible with the present scheme; 1 to 2 km cells at most, which
  needs a larger Dc. A first 3-D step would be a planar thrust in a whole space with exact half-space statics (-fd_hs_static, a few percent
  off for buried faults, 10 percent and more at the trace; step G4).

## 5. Order proposed

1. Checks 1 and 2 above (days, small code). 2. Quasi-2-D matrix (3). 3. TPV10 / TPV101 at 250 m. 4. Trace convergence for surface-
reaching dips; decide whether it is good enough for megathrusts, which may be buried. 5. BP5-FD beyond its first event at two sizes.
6. Only then 3-D stepovers and any Cascadia-like geometry.
