# 3-D fully dynamic: what works, what it costs, how it compares, what to do next

Reassessed 2026-12-28 (sections A to D); sections 1 to 4 are the notes of 2026-12-21, corrected where marked. Record: fd_plan.md. Runs of 2026-12-28: fd_checks/speed3d.

## Where to start (2027-01-02, after the 2-D work)

What 2-D hands over: exact restarts (also in 3-D, one fault, stop after its dynamic phase: bit-identical; a second phase after a restart is not tested in 3-D), thinned output, `run_case.sh`, `start_state.py`, and the 3-D code split into nine files.

| step | why now | done when |
|---|---|---|
| 1. The virtual surface for dipping faults (section C): final state of a prescribed slip against exact statics (Okada), for patch widths of 0.5 to 8 km at 500 and 250 m | it decides whether a fault to the trench can be done at all with this method; cheap, no rupture needed | slip or traction at the trace changes by less than 1 percent between two widths, or the method is given up for exact half-space kernels |
| 2. The same with time: long 3-D fault against the 2-D code, 60, 30, 10 degrees, buried and to the surface | uses the validated 2-D results; no other code needed | slip within 1 to 2 percent, as in 2-D |
| 3. Restart with two phases; snapshots inside 3-D phases | long runs need the first, movies the second | test_restart_exact.py has a 3-D case |
| 4. One buried megathrust plane with H-matrix statics, QD against FD over several events | first 3-D science case that the present code can do | |
| 5. Splays: dense tables need compression in space (section B) | memory grows 30 times per halving | |

What 2-D says about the physics to expect: FD events start at other depths than QD ones and then rupture in the other direction; splay rupture needs a deep start and splays close to failure; cycles need more than 10,000 yr to settle.
So 3-D runs should start from settled 2-D-like states, not from uniform stress, and single events from QD states must not be taken as typical FD events.

## A. Verdict

| problem | with our code | why |
|---|---|---|
| one planar fault, whole space or deeply buried, or vertical strike slip with the mirror image: ruptures and cycles | ready; needs a cycle benchmark | TPV101 at 100 m: arrivals 0.08 to 0.13 s late, slip 0.3 to 1.1 percent; 3 min on 16 ranks |
| two parallel planes (stepovers) | runs, QD against FD done at 1 km (two cycles) | no external reference for the rupture |
| several planes at an angle, buried | runs, dear | dense tables between planes: 30 times the memory for half the element size |
| **dipping fault that reaches the surface (a megathrust to the trench)** | **not usable yet** | slip near the surface depends on how wide the virtual surface is, see C |
| branches, splays that touch | not solved | TPV14 branch slips 1.63 m against 0.62 m |
| curved megathrust with splays at 250 to 500 m | needs new development | both points above, and space compression of the tables |

So a first 3-D science case is within reach on one plane; a 3-D Cascadia section with splays is not a matter of running the present code. How long the development takes was not estimated.

## B. Cost, measured (TPV101, one plane 39 by 24 km, 15 s, second order; donny, 2 x 16 cores)

| element | cells | steps | ranks | wall | memory, all ranks | arrival at 9 km / 12 km (100 m reference 4.73 / 6.28 s) | slip there (4.94 / 3.74 m) |
|---|---|---|---|---|---|---|---|
| 500 m | 3,744 | 208 | 1 | 4 s | 0.1 GB | 11.2 s / none | 2.24 / 0 (cohesive zone not resolved) |
| 250 m | 14,976 | 416 | 1 / 16 | 49 / 13 s | 0.8 / 2 GB | 5.27 / 7.18 | 4.75 / 3.61 |
| 125 m | 59,904 | 831 | 16 | 113 s | 13 GB | 4.85 / 6.48 | 4.86 / 3.69 |
| 100 m | 93,600 | 1039 | 1 / 16 | 884 / 181 s | 7.6 / 16 GB | 4.81 / 6.41 | 4.88 / 3.71 |

- 9 microseconds per cell and step on one core at 100 m; 16 ranks give a factor of 4 to 5 only (the inverse FFT and the full slip rates are kept on every rank).
- For one plane the work per simulated second grows as dx^-4 and the memory as dx^-3 (code: FFT in space, direct sum over all lags in time). Computed, not run: 150 by 100 km at 500 m 6 GB of lag data, at 250 m 49 GB.
- The static part must be a dense Is (the set-up check reads its rows; H-matrices are refused): 28 GB at 60,000 cells, 461 GB at 240,000 (computed). This is the first limit for one large plane, and the easiest to remove.
- Dense tables between planes and for the virtual surface: memory about dx^-5. TPV14: 2.3 GB at 500 m, 69 GB at 250 m, several TB at 100 m (estimated 2026-10-31).

## C. The virtual surface: slip at the trace is not converged (TPV10, 60 degrees normal, new 2026-12-28)

Slip at the surface, centre, against Kaneko's SPECFEM3D (100 m): the surface patch extends "margin" beyond the fault's ends.

| element | margin | slip at 8 / 12 / 15 s | slip rate at 15 s | arrival | slip at 12 km depth, 15 s |
|---|---|---|---|---|---|
| reference | | 2.40 / 3.00 / 3.07 m | | 2.32 s | 4.86 m |
| 500 m | 1 km | 1.77 / 2.80 / 3.14 | 0.005 m/s | 2.58 | 4.48 |
| | 2 km | 1.96 / 3.14 / 3.56 | 0.03 | 2.50 | 4.56 |
| | 4 km | 2.18 / 3.64 / 4.16 | 0.05 | 2.50 | 4.67 |
| | 8 km | 2.33 / 4.19 / 4.91 | 0.08 | 2.50 | 4.84 |
| 250 m | 0.5 km | 2.71 / 3.18 / 3.18 | 0 | 2.42 | 4.47 |
| | 2 km | 3.33 / 4.03 / 4.07 | 0 | 2.42 | 4.59 |

At 250 m the slip stops, but the margin still decides it: 0.5 to 2 km adds 0.89 m, a third more than the reference. No wider margin was run at 250 m.
A wider surface should bring the slip to a limit; instead it goes on growing, and at 500 m the fault does not stop by 15 s. So the agreement of 3.14 m with 3.07 m noted on 2026-10-25 depended on the narrow surface and is no validation. Cause not found (late-time coupling between surface and fault is one
candidate, not tested). Without this solved, no 3-D result for a fault that breaks the surface at a dip should be used. In 2-D this problem does not exist: the reflected waves are exact there.

## D. Against other approaches (published; read in full text 2026-12-28 by a literature search, not re-checked line by line)

| method | geometry | 3-D FD cycles shown | size and cost as stated |
|---|---|---|---|
| spectral boundary integral (BICyclE; Lapusta and Liu, 2009) | one plane | yes | 600 x 600 cells, 20 processors |
| the same, non-periodic, GPU (Roy et al., 2026, preprint arXiv 2612.08601) | one plane | yes, BP7-FD-A, 10 yr | 80 x 80 cells: 15.5 h on 16 cores, 1.1 h on one A100, set-up extra |
| space-time boundary integral with fast domain partitioning (Ando; Kaikoura) | 14 faults | no | 256 nodes, 60 to 80 min, 10 to 20 TB |
| FDP with H-matrices (Sato and Ando, preprint arXiv 1903.02118) | any in principle | no; 2-D antiplane tests | N log N; 0.4 percent |
| spectral-element, discontinuous Galerkin, finite difference (SPECFEM3D, SeisSol, SORD) | any, true free surface | none found | SORD, TPV3 at 50 m: 10 million nodes, laptop, 8 h; SeisSol, Palu: 3072 nodes, 5.5 h |

- No published comparison runs two of these on the same problem and machine, so no factor between them can be given. Ours belongs to the first two rows for one plane; accuracy there is that of the others at the same element size (TPV101: references differ by 1 to 7 percent in peak slip rate).
- Boundary integrals need only the fault, which is what makes cycles affordable; volume codes have cost linear in volume and a true free surface at any dip. For a dipping, curved, surface-breaking megathrust with splays they are the ones shown to work for single ruptures.
- No published 3-D FD cycle on faults that are not parallel, with any space-time boundary integral code, was found. Four or more relevant papers could not be read in full (Ando, 2016; Luo, Duan and Liu, 2020; Liu, Duan and Luo, 2020; Uphoff et al., 2017); nothing is taken from them.

## D2. BP7-FD-A, a published 3-D FD cycle benchmark (2026-12-29)

benchmarks/run_bp7.sh and cmp_bp7.py; one plane of 800 m in a whole space, 10 yr; reference: two runs of a spectral code on the SEAS platform (bwang.3, .4). The two published runs differ by 0.1 percent in the interval.

| | cells | interval, last 5 events [yr] | peak slip rate [m/s] | slip at the centre [mm] | time |
|---|---|---|---|---|---|
| reference | 10 / 5 m | 0.8877 / 0.8886 | 0.223 / 0.219 | 28.02 / 28.04 | |
| ours, FD | 20 / 10 / 5 / 2.5 m | 0.9201 / 0.8988 / 0.8876 / 0.8866 | 0.270 / 0.245 / 0.227 / 0.225 | 29.07 / 28.40 / 28.05 / 28.02 | 7 / 189 s, 16 ranks; with H-matrices 5 m 898 s, 16 ranks, 2.5 m 6453 s, 24 ranks |
| ours, QD | 20 / 10 / 5 m | 0.8673 / 0.8368 / 0.8224 | 0.044 / 0.042 / 0.040 | 27.37 / 26.41 / 25.95 | 3 / 161 s; 5 m 708 s, 12 ranks, H-matrices |

The interval changes by 0.0213, 0.0112 and 0.0010 yr when the cells are halved; at 2.5 m it is 0.2 percent below the 5 m reference and the peak slip rate 3 percent above it (the two reference runs differ by
0.1 and 2 percent). An extrapolation from 20, 10 and 5 m alone gave 0.876 yr and was wrong. The slip of the settled events is the plate rate times the interval and is no separate check. Not the same as the benchmark: one slip component instead of two, and the stress perturbation of event 1 at once instead of within 1 s; effects not tested.
Published time for 10 m on 16 cores: 15.5 h (Roy et al., 2026, another method and machine).

H-matrix statics for one plane (-use_hmatrix with -fd_mode 1; in src since 2026-12-29): the static check compares 9 columns by products instead of all rows. BP7 at 10 m, hmmvp: 46 instead of 312 MB, 95 instead of 321 s (16 ranks, machine shared), event times within 1e-4 yr. Several planes still need dense matrices.

## E. Order proposed (replaces section 5)

(2026-12-29: 1 done at 20 and 10 m, 2 done for one plane, see D2.)


1. BP7-FD-A (one plane, whole space, the only published comparison of 3-D FD cycles found): a real cycle benchmark for what we have. Small.
2. The static check through MatMult, so that H-matrices can carry the static part: one large plane at 250 to 500 m. Small.
3. The virtual surface (C): final state against exact statics (Okada) for a given slip, as function of the patch width; then the time dependence. Decides whether surface-breaking dips are possible at all with this method. Alternative: exact half-space kernels, as in 2-D (large).
4. Quasi-2-D comparison with the validated 2-D code for dips of 10 to 60 degrees.
5. Space compression of the dense tables, then splays.

## 1. (2026-12-21) Do the 2-D errors exist in 3-D?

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
5. SCEC: TPV101 done at 100 m; TPV10: section C; TPV14: the branch at the junction.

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
- Cascadia-like 3-D (dip 10 degrees, 250 m, 100 km by 150 km): 240,000 cells per plane with a free surface. The mirror image is for
  vertical strike-slip faults only (it leaves normal traction on the surface, 0.2 percent in slip for TPV14; H10), and the virtual surface adds dense couplings. Not feasible with the present scheme; 1 to 2 km cells at most, which
  needs a larger Dc. (2026-12-28: this holds with the virtual surface; one plane in a whole space at 250 m is 49 GB of lag data plus the static matrix, section B.) A first 3-D step would be a planar thrust in a whole space with exact half-space statics (-fd_hs_static, a few percent
  off for buried faults, 10 percent and more at the trace; step G4).

