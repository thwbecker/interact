# Single in-plane ruptures: rsf_solve's 2-D tables against sem2dpack

Written 2026-12-20 to locate the in-plane fully dynamic error of BP3-FD (fd_plan.md, same date).

- `sem_fsrup.py`: sem2dpack (master branch, no PETSc; the cycle branch builds a PETSc matrix even for
  dynamic runs and overflows at 100 m) input for `bin/fd_dynamic fsrup 1 <0|1> Lf h 0 T 90`: a vertical
  fault of length Lf (default 15 km) from the free surface or in a whole plane, slip weakening, one-sided
  (antisymmetric) model, graded mesh, Kelvin-Voigt row along the fault. Writes the mesh and Par.inp and
  runs it.
- `cmp_fsrup.py`: final slip, potency, rupture times (0.1 m/s) and station series of
  `fd_dynamic fsrup ... -fd_fsrup_out PREFIX` against a sem_fsrup.py run; definitions in its header.

Build of sem2dpack master (in a worktree next to the cycle branch):

    cd ~/progs/src/sem2dpack && git worktree add ../sem2dpack_master master
    cd ../sem2dpack_master/SRC && make F90=gfortran OPT="-O3 -fopenmp" EXEC=$PWD/sem2dsolve

Example (from a scratch directory; walter, 2026-12-20; the results of these runs are in
fd_checks/sem2dpack_rupture):

    sem_fsrup.py ~/progs/src/sem2dpack_master/SRC/sem2dsolve g_half_h200 half 200 30
    fd_dynamic fsrup 1 1 15000 100 0 30 90 -fd_fsrup_out r100                 # full window
    fd_dynamic fsrup 1 1 15000 100 0 30 90 -fd_fsrup_tol 1e-2 -fd_fsrup_out r100_tol2
    cmp_fsrup.py g_half_h200 r100 r100_tol2

Results (30 s, sem2dpack elements 200 m, ngll 5; fd_dynamic 100 m): half plane, full window, potency
ratio 1.004, slip within 0.3 to 0.6 percent on 0.1 to 0.9 Lf; window tolerance 1e-2 before the fix
0.29 (arrival at the surface 29 s instead of 6.4 s), with the reflected window fixed but no tail
0.876, with -fd_tail 1 (now the default) 1.018. Whole plane, full window: 1.014 at 100 m, 1.009 at
50 m. rsf_solve's rupture starts about 0.4 s earlier at every point (nucleation by an overstress of only
0.36 MPa, sensitive to the discretisation); propagation times agree. The graded mesh gives the same
result as a uniform 200 m box (potency to 1e-6).

## Dipping faults and the converged reference (2026-12-21)

- `sem_fsrup_dip.py`: the dipping counterpart of `fd_dynamic fsrup sense 1 Lf h top T dip`, two-sided
  fault (split nodes) on a skewed tensor-product mesh whose lines run parallel to the fault and the
  free surface; thrust or normal, any dip, top at the surface or buried. Its header gives the sense
  convention (side 1 footwall: thrust is negative slip for a fault dipping towards +X; checked from
  the displacements of each side) and the Courant number, min(0.5, 0.5 sin(dip)): sem2dpack's time
  step ignores the skew, and at 30 degrees Courant 0.5 and 0.35 blew up.
- `cmp_fsrup.py --eta0 <top / sin(dip)> semdir prefix ...` compares dipping runs (Flt05 output,
  along-dip distance from the fault top).
- Vertical fault, converged sem2dpack reference (50 m, 5040 s on one core; whole plane 10688 s):
  fd_dynamic half plane at -fd_tol 1e-3 potency 1.0146 / 1.0097 / 1.0056 / 1.0031 at 200 / 100 / 50 /
  25 m, every lag at 50 m 1.0011; at 1e-2 1.013 to 1.016 at every size (why the half-plane default
  became 1e-3). Runs in fd_checks/validation/s2, s2t, s4; results in
  ../../docs/history/fd_2d_validation.md.
