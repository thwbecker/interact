#!/usr/bin/env python3
"""Graded tensor-product Q4 mesh (mesh2d format of sem2dpack) for BP3-FD at 90 degrees dip,
one-sided (antisymmetric mode II): x = distance down dip (free surface at x = 0, left boundary), coordinates written in m,
y = distance from the fault (fault plane y = 0, bottom boundary). Tags: 5 fault (x < Wf), 1 the rest
of the fault plane (u_x = 0, sigma_yy = 0 by antisymmetry), 2 right (deep) and 3 top (far): Dirichlet
in quasi-static, absorbing in dynamic phases; 4 left: free surface (no condition).
usage: mk_mesh_bp3_90.py h0_km Lx_km Ly_km growth hmax_km out"""
import sys
import numpy as np
h0, Lx, Ly, g, hmax = map(float, sys.argv[1:6])
out = sys.argv[6]
Wf = 40.0
def graded(start_fine, L):
    # fine spacing h0 up to start_fine, then geometric growth up to hmax, then hmax, ending at L
    xs = [0.0]
    while xs[-1] < start_fine - 1e-9:
        xs.append(xs[-1] + h0)
    h = h0
    while xs[-1] < L - 1e-9:
        h = min(h*g, hmax)
        xs.append(min(xs[-1] + h, L) if L - xs[-1] - h > 0.3*h else L)
    return np.array(xs)
xs = graded(Wf + 5.0, Lx)
ys = graded(0.0, Ly)
assert np.any(np.abs(xs - Wf) < 1e-9), "Wf must be a node line"
nx, ny = len(xs) - 1, len(ys) - 1
nn = (nx + 1)*(ny + 1)
ne = nx*ny
nid = lambda i, j: j*(nx + 1) + i + 1
with open(out, "w") as f:
    f.write("NEL NPEL NNOD NBC\n%d 4 %d 4\nNID X Y\n" % (ne, nn))
    for j in range(ny + 1):
        for i in range(nx + 1):
            f.write("%d %.6f %.6f\n" % (nid(i, j), 1e3*xs[i], 1e3*ys[j]))
    f.write("EID NODES TAG\n")
    e = 0
    for j in range(ny):
        for i in range(nx):
            e += 1
            f.write("%d %d %d %d %d 1\n" % (e, nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)))
    eid = lambda i, j: j*nx + i + 1
    # the whole fault plane is one fault boundary (tag 5); beyond Wf it is locked in the input
    # (vlock), i.e. zero slip relative to the plate (creep at Vp in the back-slip frame).
    # Tag 1 is kept as an empty boundary so that the tag numbering stays as before.
    bnd = {1: [],
           5: [(eid(i, 0), 1) for i in range(nx)],
           2: [(eid(nx - 1, j), 2) for j in range(ny)],
           3: [(eid(i, ny - 1), 3) for i in range(nx)],
           4: [(eid(0, j), 4) for j in range(ny)]}
    for t in (2, 3, 4, 5):
        f.write("BCTAG NBEL\n%d %d\nBID EID EDGE\n" % (t, len(bnd[t])))
        for k, (el, ed) in enumerate(bnd[t]):
            f.write("%d %d %d\n" % (k + 1, el, ed))
print(f"{out}: {nx} x {ny} = {ne} elements, x: {xs[1]-xs[0]:.3f} .. {np.diff(xs).max():.2f} km, "
      f"y: {ys[1]-ys[0]:.3f} .. {np.diff(ys).max():.2f} km, fault elements {len(bnd[5])}")
