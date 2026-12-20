#!/usr/bin/env python3
"""Graded tensor-product Q4 mesh (mesh2d format of sem2dpack) for BP3-FD at 90 degrees dip with a
two-sided fault (split nodes along the fault plane), i.e. without the antisymmetry reduction of
mk_mesh_bp3_90.py. x = distance down dip (free surface x = 0, left boundary), y = distance across the
fault (fault plane y = 0, both sides modelled), coordinates in m.
Tags: 5 the fault plane seen from below (top edges of the elements with y < 0), 6 the fault plane
seen from above (bottom edges of the elements with y > 0); the whole plane x in [0, Lx] is split,
frictional down to Wf and locked beyond (vlock in the input); 2 right (deep end) and 3 / 7 the two
far sides: Dirichlet in quasi-static, absorbing in dynamic phases; 4 left: free surface.
usage: mk_mesh_bp3_90_2s.py h0_km Lx_km Ly_km growth hmax_km out"""
import sys
import numpy as np

h0, Lx, Ly, g, hmax = map(float, sys.argv[1:6])
out = sys.argv[6]
Wf = 40.0


def graded(start_fine, L):
    """node coordinates from 0 to L: spacing h0 up to start_fine, then growing by g up to hmax"""
    xs = [0.0]
    while xs[-1] < start_fine - 1e-9:
        xs.append(xs[-1] + h0)
    h = h0
    while xs[-1] < L - 1e-9:
        h = min(h*g, hmax)
        xs.append(min(xs[-1] + h, L) if L - xs[-1] - h > 0.3*h else L)
    return np.array(xs)


xs = graded(Wf + 5.0, Lx)
yp = graded(0.0, Ly)
ys = np.concatenate([-yp[::-1], yp[1:]])        # -Ly .. 0 .. Ly
nx = len(xs) - 1
ny = len(ys) - 1
j0 = len(yp) - 1                                 # row index of y = 0
assert abs(ys[j0]) < 1e-12
# node numbering: rows j = 0 .. ny, the row j0 twice (lower copy for the elements below, upper
# copy for those above)
nid = {}
coords = []
for j in range(ny + 1):
    copies = ("lo", "up") if j == j0 else ("",)
    for c in copies:
        for i in range(nx + 1):
            coords.append((xs[i], ys[j]))
            nid[(i, j, c)] = len(coords)
ne = nx*ny
nn = len(coords)


def node(i, j, side):
    """node of row j for an element on the given side of the fault ('lo' below, 'up' above)"""
    if j == j0:
        return nid[(i, j, side)]
    return nid[(i, j, "")]


elems = []
for j in range(ny):
    side = "lo" if j < j0 else "up"
    for i in range(nx):
        elems.append((node(i, j, side), node(i + 1, j, side), node(i + 1, j + 1, side), node(i, j + 1, side)))
eid = lambda i, j: j*nx + i + 1
bnd = {2: [(eid(nx - 1, j), 2) for j in range(ny)],
       3: [(eid(i, ny - 1), 3) for i in range(nx)],
       7: [(eid(i, 0), 1) for i in range(nx)],
       4: [(eid(0, j), 4) for j in range(ny)],
       5: [(eid(i, j0 - 1), 3) for i in range(nx)],
       6: [(eid(i, j0), 1) for i in range(nx)]}
with open(out, "w") as f:
    f.write("NEL NPEL NNOD NBC\n%d 4 %d %d\nNID X Y\n" % (ne, nn, len(bnd)))
    for k, (x, y) in enumerate(coords):
        f.write("%d %.6f %.6f\n" % (k + 1, 1e3*x, 1e3*y))
    f.write("EID NODES TAG\n")
    for k, e in enumerate(elems):
        f.write("%d %d %d %d %d 1\n" % ((k + 1,) + e))
    for t in sorted(bnd):
        f.write("BCTAG NBEL\n%d %d\nBID EID EDGE\n" % (t, len(bnd[t])))
        for k, (el, ed) in enumerate(bnd[t]):
            f.write("%d %d %d\n" % (k + 1, el, ed))
print(f"{out}: {nx} x {ny} = {ne} elements, {nn} nodes ({nx + 1} split along the fault), "
      f"x: {xs[1] - xs[0]:.3f} .. {np.diff(xs).max():.2f} km, y: {yp[1] - yp[0]:.3f} .. {np.diff(yp).max():.2f} km")
