#!/usr/bin/env python3
"""SEAS BP3-FD (thrust) at a dip below 90 degrees with sem2dpack's cycle branch: two-sided fault on a
skewed tensor-product Q4 mesh, in physical coordinates (X horizontal, Z up, free surface Z = 0).
Writes rundir/bp3_dip.mesh2d and rundir/Par.inp (from Par_bp3_90_2s.inp: same material, friction,
boundary kinds and time stepping; the fault tables are re-expressed in Z).

Geometry: the fault dips towards -X from the origin; node (i, j) is at X = xi_i - eta_j cos(dip),
Z = -eta_j sin(dip): eta is the distance down dip, xi the horizontal offset from the fault plane
(xi = 0, split for all eta; xi < 0 is the hanging wall). Lines of the mesh run parallel to the fault
and to the free surface; elements are parallelograms with angles dip and 180 - dip. Spacing h0 along
eta to 45 km, then growing by g to hmax, to Lx; across the fault the perpendicular spacing starts at
h0 and grows by g to hmax, to Ly on each side (as mk_mesh_bp3_90_2s.py).

Sense: side 1 (tag 5) is the footwall, side 2 (tag 6) the hanging wall; sem2dpack's slip (u2 - u1)
along t = (n_z, -n_x), n the outward normal of side 1, is then along the up-dip direction, so positive
slip, shear traction and plate rate are thrust motion. Derived, not yet confirmed from a run of this
set-up: the convention was checked with the master branch for the mirror image only (sem_fsrup_dip.py,
dip towards +X, side 1 footwall: thrust is negative slip).

The BP3 depth dependence is in down-dip distance xd = -Z / sin(dip); DIST_LINEAR (dim=2, along Z;
its input must be in ascending order, and it extrapolates the end segments, so they are flat).
Tags: 2 deep end, 3 and 7 the far sides (DIRABS), 4 free surface (no condition), 5 / 6 the fault.
One row of Kelvin-Voigt elements on each side of the fault (eta = kv dt, dt the Courant step; the cycle branch applies them
in dynamic phases only) against grid-scale normal-stress noise (sem_fsrup_dip.py).
Tpc > 0: strength follows the normal stress with a delay of Tpc seconds (Prakash-Clifton, BC_DYNFLT_NOR kind 2) instead of
at once. Without it the first event at 60 degrees was lost in three of four runs (h0 0.2 km with kv 0, Courant 0.5 and with
kv 0.2, Courant 0.43; h0 0.4 km with kv 0.2, Courant 0.2): when the rupture reaches the free surface neighbouring nodes
oscillate, open, and the friction solver divides by a sigma = 0. The fourth (h0 0.4 km, kv 0.2, Courant 0.43) survived with
a false start and 8 % less slip. With Tpc 0.02 and 0.1 s (h0 0.4 km) the event is clean. Our own runs have no such delay, so
check that the result does not depend on Tpc.
dts > 0: settings for whole cycles (fd_2d_validation_matrix.md, points 13 and 14): dtScale = dts (0.3; the default quasi-static step of
sem2dpack, 1, leaves grid-scale noise in the creeping part) and opening=.false., which keeps the fault closed in a build with
01-closed-fault.patch. Use Lx = Ly = 1200 km there: 400 km makes the normal stress drift.
Wy > 0: spacing h0 across the fault to Wy km on each side before it grows. With 0 the elements grow from the fault on, reach 1 km at about 5.5 km whatever h0 is, and
waves they cannot carry return to the fault.
across > 0: horizontal element length across the fault is across*h0 instead of h0/sin(dip). At a shallow dip h0/sin(dip) is long (1.15 km at 10 degrees for h0 0.2 km) and
samples the wave field along the fault that coarsely; the shortest height of the element, h0 sin(dip), and so the time step stay about the same down to across 1.
usage: mk_bp3_dip_2s.py rundir dip_deg h0_km tend_yr eqmax [Lx_km Ly_km g hmax_km kv Tpc_s dts Wy_km across]   (400 400 1.15 20 0.2 0 0 0 0)"""
import os
import sys
import numpy as np

d = sys.argv[1]
dip = float(sys.argv[2])
h0 = 1e3*float(sys.argv[3])
tend = float(sys.argv[4])
eqmax = int(sys.argv[5])
Lx = 1e3*float(sys.argv[6]) if len(sys.argv) > 6 else 400e3
Ly = 1e3*float(sys.argv[7]) if len(sys.argv) > 7 else 400e3
g = float(sys.argv[8]) if len(sys.argv) > 8 else 1.15
hmax = 1e3*float(sys.argv[9]) if len(sys.argv) > 9 else 20e3
kv = float(sys.argv[10]) if len(sys.argv) > 10 else 0.2
Tpc = float(sys.argv[11]) if len(sys.argv) > 11 else 0.0
dts = float(sys.argv[12]) if len(sys.argv) > 12 else 0.0
Wy = 1e3*float(sys.argv[13]) if len(sys.argv) > 13 else 0.0
across = float(sys.argv[14]) if len(sys.argv) > 14 else 0.0
here = os.path.dirname(os.path.abspath(__file__))
sd, cd = np.sin(np.radians(dip)), np.cos(np.radians(dip))
Wf = 40e3


def graded(start_fine, L, h00):
    xs = [0.0]
    while xs[-1] < start_fine - 1e-9:
        xs.append(xs[-1] + h00)
    h = h00
    while xs[-1] < L - 1e-9:
        h = min(h*g, hmax)
        xs.append(min(xs[-1] + h, L) if L - xs[-1] - h > 0.3*h else L)
    return np.array(xs)


etas = graded(Wf + 5e3, Lx, h0)
xp = graded(Wy, Ly, across*h0*sd if across > 0.0 else h0)/sd   # perpendicular spacing -> horizontal offsets
xis = np.concatenate([-xp[::-1], xp[1:]])
nx, ne = len(xis) - 1, len(etas) - 1
i0 = len(xp) - 1
os.makedirs(d, exist_ok=True)
nid = {}
coords = []
for j in range(ne + 1):
    for i in range(nx + 1):
        for c in (("hw", "fw") if i == i0 else ("",)):
            coords.append((xis[i] - etas[j]*cd, -etas[j]*sd))
            nid[(i, j, c)] = len(coords)


def node(i, j, side):
    return nid[(i, j, side)] if i == i0 else nid[(i, j, "")]


elems = []
eidx = {}
for j in range(ne):
    for i in range(nx):
        side = "hw" if i < i0 else "fw"
        # (i, j) -> (i, j+1) -> (i+1, j+1) -> (i+1, j): counter-clockwise; edges 1 xi_i, 2 eta_{j+1},
        # 3 xi_{i+1}, 4 eta_j
        elems.append((node(i, j, side), node(i, j + 1, side), node(i + 1, j + 1, side), node(i + 1, j, side),
                      2 if kv > 0.0 and i in (i0 - 1, i0) else 1))
        eidx[(i, j)] = len(elems)
bnd = {2: [(eidx[(i, ne - 1)], 2) for i in range(nx)],
       3: [(eidx[(nx - 1, j)], 3) for j in range(ne)],
       4: [(eidx[(i, 0)], 4) for i in range(nx)],
       5: [(eidx[(i0, j)], 1) for j in range(ne)],          # footwall side of the fault
       6: [(eidx[(i0 - 1, j)], 3) for j in range(ne)],      # hanging-wall side
       7: [(eidx[(0, j)], 1) for j in range(ne)]}
with open(os.path.join(d, "bp3_dip.mesh2d"), "w") as f:
    f.write("NEL NPEL NNOD NBC\n%d 4 %d %d\nNID X Y\n" % (len(elems), len(coords), len(bnd)))
    for k, (x, z) in enumerate(coords):
        f.write("%d %.6f %.6f\n" % (k + 1, x, z))
    f.write("EID NODES TAG\n")
    for k, e in enumerate(elems):
        f.write("%d %d %d %d %d %d\n" % ((k + 1,) + e))
    for t in sorted(bnd):
        f.write("BCTAG NBEL\n%d %d\nBID EID EDGE\n" % (t, len(bnd[t])))
        for k, (el, ed) in enumerate(bnd[t]):
            f.write("%d %d %d\n" % (k + 1, el, ed))


def ztable(pts):
    """[(xd, value)] in down-dip distance -> DIST_LINEAR lines in Z, ascending, flat ends"""
    zz = sorted(((-x*sd, v) for x, v in pts), key=lambda p: p[0])
    zz = [(-1e7, zz[0][1])] + zz + [(1e3, zz[-1][1])]
    return f"&DIST_LINEAR n={len(zz)}, dim=2 /\n" + "".join(f"  {z:.4f}d0  {v}d0\n" for z, v in zz)


par = open(os.path.join(here, "Par_bp3_90_2s.inp")).read()
old_lock = par[par.index("&DIST_LINEAR n=4, dim=1 /\n  0.0d0       0.0d0"):par.index("&BC_DYNFLT_RSF")]
par = par.replace(old_lock, ztable([(0.0, 0.0), (39999.0, 0.0), (39999.5, 1.0)]))
old_a = par[par.index("&DIST_LINEAR n=4, dim=1 /\n  0.0d0     0.010d0"):par.index("&TIME")]
par = par.replace(old_a, ztable([(0.0, 0.010), (15000.0, 0.010), (18000.0, 0.025), (40000.0, 0.025)]) + "\n")
par = par.replace("# SEAS BP3-FD, dip 90 degrees, thrust; two-sided model",
                  f"# SEAS BP3-FD, dip {dip:g} degrees, thrust (mk_bp3_dip_2s.py); two-sided model")
if kv > 0.0:
    elast = "&MAT_ELASTIC rho=2670.d0, cp=5999.8d0, cs=3464.d0/\n"
    assert par.count(elast) == 1
    par = par.replace(elast, elast + f"&MATERIAL tag=2, kind='ELAST','KV' /\n{elast}&MAT_KV eta={kv}d0 /\n")
if Tpc > 0.0:
    assert par.count("&TIME") == 1
    par = par.replace("&TIME", f"&BC_DYNFLT_NOR kind=2, T={Tpc}d0 /\n\n&TIME")
if dts > 0.0:
    assert par.count("&BC_DYNFLT friction=") == 1 and par.count("&BC_DYNFLT_RSF kind=2, Dc=") == 1
    par = par.replace("&BC_DYNFLT friction=", "&BC_DYNFLT opening=.false., friction=")
    par = par.replace("&BC_DYNFLT_RSF kind=2, Dc=", f"&BC_DYNFLT_RSF kind=2, dtScale={dts}d0, Dc=")
ttot = f"{tend*3.15576e7:.6e}".replace("e", "d")
par = par.replace("MESHFILE", "bp3_dip.mesh2d").replace("TTOTAL", ttot).replace("EQMAX", str(eqmax))
par = par.replace("Courant=0.5d0", f"Courant={min(0.5, 0.5*sd):.3f}d0")   # skewed elements (sem_fsrup_dip.py)
par = par.replace("verbose='1111'", "verbose='0001'").replace("itInfo = 2000", "itInfo = 1000")
open(os.path.join(d, "Par.inp"), "w").write(par)
print(f"{d}: {nx} x {ne} = {nx*ne} elements, {len(coords)} nodes; dip {dip:g}, h0 {h0:g} m")
