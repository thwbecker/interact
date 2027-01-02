#!/usr/bin/env python3
"""sem2dpack (master branch, no PETSc) input for the dipping single rupture of
`fd_dynamic fsrup sense 1 Lf h top T dip`: a planar in-plane fault of length Lf down dip, dip angle
dip, top at depth top (0: it breaks the free surface), in a half plane; linear slip weakening
(mu_s 0.677, mu_d 0.525, d0 0.4 m), sigma 120 MPa, tau0 70 MPa, nucleation 81.6 MPa over the deepest
1.2 km along dip, Coulomb friction with the current normal stress (sem2dpack's default, as fsrup's
normal-stress coupling). Two-sided fault (split nodes), no symmetry reduction: the independent check
of rsf_solve's non-vertical half-plane tables (history/fd_2d_validation_plan.md, step 4).

Mesh (mesh2d format, Q4, written here): a skewed tensor-product mesh whose lines run parallel to the
fault and to the free surface. Node (i, j) is at X = xi_i + eta_j cos(dip), Z = -eta_j sin(dip): eta
is the distance down dip along the fault direction, xi the horizontal offset from the fault plane
(xi = 0, split for all eta). Elements are parallelograms with angles dip and 180 - dip. Spacing h
along eta to eta_top + Lf + 3 km and along xi for |xi| < 3 km / sin(dip), then growing by 5 percent
per element to 1.5 km; the far sides are FAR (default 100 km, perpendicular distance) from the fault and its
ends, so P waves reflected there return after FAR/3 s (33 s; use a larger FAR for longer T). ngll 5. Courant number min(0.5, 0.5 sin(dip)), below 30
degrees 0.25 sin(dip) (at 0.5 sin(dip): 15 degrees unstable after 2 s, 20 degrees after 5 s):
sem2dpack's time step ignores the skew (30 degrees at 0.5 and 0.35: unstable; 0.25: stable). One row of Kelvin-Voigt elements on each
side of the fault (eta = kv dt). kv default 0.2, not the 0.1 of sem_fsrup.py: on a dipping fault the
normal stress changes, and at 60 degrees kv 0 / 0.05 / 0.1 left grid-scale normal-stress noise (up to
+-60 / 40 / 17 MPa) that changed the slip by 60 / 12 / 1 percent; 0.2 and 0.3 agree to 1e-4 (2026-12-21).

Sense: the fault dips towards +x; the elements with xi > 0 are the hanging wall. Tags: 5 the fault
seen from the footwall (side 1), 6 from the hanging wall (side 2). sem2dpack's slip is
(u2 - u1) along t = (n_z, -n_x) with n the outward normal of side 1 (into the hanging wall), i.e. t is
the down-dip direction and positive slip is normal faulting; a thrust has negative slip and negative
initial shear traction. Normal traction Tn -120 MPa (compression negative).

Output in rundir: Par.inp, mesh.mesh2d, Flt05_sem2d.* (fault output every otd 0.01 s), run.log.
usage: sem_fsrup_dip.py sem2dsolve rundir thrust|normal dip_deg [h_m] [T_s] [Lf_m] [top_m] [kv] [FAR_km] [second_m] [nuc_m] [across] [courant] [dip2] [active] [kv2]
across: element length along xi in units of h (1; at shallow dips the elements are only h sin(dip) high); courant:
overrides the default.
dip2: dip of the second fault if different (steeper), a splay in the hanging wall that starts second_m from the main fault at the surface and must not reach it
(fd_dynamic -fd_fsrup_dip2). The mesh lines run parallel to the main fault on its footwall side, to the second fault on its hanging-wall side, interpolated between; below the
bottom of the main fault its (locked) line continues with dip2.
active: both (default), main or second: the other fault is locked, to test the mesh with one fault only.
kv2: Kelvin-Voigt factor of the rows along the second fault (kv). eta is a multiple of the global time step, which the narrow elements between two non-parallel faults
reduce, so the second fault needs a larger factor: with 0.2 its normal stress had 4.7 MPa rms of node-to-node noise during nucleation (0.08 on the mesh of one fault) at 200 and
100 m alike, and it slipped 3 percent more (2026-12-24). Take kv times the ratio of the time steps of the one-fault mesh and this one.
second_m: a second, parallel fault with the same stresses and nucleation, that far (horizontally, a multiple
of h) into the hanging wall, tags 7 and 8, output Flt07_* (fd_dynamic fsrup -fd_fsrup_second). nuc_m: nucleation
zone along dip (1200; -fd_fsrup_nuc).
"""
import os
import subprocess
import sys
import numpy as np

sem = sys.argv[1]
d = sys.argv[2]
sense = sys.argv[3]
dip = float(sys.argv[4])
h = float(sys.argv[5]) if len(sys.argv) > 5 else 200.0
T = float(sys.argv[6]) if len(sys.argv) > 6 else 30.0
Lf = float(sys.argv[7]) if len(sys.argv) > 7 else 15e3
top = float(sys.argv[8]) if len(sys.argv) > 8 else 0.0
kv = float(sys.argv[9]) if len(sys.argv) > 9 else 0.2
second = float(sys.argv[11]) if len(sys.argv) > 11 else 0.0
nuc = float(sys.argv[12]) if len(sys.argv) > 12 else 1200.0
dip2 = float(sys.argv[15]) if len(sys.argv) > 15 else dip
active = sys.argv[16] if len(sys.argv) > 16 else "both"
assert active in ("both", "main", "second")
kv2 = float(sys.argv[17]) if len(sys.argv) > 17 else kv
assert sense in ("thrust", "normal")
G = 1.05
HMAX = 1500.0
FAR = 1e3*float(sys.argv[10]) if len(sys.argv) > 10 else 100e3
sd, cd = np.sin(np.radians(dip)), np.cos(np.radians(dip))
# sem2dpack's time step does not account for the skew of the elements: at 30 degrees Courant 0.5 and
# 0.35 blew up within 0.2 s, 0.25 was stable (2026-12-21); at 60 degrees 0.5 was stable
courant = float(sys.argv[14]) if len(sys.argv) > 14 else (min(0.5, 0.5*sd) if dip >= 30.0 else 0.25*sd)
across = float(sys.argv[13]) if len(sys.argv) > 13 else 1.0
etat = top/sd                        # down-dip distance of the fault top from the surface
etab = etat + Lf                     # of its bottom


def grow(start, end, hh):
    """coordinates from start (exclusive) to end, sizes growing from hh by G, capped at HMAX"""
    out = []
    x = start
    sgn = 1.0 if end > start else -1.0
    while sgn*(end - x) > 1e-6:
        hh = min(hh*G, HMAX)
        x = end if sgn*(end - x) < 1.3*hh else x + sgn*hh
        out.append(x)
    return out


ef = etab + 3e3
nef = int(round(ef/h))
etas = [i*ef/nef for i in range(nef + 1)]
etas = np.array(etas + grow(ef, etab + FAR/sd, ef/nef))
xf = 3e3/sd
nxf = int(round(xf/(h*across)))
xp = [i*xf/nxf for i in range(nxf + 1)]
xp = np.array(xp + grow(xf, FAR/sd, xf/nxf))
ns = int(round(second/(xf/nxf)))                    # columns between the faults (0: one fault)
second = ns*xf/nxf
xis = np.concatenate([-xp[::-1], np.arange(1, ns + 1)*xf/nxf, second + xp[1:]])
assert np.all(np.diff(etas) > 0) and np.all(np.diff(xis) > 0)
nx, ne = len(xis) - 1, len(etas) - 1
i0 = len(xp) - 1                     # column of xi = 0
splits = (i0, i0 + ns) if ns else (i0,)
cot2 = 1.0/np.tan(np.radians(dip2))
zmain = etab*sd                                     # depth where the line of the main fault turns to dip2


def xnode(i, j):
    """X of node (i, j)"""
    if dip2 == dip:
        return xis[i] + etas[j]*cd
    z = etas[j]*sd
    x1 = min(z, zmain)*cd/sd + max(z - zmain, 0.0)*cot2
    x2 = second + z*cot2
    assert x2 - x1 > 0.05*second, "the second fault gets too close to the first"
    return x1 + xis[i] if i <= i0 else (x2 + xis[i] - second if i >= i0 + ns else x1 + (x2 - x1)*(i - i0)/ns)


os.makedirs(d, exist_ok=True)
# nodes: column i0 twice (footwall copy 'fw' for the elements with xi < 0, hanging wall 'hw')
nid = {}
coords = []
for j in range(ne + 1):
    for i in range(nx + 1):
        for c in (("fw", "hw") if i in splits else ("",)):
            coords.append((xnode(i, j), -etas[j]*sd))
            nid[(i, j, c)] = len(coords)


def node(i, j, col):
    """node (i, j) of an element of column col: on a split line the copy of the element's side"""
    return nid[(i, j, "fw" if col < i else "hw")] if i in splits else nid[(i, j, "")]


elems = []
eidx = {}
for j in range(ne):
    for i in range(nx):
        tag = 2 if (kv > 0.0 and any(i in (q - 1, q) for q in splits)) else 1
        if tag == 2 and kv2 != kv and i in (i0 + ns - 1, i0 + ns):
            tag = 3
        # (i, j) -> (i, j+1) -> (i+1, j+1) -> (i+1, j) is counter-clockwise (eta points down-dip)
        elems.append((node(i, j, i), node(i, j + 1, i), node(i + 1, j + 1, i), node(i + 1, j, i), tag))
        eidx[(i, j)] = len(elems)
# edges in the node order above: 1 (i,j)-(i,j+1) xi = xi_i side, 2 (i,j+1)-(i+1,j+1) eta_{j+1},
# 3 (i+1,j+1)-(i+1,j) xi_{i+1} side, 4 (i+1,j)-(i,j) eta_j (top)
bnd = {1: [(eidx[(0, j)], 1) for j in range(ne)],                 # far footwall side
       2: [(eidx[(i, ne - 1)], 2) for i in range(nx)],            # deep side
       3: [(eidx[(nx - 1, j)], 3) for j in range(ne)],            # far hanging-wall side
       4: [(eidx[(i, 0)], 4) for i in range(nx)],                 # free surface (no condition)
       5: [(eidx[(i0 - 1, j)], 3) for j in range(ne)],            # fault, footwall side
       6: [(eidx[(i0, j)], 1) for j in range(ne)]}                # fault, hanging-wall side
if ns:
    bnd[7] = [(eidx[(i0 + ns - 1, j)], 3) for j in range(ne)]
    bnd[8] = [(eidx[(i0 + ns, j)], 1) for j in range(ne)]
with open(os.path.join(d, "mesh.mesh2d"), "w") as f:
    f.write("NEL NPEL NNOD NBC\n%d 4 %d %d\nNID X Y\n" % (len(elems), len(coords), len(bnd)))
    for k, (x, z) in enumerate(coords):
        f.write("%d %.4f %.4f\n" % (k + 1, x, z))
    f.write("EID NODES TAG\n")
    for k, e in enumerate(elems):
        f.write("%d %d %d %d %d %d\n" % ((k + 1,) + e))
    for t in sorted(bnd):
        f.write("BCTAG NBEL\n%d %d\nBID EID EDGE\n" % (t, len(bnd[t])))
        for k, (el, ed) in enumerate(bnd[t]):
            f.write("%d %d %d\n" % (k + 1, el, ed))

# friction and stress by radial zones about points on the fault. The fault ends are locked (as the
# boundary-element fault ends there), except a top at the free surface, which is free.
sg = -1.0 if sense == "thrust" else 1.0


def fault_bc(t1, t2, x0, dp, on):
    """the DYNFLT block of a fault whose plane passes through (x0, 0)"""
    pt = lambda eta: (x0 + eta*np.cos(np.radians(dp)), -eta*np.sin(np.radians(dp)))
    if top <= 0.0:
        mus = f"&DIST_PWCONR num=2, ref={x0:.3f}d0,0d0 /\n  {Lf - 1.0:.1f}\n0.677d0 1d4\n"
    else:
        c = pt(etat + Lf/2)
        mus = f"&DIST_PWCONR num=2, ref={c[0]:.3f}d0,{c[1]:.3f}d0 /\n  {Lf/2 - 1.0:.1f}\n0.677d0 1d4\n"
    c = pt(etab - nuc/2)
    tt = f"&DIST_PWCONR num=2, ref={c[0]:.3f}d0,{c[1]:.3f}d0 /\n  {nuc/2 - 1.0:.1f}\n{sg*81.6:.1f}d6 {sg*70:.1f}d6\n"
    if not on:
        return (f"&BC_DEF tags = {t1}, {t2}, kind = 'DYNFLT' /\n"
                f"&BC_DYNFLT friction='SWF', Tn=-120.d6, Tt={sg*70:.1f}d6, otd=0.01d0 /\n"
                f"&BC_DYNFLT_SWF Dc=0.4d0, MuS=1d4, MuD=0.525d0 /\n")
    return (f"&BC_DEF tags = {t1}, {t2}, kind = 'DYNFLT' /\n"
            f"&BC_DYNFLT friction='SWF', Tn=-120.d6, TtH='PWCONR', otd=0.01d0 /\n"
            f"{tt}&BC_DYNFLT_SWF Dc=0.4d0, MuSH='PWCONR', MuD=0.525d0 /\n{mus}")


kvmat = ""
if kv > 0.0:
    kvmat = (f"&MATERIAL tag=2, kind='ELAST','KV' /\n"
             f"&MAT_ELASTIC rho=2670.d0, cp=6000.d0, cs=3464.d0 /\n"
             f"&MAT_KV eta={kv}d0 /\n")
    if kv2 != kv:
        kvmat += kvmat.replace("tag=2", "tag=3").replace(f"eta={kv}d0", f"eta={kv2}d0")
par = f"""# fd_dynamic fsrup counterpart: {sense}, dip {dip}, top {top} m, Lf {Lf} m, half plane, two-sided,
# skewed mesh, element {h} m near the fault, ngll 5 (sem_fsrup_dip.py)
&GENERAL iexec=1, ngll=5, fmax=0.5d0, ndof=2, title='fsrup dip {dip}', verbose='1111', ItInfo=1000 /

&MESH_DEF method = 'MESH2D' /
&MESH_MESH2D file = 'mesh.mesh2d' /

&MATERIAL tag=1, kind='ELAST' /
&MAT_ELASTIC rho=2670.d0, cp=6000.d0, cs=3464.d0 /
{kvmat}
{fault_bc(5, 6, 0.0, dip, active != 'second')}{fault_bc(7, 8, second, dip2, active != 'main') if ns else ''}
&BC_DEF tag = 1, kind = 'ABSORB' /
&BC_DEF tag = 2, kind = 'ABSORB' /
&BC_DEF tag = 3, kind = 'ABSORB' /
# tag 4: free surface (no condition)

&TIME TotalTime={T}d0, courant={courant:.3f}d0, kind='leapfrog' /

&SNAP_DEF itd=1000000, fields='', ps=F, bin=F /
"""
open(os.path.join(d, "Par.inp"), "w").write(par)
print(f"{d}: {nx} x {ne} = {nx*ne} elements; fault top at eta {etat:.1f} m, bottom {etab:.1f} m")
with open(os.path.join(d, "run.log"), "w") as lg:
    rc = subprocess.call([os.path.abspath(sem)], cwd=d, stdout=lg, stderr=subprocess.STDOUT)
print(f"{d}: sem2dpack rc {rc}")
sys.exit(rc)
