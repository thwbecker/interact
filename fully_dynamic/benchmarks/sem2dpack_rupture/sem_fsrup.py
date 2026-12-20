#!/usr/bin/env python3
"""sem2dpack (master branch, no PETSc) input for the single rupture of `fd_dynamic fsrup` at dip 90
degrees: a vertical in-plane (mode II) fault of length Lf from the free surface (half plane) or in
a whole plane, linear slip weakening (mu_s 0.677, mu_d 0.525, d0 0.4 m), sigma 120 MPa, tau0 70
MPa, nucleation 81.6 MPa over the deepest 1.2 km.

One-sided (antisymmetric) model, as for BP3 at 90 degrees (../sem2dpack_bp3/HANDOFF_sem2dpack.md):
x = distance along the fault (down dip from the free surface x = 0), z = distance from the fault
plane z = 0 (bottom boundary, tag 1). The whole fault plane is one DYNFLT boundary; outside
[0, Lf] it is locked (mu_s 1e4), which is the unbroken medium by antisymmetry. Half plane: left
boundary x = 0 free (no condition), right and top absorbing. Whole plane: the box extends to
x < 0, all far sides absorbing.

Mesh (mesh2d format, Q4, written here): element size h near the fault (x from -3 km, or 0 in the
half plane, to Lf + 3 km; z below 3 km), growing by 5 percent per element to 1.5 km, box 150 km
beyond the fault in every direction, so reflections from the absorbing sides return after about
45 s. ngll 5. One row of Kelvin-Voigt elements (eta = kv dt, default 0.1) along the fault, as the
sem2dpack documentation recommends for dynamic faults; kv 0 switches it off.

usage: sem_fsrup.py sem2dsolve rundir half|whole [h_m] [T_s] [Lf_m] [kv]
Output in rundir: Par.inp, mesh.mesh2d, Flt01_sem2d.* (fault output every otd 0.01 s), run.log.
"""
import os
import subprocess
import sys
import numpy as np

sem = sys.argv[1]
d = sys.argv[2]
geo = sys.argv[3]
h = float(sys.argv[4]) if len(sys.argv) > 4 else 200.0
T = float(sys.argv[5]) if len(sys.argv) > 5 else 30.0
Lf = float(sys.argv[6]) if len(sys.argv) > 6 else 15e3
kv = float(sys.argv[7]) if len(sys.argv) > 7 else 0.1
assert geo in ("half", "whole")
G = 1.05
HMAX = 1500.0
FAR = 150e3


def grow(start, end, sgn):
    """node coordinates from start (exclusive) outwards to end, sizes h*G^k capped at HMAX"""
    out = []
    x = start
    hh = h
    while sgn*(end - x) > 1e-6:
        hh = min(hh*G, HMAX)
        if sgn*(end - x) < 1.3*hh:
            x = end
        else:
            x = x + sgn*hh
        out.append(x)
    return out


f0 = 0.0 if geo == "half" else -3e3
f1 = Lf + 3e3
nfine = int(round((f1 - f0)/h))
xs = [f0 + i*(f1 - f0)/nfine for i in range(nfine + 1)]
xs = xs + grow(f1, Lf + FAR, 1)
if geo == "whole":
    xs = list(reversed(grow(f0, -FAR, -1))) + xs
zf = 3e3
nzf = int(round(zf/h))
zs = [i*zf/nzf for i in range(nzf + 1)] + grow(zf, FAR, 1)
xs = np.array(xs)
zs = np.array(zs)
assert np.all(np.diff(xs) > 0) and np.all(np.diff(zs) > 0)
nx, nz = len(xs) - 1, len(zs) - 1
os.makedirs(d, exist_ok=True)
nid = lambda i, j: j*(nx + 1) + i + 1
eid = lambda i, j: j*nx + i + 1
with open(os.path.join(d, "mesh.mesh2d"), "w") as f:
    f.write("NEL NPEL NNOD NBC\n%d 4 %d %d\nNID X Y\n" % (nx*nz, (nx + 1)*(nz + 1), 3 if geo == "half" else 4))
    for j in range(nz + 1):
        for i in range(nx + 1):
            f.write("%d %.4f %.4f\n" % (nid(i, j), xs[i], zs[j]))
    f.write("EID NODES TAG\n")
    for j in range(nz):
        for i in range(nx):
            tag = 2 if (j == 0 and kv > 0.0) else 1
            f.write("%d %d %d %d %d %d\n" % (eid(i, j), nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1), tag))
    bnd = {1: [(eid(i, 0), 1) for i in range(nx)],
           2: [(eid(nx - 1, j), 2) for j in range(nz)],
           3: [(eid(i, nz - 1), 3) for i in range(nx)],
           4: [(eid(0, j), 4) for j in range(nz)]}
    for t in ((1, 2, 3) if geo == "half" else (1, 2, 3, 4)):
        f.write("BCTAG NBEL\n%d %d\nBID EID EDGE\n" % (t, len(bnd[t])))
        for k, (el, ed) in enumerate(bnd[t]):
            f.write("%d %d %d\n" % (k + 1, el, ed))

# friction and stress on the fault plane by radial zones about points on z = 0, i.e. intervals in
# x. The node at x = Lf (and at x = 0 in the whole plane) is locked, as the boundary-element fault
# ends there; the node at the free surface (half plane, x = 0) is free.
if geo == "half":
    mus = f"&DIST_PWCONR num=2, ref=0d0,0d0 /\n  {Lf - 1.0:.1f}\n0.677d0 1d4\n"
else:
    mus = f"&DIST_PWCONR num=2, ref={Lf/2:.1f},0d0 /\n  {Lf/2 - 1.0:.1f}\n0.677d0 1d4\n"
tt = f"&DIST_PWCONR num=2, ref={Lf - 600.0:.1f},0d0 /\n  {600.0 - 1.0:.1f}\n81.6d6 70d6\n"
left = "# tag 4 (x = 0): free surface, no condition\n" if geo == "half" else \
    "&BC_DEF tag = 4, kind = 'ABSORB' /\n"
kvmat = ""
if kv > 0.0:
    kvmat = (f"&MATERIAL tag=2, kind='ELAST','KV' /\n"
             f"&MAT_ELASTIC rho=2670.d0, cp=6000.d0, cs=3464.d0 /\n"
             f"&MAT_KV eta={kv}d0 /\n")
par = f"""# fd_dynamic fsrup counterpart, dip 90, {geo} plane, element {h} m near the fault, ngll 5
&GENERAL iexec=1, ngll=5, fmax=0.5d0, ndof=2, title='fsrup {geo}', verbose='1111', ItInfo=1000 /

&MESH_DEF method = 'MESH2D' /
&MESH_MESH2D file = 'mesh.mesh2d' /

&MATERIAL tag=1, kind='ELAST' /
&MAT_ELASTIC rho=2670.d0, cp=6000.d0, cs=3464.d0 /
{kvmat}
&BC_DEF tag = 1, kind = 'DYNFLT' /
&BC_DYNFLT friction='SWF', Tn=-120.d6, TtH='PWCONR', otd=0.01d0 /
{tt}&BC_DYNFLT_SWF Dc=0.4d0, MuSH='PWCONR', MuD=0.525d0 /
{mus}
&BC_DEF tag = 2, kind = 'ABSORB' /
&BC_DEF tag = 3, kind = 'ABSORB' /
{left}
&TIME TotalTime={T}d0, courant=0.5d0, kind='leapfrog' /

&SNAP_DEF itd=1000000, fields='', ps=F, bin=F /
"""
open(os.path.join(d, "Par.inp"), "w").write(par)
print(f"{d}: {nx} x {nz} = {nx*nz} elements")
with open(os.path.join(d, "run.log"), "w") as lg:
    rc = subprocess.call([os.path.abspath(sem)], cwd=d, stdout=lg, stderr=subprocess.STDOUT)
print(f"{d}: sem2dpack rc {rc}")
sys.exit(rc)
