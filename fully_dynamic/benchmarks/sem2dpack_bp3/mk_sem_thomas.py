#!/usr/bin/env python3
"""Thomas et al. (2014) set-up (run_thomas2014.sh) for sem2dpack, cycle branch: 240 km antiplane fault in a whole space, one-sided
(antisymmetric) model as Par_bp1.inp; writes mesh, fault distributions and Par.inp into a directory.
x = position along the fault (friction 0 to 240 km, locked to the plate beyond), y = distance from it (fault plane y = 0). Graded mesh as
mk_mesh_bp3_90.py: h0 from -5 to 245 km on the fault, growing by 1.15 per element to 20 km; box -L to 240 + L by L.
Boundary tags: 5 fault plane, 2 right, 3 top, 4 left (Dirichlet in quasi-static, absorbing in dynamic phases).
Wy > 0: spacing h0 across the fault to Wy km before it grows (0: grows from the fault on and sends waves back, see mk_bp3_dip_2s.py).
usage: mk_sem_thomas.py outdir h0_km mu_Pa theta0_s tend_yr [L_km 600] [cs 3300] [dc_m 0.008] [Wy_km 0]
(the initial slip rates are those of theta0 with the state length 8 mm whatever dc, as in run_thomas2014.sh with '-dc' among its extra options)"""
import sys, os, math
import numpy as np
out, h0, mu, th0, tend = sys.argv[1], *map(float, sys.argv[2:6])
L = float(sys.argv[6]) if len(sys.argv) > 6 else 600.
cs = float(sys.argv[7]) if len(sys.argv) > 7 else 3300.
dc = float(sys.argv[8]) if len(sys.argv) > 8 else 0.008
Wy = float(sys.argv[9]) if len(sys.argv) > 9 else 0.
os.makedirs(out, exist_ok=True)
def tail(L):                                     # offsets growing from h0 to hmax, ending at L
    x, h = [0.], h0
    while x[-1] < L - 1e-9:
        h = min(h*1.15, 20.); x.append(x[-1] + h if L - x[-1] - h > 0.3*h else L)
    return np.array(x)
n = int(round(250/h0)); mid = -5 + h0*np.arange(n + 1)
assert abs(mid[-1] - 245) < 1e-6 and min(abs(mid - 40)) < 1e-6 and min(abs(mid - 112.5)) < 1e-6, "h0 must divide 2.5 km"
t = tail(L - 5); xs = np.r_[-5 - t[:0:-1], mid, 245 + t[1:]]; m = int(round(Wy/h0)); ys = np.r_[h0*np.arange(m), m*h0 + tail(L - m*h0)]
nx, ny = len(xs) - 1, len(ys) - 1
nid = lambda i, j: j*(nx + 1) + i + 1; eid = lambda i, j: j*nx + i + 1
with open(out + "/mesh.mesh2d", "w") as f:
    f.write("NEL NPEL NNOD NBC\n%d 4 %d 4\nNID X Y\n" % (nx*ny, (nx + 1)*(ny + 1)))
    for j in range(ny + 1):
        for i in range(nx + 1): f.write("%d %.6f %.6f\n" % (nid(i, j), 1e3*xs[i], 1e3*ys[j]))
    f.write("EID NODES TAG\n")
    for j in range(ny):
        for i in range(nx): f.write("%d %d %d %d %d 1\n" % (eid(i, j), nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)))
    bnd = {2: [(eid(nx - 1, j), 2) for j in range(ny)], 3: [(eid(i, ny - 1), 3) for i in range(nx)],
           4: [(eid(0, j), 4) for j in range(ny)], 5: [(eid(i, 0), 1) for i in range(nx)]}
    for k, b in bnd.items():
        f.write("BCTAG NBEL\n%d %d\nBID EID EDGE\n" % (k, len(b)))
        for m, (e, d) in enumerate(b): f.write("%d %d %d\n" % (m + 1, e, d))
# fault: as run_thomas2014.sh; steps over 1 m, the node on a segment boundary belongs to the segment on its left
a, sig = 0.010, 50e6
seg = [(-2e6, 40e3, -0.010, 26.1e6), (40e3, 112.5e3, 0.015, 28.5e6), (112.5e3, 127.5e3, 0.006, 28.2e6), (127.5e3, 200e3, 0.015, 28.8e6), (200e3, 2e6, -0.010, 26.1e6)]
def v0(b, tau): return 2e-6*math.sinh(tau/(a*sig))*math.exp(-(0.6 + b*math.log(1e-6*th0/0.008))/a)
def dist(name, val):
    with open(out + "/" + name, "w") as f:
        for x0, x1, b, tau in seg: f.write("%.3f %.10e\n%.3f %.10e\n" % (x0 + 1, val(b, tau), x1, val(b, tau)))
dist("tau.txt", lambda b, tau: tau); dist("b.txt", lambda b, tau: b); dist("v.txt", v0)
open(out + "/lock.txt", "w").write("-2.0e6 1.0\n-1.0 1.0\n-0.5 0.0\n240000.5 0.0\n240001.0 1.0\n2.0e6 1.0\n")
vpl = 0.05/3.15576e7
d = lambda x: ("%.8e" % x).replace("e", "d")
absb = "".join("&BC_DEF Tag = %d, Kind = 'DIRABS' /\n&BC_DIRNEU v='D',h='D'/\n" % k for k in (2, 3, 4))
open(out + "/Par.inp", "w").write(f"""# Thomas et al. (2014), one-sided antiplane, written by mk_sem_thomas.py {' '.join(sys.argv[2:])}
&GENERAL iexec=1, ngll=5, fmax=0.05d0, ndof=1, title = 'Thomas 2014', verbose='0001', itInfo = 1000 /
&MESH_DEF  Method = 'MESH2D' /
&MESH_MESH2D File= 'mesh.mesh2d'/
&MATERIAL tag=1, kind='ELAST' /
&MAT_ELASTIC rho={d(mu/cs**2)}, cp={d(3**.5*cs)}, cs={d(cs)}/
{absb}&BC_DEF  Tag = 5, Kind = 'DYNFLT'/
&BC_DYNFLT friction='RSF', Tn=-50d6, TtH='LINEAR', VH='LINEAR', vlockH='LINEAR', ot1 = 0d0, otdD=0.2d0, otdS = 1.57788d7 /
&DIST_LINEAR file='tau.txt', dim=1 /
&DIST_LINEAR file='v.txt', dim=1 /
&DIST_LINEAR file='lock.txt', dim=1 /
&BC_DYNFLT_RSF kind=2, Dc={d(dc)}, MuS=0.6d0, a=0.010d0, bH='LINEAR', Vstar=1.0d-6, vplate={d(vpl)},
               theta=0d0, vmaxS2D=3d-3, vmaxD2S=2d-3, NRTol=1.0d-6 /
&DIST_LINEAR file='b.txt', dim=1 /
&TIME kind='adaptive', Courant=0.5d0, TotalTime={d(tend*3.15576e7)}, kind_dyn='leapfrog',
      dt_incf=1.2, dtev_max=3.15576d6, TolLin=1d-6, MaxIterLin=4000, EQNumMax=1000 /
&SNAP_DEF fields='',itd=100000, ps=F, bin=T /
""")
print(f"{out}: {nx} x {ny} = {nx*ny} elements, h0 {h0} km, mu {mu:g} Pa, theta0 {th0:g} s, V0 {[float('%.3g' % v0(b, tau)) for _, _, b, tau in seg]} m/s")
