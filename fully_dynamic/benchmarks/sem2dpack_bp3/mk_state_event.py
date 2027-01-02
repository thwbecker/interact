#!/usr/bin/env python3
"""One event of a BP3 cycle run of rsf_solve on its own, from the state just before it, for rsf_solve and sem2dpack: tests an event other than the first without sem2dpack's
interseismic normal-stress roughness (history/fd_2d_validation.md). Takes the series record at which max V first exceeds 10^lv before the onset at t_on (from -rsf_series_vdense, default 1e-6 m/s),
writes shear stress, normal stress and slip rate of all cells
  outdir/geom.in, rsf_ab.in, rsf_ic.in, rsf_sigma.in, rsf_vpl.in    rsf_solve input (-rsf_ic_file, -rsf_sigma_file)
  outdir/sem_h<h0>_T<Tpc>/bp3_dip.mesh2d, tau.txt, sig.txt, v.txt, Par.inp    sem2dpack input (mesh and parameters by mk_bp3_dip_2s.py); its state follows from tau, sigma and V
The medium starts at rest in both. usage: mk_state_event.py bp3_run_dir(with fd/rsf_series.bin) t_on_yr lv outdir dip_deg "h0_km:Tpc_s ..." [kv 0.2] [minutes 40]"""
import sys, os, shutil, subprocess, re
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "subduction2d"))
from plot_cascadia_cycles import read_series
rd, ton, lv, out, dip, sems = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4], float(sys.argv[5]), sys.argv[6].split()
kv = sys.argv[7] if len(sys.argv) > 7 else "0.2"
tmin = float(sys.argv[8]) if len(sys.argv) > 8 else 40.
os.makedirs(out, exist_ok=True)
t, f = read_series(rd + "/fd/rsf_series.bin")           # log10|v|, tau, log10 theta, slip, sigma
vm = f[0].max(1)
j = np.searchsorted(t, ton)
while j > 0 and vm[j - 1] > lv:
    j -= 1
assert 0 < ton - t[j] < 0.1, "no record of the acceleration before t_on"
v, tau, sig = 10.0**f[0][j], 1e6*f[1][j], 1e6*np.abs(f[4][j])
g = np.loadtxt(rd + "/geom.in")
x = np.hypot(g[:, 0], g[:, 1])
print("%s: record %d, %.6g s before %.6f yr, max V %.3e m/s, sigma %.2f to %.2f MPa" % (out, j, (ton - t[j])*3.15576e7, ton, v.max(), sig.min()/1e6, sig.max()/1e6))
for n in ("geom.in", "rsf_ab.in", "rsf_vpl.in", "stations.in", "stations.idx"):
    shutil.copy(rd + "/" + n, out)
np.savetxt(out + "/rsf_ic.in", np.c_[tau, v], fmt="%.10e")
np.savetxt(out + "/rsf_sigma.in", sig, fmt="%.10e")
sd = np.sin(np.radians(dip))
def dist(fn, y, log=False):                              # cell values -> Z ascending, straight to the surface, flat below
    u = np.log10(y) if log else y
    x0 = np.r_[0., x, x[-1] + 0.5*(x[1] - x[0])]
    u0 = np.r_[u[0] - (u[1] - u[0])*x[0]/(x[1] - x[0]), u, u[-1]]
    if log:                                              # finer, sem2dpack interpolates V linearly
        xf = np.linspace(0, x0[-1], 8*len(x0)); u0 = 10.0**np.interp(xf, x0, u0); x0 = xf
    z = np.r_[-1e7, -x0[::-1]*sd, 1e3]; w = np.r_[u0[-1], u0[::-1], u0[0]]
    with open(fn, "w") as o:
        o.write("".join("%.6f %.10e\n" % p for p in zip(z, w)))
for s in sems:
    h0, T = s.split(":")
    d = out + "/sem_h%s_T%s" % (h0, T)
    subprocess.check_call([sys.executable, here + "/mk_bp3_dip_2s.py", d, "%g" % dip, h0, "%g" % (tmin*60/3.15576e7), "1", "400", "400", "1.15", "20", kv, T])
    dist(d + "/tau.txt", tau); dist(d + "/sig.txt", -sig); dist(d + "/v.txt", v, True)
    p = open(d + "/Par.inp").read()
    a = "Tn=-50d6, Tt=26.546122d6, V=1.0d-9, vlockH='LINEAR',"
    assert p.count(a) == 1
    p = p.replace(a, "TnH='LINEAR', TtH='LINEAR', VH='LINEAR', vlockH='LINEAR',")
    i = p.index("&DIST_LINEAR", p.index("vlockH='LINEAR'"))
    p = p[:i] + "".join("&DIST_LINEAR file='%s', dim=2 /\n" % n for n in ("sig.txt", "tau.txt", "v.txt")) + p[i:]
    open(d + "/Par.inp", "w").write(p)
