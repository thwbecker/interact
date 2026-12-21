#!/usr/bin/env python3
"""Afterslip after the first event of BP3-FD 90 degrees: rsf_solve (series) against sem2dpack (fault output).
Both at the same times after each code's own onset (rsf_solve: rsf_events.dat; sem2dpack: first record with max |V| >= 1e-3 m/s); slip counted
from the last record before onset on each side (the sem2dpack record before onset is about 0.1 yr earlier;
the rsf_solve slip is taken from the record nearest that same time before its own onset, as cmp_event1.py).
Prints, per time after onset: max slip rate and its depth, and slip at 15 to 25 km down dip.
usage: cmp_afterslip.py rsf_run_dir sem_run_dir [out.png]"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "subduction2d"))
from plot_cascadia_cycles import read_series
YR = 3.15576e7
rd, sd = sys.argv[1:3]
png = sys.argv[3] if len(sys.argv) > 3 else None
# rsf_solve: t [yr], fields log10|v|, tau, log10 theta, slip, sigma
g = np.loadtxt(f"{rd}/geom.in"); xr = np.hypot(g[:, 0], g[:, 1])
t, f = read_series(f"{rd}/fd/rsf_series.bin")
vr = 10.0**f[0].astype(float); sr = f[3].astype(float)
# the series has no records inside a dynamic phase: onset from rsf_events.dat (first onset line)
t_on_r = [float(l.split()[1]) for l in open(f"{rd}/fd/rsf_events.dat") if not l.startswith("#") and l.split()[2] == "1"][0]
# sem2dpack: fields slip, slip rate, ...
hdr = open(f"{sd}/Flt05_sem2d.hdr").read().split("\n"); nx, nd = map(int, hdr[1].split())
xs = np.loadtxt(f"{sd}/Flt05_sem2d.hdr", skiprows=4)[:, 0]
raw = np.fromfile(f"{sd}/Flt05_sem2d.dat", dtype=np.float32); rec = nx + 2; nrec = len(raw)//rec
raw = raw[:nrec*rec].reshape(nrec, rec)[:, 1:nx + 1]; nt = nrec//nd; fs = raw[:nt*nd].reshape(nt, nd, nx).astype(float)
tab = [l.split() for l in open(f"{sd}/Flt05_time_sem2d.tab")][:nt]
ts = np.array([float(r[2]) for r in tab])
vs = np.abs(fs[:, 1, :])
ks_on = int(np.argmax(vs.max(axis=1) >= 1e-3)); ks0 = ks_on - 1
tr_on = t_on_r*YR; ts_on = ts[ks_on]
kr0 = int(np.argmin(abs(t*YR - (tr_on - (ts_on - ts[ks0])))))
print(f"onset: rsf_solve {tr_on/YR:.4f} yr, sem2dpack {ts_on/YR:.4f} yr; slip from {(tr_on - t[kr0]*YR)/YR:.3f} / "
      f"{(ts_on - ts[ks0])/YR:.3f} yr before onset")
depths = (15e3, 17.5e3, 20e3, 22.5e3, 25e3)
ir = [int(np.argmin(abs(xr - x))) for x in depths]; js = [int(np.argmin(abs(xs - x))) for x in depths]
print("time after onset | code | record dt | max V [m/s] at depth | slip at " + " / ".join(f"{x/1e3:g}" for x in depths) + " km [m]")
for dt in (60, 600, 1667, 3600, 6*3600, 86400, 10*86400, 36*86400, 0.25*YR, 0.5*YR, 1*YR, 3*YR, 10*YR):
    k = int(np.argmin(abs(t*YR - (tr_on + dt)))); j = int(np.argmin(abs(ts - (ts_on + dt))))
    for lab, tt, v, s, s0, x, idx in (("rsf", t[k]*YR - tr_on, vr[k], sr[k], sr[kr0], xr, ir),
                                       ("sem", ts[j] - ts_on, vs[j], fs[j, 0], fs[ks0, 0], xs, js)):
        im = int(np.argmax(v))
        print(f"{dt:11.0f} s | {lab} | {tt:11.0f} s | {v[im]:9.2e} at {x[im]/1e3:5.1f} km | "
              + " / ".join(f"{s[i]-s0[i]:.3f}" for i in idx))
if png:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    m = t*YR > tr_on - 10
    ax[0].loglog(np.maximum(t[m]*YR - tr_on, 1e-2), vr[m].max(axis=1), label="rsf_solve")
    m2 = ts > ts_on - 10
    ax[0].loglog(np.maximum(ts[m2] - ts_on, 1e-2), vs[m2].max(axis=1), "--", label="sem2dpack")
    ax[0].set_xlabel("time after onset [s]"); ax[0].set_ylabel("max slip rate [m/s]"); ax[0].legend()
    for i, (a, b) in enumerate(zip(ir, js)):
        ax[1].semilogx(np.maximum(t[m]*YR - tr_on, 1e-2), sr[m, a] - sr[kr0, a], color=f"C{i}", label=f"{depths[i]/1e3:g} km")
        ax[1].semilogx(np.maximum(ts[m2] - ts_on, 1e-2), fs[m2, 0, b] - fs[ks0, 0, b], "--", color=f"C{i}")
    ax[1].set_xlabel("time after onset [s]"); ax[1].set_ylabel("slip since before onset [m] (dashed: sem2dpack)")
    ax[1].legend(fontsize=7)
    for a in ax:
        a.set_xlim(1e-1, 10*YR)
    plt.tight_layout(); plt.savefig(png, dpi=130); print("wrote", png)
