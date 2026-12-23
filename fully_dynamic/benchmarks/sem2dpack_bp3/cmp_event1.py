#!/usr/bin/env python3
"""First event of BP3-FD (90 degrees, or a dip with mk_bp3_dip_2s.py): rsf_solve (series) against sem2dpack (fault output).
Slip increments from the record before onset to (a) the end of the dynamic phase and (b) the first
record with max slip rate below 1e-3 m/s after the onset; profiles against down-dip distance.
usage: cmp_event1.py rsf_run_dir sem_run_dir out.png
  rsf_run_dir: a run_bp3.sh directory (geom.in, fd/ with rsf_series.bin and run.log),
  sem_run_dir: a run_sem_bp3_90.sh directory (Flt05_*)"""
import sys, re
import numpy as np
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "subduction2d"))
from plot_cascadia_cycles import read_series, events
rd, sd, png = sys.argv[1:4]
# rsf_solve
g = np.loadtxt(f"{rd}/geom.in"); xr = np.hypot(g[:, 0], g[:, 1]); wr = 2*g[:, 5]
t, f = read_series(f"{rd}/fd/rsf_series.bin")
vm = f[0].max(axis=1)
ev = events(f"{rd}/fd", t, merge_s=3.15576e7)       # (record before onset, record after arrest, onset)
if not ev:
    sys.exit(f"{rd}/fd: no completed dynamic event yet (no 'rsf_fd: phase' line in run.log); try again later")
k0, k_below, t_on = ev[0]
k_on = k0 + 1
ph = [float(m.group(1)) for m in (re.search(r"rsf_fd: phase 1: t ([0-9.]+) yr.*over ([0-9.]+) s", l) for l in open(f"{rd}/fd/run.log")) if m]
# sem2dpack
hdr = open(f"{sd}/Flt05_sem2d.hdr").read().split("\n"); nx, nd = map(int, hdr[1].split())
xs = np.loadtxt(f"{sd}/Flt05_sem2d.hdr", skiprows=4); xs = np.hypot(xs[:, 0], xs[:, 1]); ws = np.gradient(xs)*(xs <= 40e3 + 1e-6)   # down dip, frictional part
raw = np.fromfile(f"{sd}/Flt05_sem2d.dat", dtype=np.float32); rec = nx + 2; nrec = len(raw)//rec
raw = raw[:nrec*rec].reshape(nrec, rec)[:, 1:nx + 1]; nt = nrec//nd; fs = raw[:nt*nd].reshape(nt, nd, nx)
tab = [l.split() for l in open(f"{sd}/Flt05_time_sem2d.tab")][:nt]
ts = np.array([float(r[2]) for r in tab]); dyn = np.array([r[4] == "T" for r in tab])
vs = np.abs(fs[:, 1, :]).max(axis=1)
s_on = int(np.argmax(vs >= 1e-3)); s0 = s_on - 1
# rsf_solve slip over the same interval as sem2dpack's: from the series record at the time of the last
# sem2dpack record before its onset (sparse, about 0.1 yr before; the interval includes late nucleation
# slip, up to 0.17 m at 12 to 13 km; until 2026-12-20 the rsf_solve slip started just before the phase
# and showed a 6 percent deficit there that is not in the solution)
ka = int(np.argmin(abs(t - (t_on - (ts[s_on] - ts[s0])/3.15576e7))))
r_dyn = f[3][k_below] - f[3][ka]
kd = [i for i in np.where(dyn)[0] if i >= s_on - 1]
s_dynend = kd[0] if kd else s_on
# end of the last dynamic block that starts within an hour of the previous one: sem2dpack can switch to dynamic for
# 0.1 s, back, and again at once (dipping BP3), so the first block alone may hold no rupture
while True:
    while s_dynend + 1 < nt and dyn[s_dynend + 1]:
        s_dynend += 1
    nx_dyn = [i for i in np.where(dyn)[0] if i > s_dynend and ts[i] - ts[s_dynend] < 3600.0]
    if not nx_dyn:
        break
    s_dynend = nx_dyn[0]
s_below = s_on + int(np.argmax(vs[s_on:] < 1e-3))
mean = lambda d, w: float(np.sum(d*w)/np.sum(w))
pk = [float(m.group(1)) for m in (re.search(r"rsf_fd: phase 1: .*peak slip rate ([0-9.]+) m/s", l) for l in open(f"{rd}/fd/run.log")) if m]
print(f"rsf_solve: onset {t_on:.3f} yr; slip until max V < 1e-3: mean {mean(r_dyn, wr):.4f} m "
      f"(record {(t[k_below]-t_on)*3.15576e7:.0f} s after onset); peak V {pk[0] if pk else float('nan'):.2f} m/s (phase 1)")
for lab, k in (("end of dynamic phase", s_dynend), ("max V < 1e-3", s_below)):
    print(f"sem2dpack ({lab}, {ts[k]-ts[s_on]:.1f} s after onset): mean slip {mean(fs[k,0]-fs[s0,0], ws):.4f} m")
print(f"sem2dpack onset {ts[s_on]/3.15576e7:.3f} yr, peak V {vs[s0:s_below+1].max():.2f} m/s")
for xv in (0, 5e3, 10e3, 12.5e3, 15e3, 17.5e3, 20e3):
    i = np.argmin(abs(xr - xv)); j = np.argmin(abs(xs - xv))
    print(f"  {xv/1e3:5.1f} km: rsf_solve {r_dyn[i]:.3f} m   sem2dpack {fs[s_dynend,0,j]-fs[s0,0,j]:.3f} m (dynamic phase), "
          f"{fs[s_below,0,j]-fs[s0,0,j]:.3f} m (until max V < 1e-3)")
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.figure(figsize=(7, 4.5))
plt.plot(xr/1e3, r_dyn, label="rsf_solve FD (until max V < 1e-3 m/s)")
plt.plot(xs/1e3, fs[s_below, 0] - fs[s0, 0], "--", label="sem2dpack (until max V < 1e-3 m/s)")
plt.plot(xs/1e3, fs[s_dynend, 0] - fs[s0, 0], ":", label="sem2dpack, end of dynamic phase")
plt.xlabel("distance down dip [km]"); plt.ylabel("slip in event 1 [m]"); plt.title("BP3-FD, first event: " + os.path.basename(os.path.normpath(rd))); plt.xlim(0, 40)
plt.legend(fontsize=7); plt.tight_layout(); plt.savefig(png, dpi=130)
print("wrote", png)
