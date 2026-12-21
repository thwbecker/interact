#!/usr/bin/env python3
"""BP3-FD 90 degrees, first event: where along dip do rsf_solve and sem2dpack differ, and is the
difference already in the state before the event or does it arise in the dynamic phase?
(a) shear stress, normal stress and log10 theta against down-dip distance at fixed times before
    each code's own onset (5, 1 and 0.1 yr; the record nearest to that time on each side);
(b) slip of the event against depth, over the same interval on both sides: from the last sem2dpack
    fault record before its onset (these records are sparse, about 0.1 yr apart, so the interval
    includes late nucleation slip; rsf_solve: the series record at the same time before its own
    onset) to the first record with max V < 1e-3 m/s. Before 2026-12-20 cmp_event1.py took the
    rsf_solve slip from just before the phase, which left out up to 0.17 m of nucleation slip at
    12 to 13 km and showed a 6 percent deficit there that is not in the solution;
(c) peak slip rate and rupture time (first V >= 0.1 m/s) at the FD stations (rsf_solve
    fd_phase_1_st*.dat against the nearest sem2dpack fault node). Rupture times are given relative
    to the earliest station on each side, since the two onset definitions differ (rsf_solve: start
    of the phase, max V > -fd_vsw; sem2dpack: first fault record with max V >= 1e-3 m/s).
usage: cmp_onset.py rsf_run_dir sem_run_dir out.png
  rsf_run_dir: run_bp3.sh directory (geom.in, stations.in, fd/rsf_series.bin, fd/fd_phase_1_st*.dat);
  sem_run_dir: run_sem_bp3_90.sh directory (Flt05_*: Slip, Slip_Rate, Shear_Stress, Normal_Stress,
  Friction, Theta, Phi; Flt05_init_sem2d.tab).
Definitions: rsf_solve series fields log10|v| [m/s], tau [MPa], log10 theta [s], slip [m], sigma [MPa]
(totals);
sem2dpack writes stress changes, the initial values (columns 1 and 2 of Flt05_init_sem2d.tab) are
added; magnitudes are compared (|tau|, |sigma|). theta in s on both sides (aging law)."""
import sys, os, glob
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "subduction2d"))
from plot_cascadia_cycles import read_series, events

rd, sd, png = sys.argv[1:4]
YR = 3.15576e7
# rsf_solve: series (t in yr), event records
g = np.loadtxt(f"{rd}/geom.in")
xr = np.hypot(g[:, 0], g[:, 1])
t, f = read_series(f"{rd}/fd/rsf_series.bin")          # f[0] log10|v|, f[1] tau, f[2] log10 theta, f[3] slip, f[4] sigma
ev = events(f"{rd}/fd", t, merge_s=YR)
if not ev:
    sys.exit(f"{rd}/fd: no completed event")
k0, kb, t_on = ev[0]
# rsf_solve stations of phase 1: t [s], slip, V, tau, ...
st = {}
for line in open(f"{rd}/stations.in"):
    w = line.split()
    i = int(w[1])
    fn = f"{rd}/fd/fd_phase_1_st{i}.dat"
    if os.path.exists(fn):
        a = np.loadtxt(fn)
        j = np.where(np.abs(a[:, 2]) >= 0.1)[0]
        st[i] = (np.abs(a[:, 2]).max(), a[j[0], 0] if len(j) else np.nan)
# sem2dpack
hdr = open(f"{sd}/Flt05_sem2d.hdr").read().split("\n")
nx, nd = map(int, hdr[1].split())
names = [n.strip() for n in hdr[2].split(":")]
ix = {n: i for i, n in enumerate(names)}
xs = np.loadtxt(f"{sd}/Flt05_sem2d.hdr", skiprows=4)[:, 0]
ini = np.loadtxt(f"{sd}/Flt05_init_sem2d.tab")
tau0, sig0 = ini[:, 0], ini[:, 1]
raw = np.fromfile(f"{sd}/Flt05_sem2d.dat", dtype=np.float32)
rec = nx + 2
nrec = len(raw)//rec
raw = raw[:nrec*rec].reshape(nrec, rec)[:, 1:nx + 1]
nt = nrec//nd
fs = raw[:nt*nd].reshape(nt, nd, nx)
tab = [l.split() for l in open(f"{sd}/Flt05_time_sem2d.tab")][:nt]
ts = np.array([float(r[2]) for r in tab])/YR            # yr
vs = np.abs(fs[:, ix["Slip_Rate"], :]).max(axis=1)
s_on = int(np.argmax(vs >= 1e-3))
s0 = s_on - 1
s_b = s_on + int(np.argmax(vs[s_on:] < 1e-3))
s_slip = fs[s_b, ix["Slip"]] - fs[s0, ix["Slip"]]
ka = int(np.argmin(abs(t - (t_on - (ts[s_on] - ts[s0])))))   # rsf_solve record at the same time before onset
r_slip = f[3][kb] - f[3][ka]
ss = np.arange(s_on, s_b + 1)
s_v = np.abs(fs[ss, ix["Slip_Rate"]])
print(f"onset: rsf_solve {t_on:.4f} yr, sem2dpack {ts[s_on]:.4f} yr; event slip from {ts[s_on] - ts[s0]:.4f} yr "
      f"(sem2dpack) and {t_on - t[ka]:.4f} yr (rsf_solve) before onset")
xd = (0, 2.5e3, 5e3, 7.5e3, 10e3, 11e3, 12e3, 12.5e3, 13e3, 14e3, 15e3, 16e3, 17.5e3, 20e3)
snap = []
for T in (5.0, 1.0, 0.1):
    kr = int(np.argmin(abs(t - (t_on - T))))
    ks = int(np.argmin(abs(ts - (ts[s_on] - T))))
    snap.append((T, kr, ks))
    print(f"\n{T:g} yr before onset (records: rsf_solve {t_on - t[kr]:.4f} yr, sem2dpack {ts[s_on] - ts[ks]:.4f} yr before)")
    print("  x [km] |  |tau| [MPa] rsf   sem  | |sigma| [MPa] rsf  sem | log10 theta [s] rsf  sem | log10 V rsf  sem")
    for xv in xd:
        i = int(np.argmin(abs(xr - xv)))
        j = int(np.argmin(abs(xs - xv)))
        print(f"  {xv/1e3:5.1f}  | {abs(f[1][kr, i]):8.3f} {abs(tau0[j] + fs[ks, ix['Shear_Stress'], j])/1e6:8.3f}"
              f" | {abs(f[4][kr, i]):7.3f} {abs(sig0[j] + fs[ks, ix['Normal_Stress'], j])/1e6:7.3f}"
              f" | {f[2][kr, i]:7.3f} {np.log10(max(fs[ks, ix['Theta'], j], 1e-300)):7.3f}"
              f" | {f[0][kr, i]:7.2f} {np.log10(max(abs(fs[ks, ix['Slip_Rate'], j]), 1e-300)):7.2f}")
print("\nevent 1: slip [m], and at the stations peak V [m/s] and rupture time [s, from the earliest station]")
for xv in xd:
    i = int(np.argmin(abs(xr - xv)))
    j = int(np.argmin(abs(xs - xv)))
    print(f"  {xv/1e3:5.1f}  slip rsf {r_slip[i]:6.3f} sem {s_slip[j]:6.3f}  ratio {r_slip[i]/s_slip[j] if s_slip[j] else np.nan:6.3f}")
r_tr0 = np.nanmin([v[1] for v in st.values()])
s_tr = {}
for i in st:
    j = int(np.argmin(abs(xs - xr[i])))
    k = np.where(s_v[:, j] >= 0.1)[0]
    s_tr[i] = ((ts[ss[k[0]]] - ts[s_on])*YR if len(k) else np.nan, s_v[:, j].max())
s_tr0 = np.nanmin([v[0] for v in s_tr.values()])
dts = np.diff(ts[ss]).max()*YR
print(f"  (sem2dpack fault records in the event at most {dts:.3g} s apart)")
for i in sorted(st):
    print(f"  station {xr[i]/1e3:6.2f} km: peak V rsf {st[i][0]:6.2f} sem {s_tr[i][1]:6.2f}   "
          f"t_rup rsf {st[i][1] - r_tr0:6.2f} sem {s_tr[i][0] - s_tr0:6.2f}")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, ax = plt.subplots(2, 2, figsize=(10, 7), sharex=True)
for T, kr, ks in snap:
    l, = ax[0, 0].plot(xr/1e3, np.abs(f[1][kr]), label=f"rsf_solve {T:g} yr before")
    ax[0, 0].plot(xs/1e3, np.abs(tau0 + fs[ks, ix["Shear_Stress"]])/1e6, "--", color=l.get_color(), label=f"sem2dpack {T:g} yr before")
    ax[0, 1].plot(xr/1e3, f[2][kr], color=l.get_color())
    ax[0, 1].plot(xs/1e3, np.log10(np.maximum(fs[ks, ix["Theta"]], 1e-300)), "--", color=l.get_color())
    ax[1, 1].plot(xr/1e3, f[0][kr], color=l.get_color())
    ax[1, 1].plot(xs/1e3, np.log10(np.maximum(np.abs(fs[ks, ix["Slip_Rate"]]), 1e-300)), "--", color=l.get_color())
ax[1, 0].plot(xr/1e3, r_slip, label="rsf_solve")
ax[1, 0].plot(xs/1e3, s_slip, "--", label="sem2dpack")
ax[0, 0].set_ylabel("|tau| [MPa]")
ax[0, 1].set_ylabel("log10 theta [s]")
ax[1, 0].set_ylabel("slip in event 1 [m]")
ax[1, 1].set_ylabel("log10 V [m/s]")
ax[0, 0].legend(fontsize=6)
ax[1, 0].legend(fontsize=7)
for a in ax.flat:
    a.grid(alpha=0.3)
for a in ax[-1]:
    a.set_xlabel("distance down dip [km]")
fig.suptitle(f"BP3-FD 90 degrees: {os.path.basename(os.path.normpath(rd))} against {os.path.basename(os.path.normpath(sd))}")
fig.tight_layout()
fig.savefig(png, dpi=120)
print("wrote", png)
