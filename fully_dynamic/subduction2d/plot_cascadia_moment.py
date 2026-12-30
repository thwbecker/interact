#!/usr/bin/env python3
"""Cumulative moment of QD and FD cycles against the moment supplied by the loading (2-D sections, runs with -rsf_series_file
rsf_series.bin, directories as in plot_cascadia_compare.py).

Usage: plot_cascadia_moment.py figure.png outdir [outdir ...] [--qd qd] [--fd fd_mpi] [--mu 3.0e10]
One column per outdir (geom/, qd/, fd_mpi/), and the numbers as text next to the figure (figure.txt):
  top     all slip, creep and earthquakes: M(t) = mu sum(slip_i ds_i) per unit length along strike, all faults
  middle  earthquakes only (events of rsf_events.dat, the change between the records around each)
  bottom  the splays alone, all slip, on their own scale
A missing run is left out. Line of the loading: mu sum(|vpl_i| ds_i) t, with vpl from geom/rsf_vpl.in (without extra stress rates, rsf_stress_rate.in), for the same faults as the curves of the panel. Slip counts positive in the
sense of the initial shear stress of its fault (thrust), so splays of either dip direction add up."""
import argparse
import glob
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_cascadia_cycles import read_series, read_geometry, events   # noqa: E402

QD, FD, INK, INK2 = "#257de0", "#f47230", "#191919", "#666666"
YR = 3.15576e7

p = argparse.ArgumentParser()
p.add_argument("figure")
p.add_argument("outdirs", nargs="+")
p.add_argument("--qd", default="qd")
p.add_argument("--fd", default="fd_mpi")
p.add_argument("--mu", type=float, default=3.0e10)
o = p.parse_args()

fig, ax = plt.subplots(3, len(o.outdirs), figsize=(6.2*len(o.outdirs), 11), squeeze=False, sharex=True, sharey="row")
txt = []
for a, d in zip(ax.T, o.outdirs):
    gdir = os.path.join(d, "geom")
    x, y, grp, names = read_geometry(gdir)
    ds = 2.0*np.loadtxt(sorted(glob.glob(os.path.join(gdir, "geom_*.in")))[0])[:, 5]
    vpl = np.loadtxt(os.path.join(gdir, "rsf_vpl.in"))
    tau0 = np.loadtxt(os.path.join(gdir, "rsf_ic.in"))[:, 0]
    w = np.zeros(len(grp))                      # weight of the slip of an element in the moment, with the thrust sense of its fault
    for g in set(grp):
        el = grp == g
        w[el] = o.mu*ds[el]*np.sign(np.sum(tau0[el]*ds[el]))
    if np.any(w*vpl < 0.0):
        sys.exit(f"{d}: loading against the initial shear stress")
    sp = grp > 0
    rate, rate_sp = np.sum(w*vpl)*YR, np.sum((w*vpl)[sp])*YR
    txt.append(f"{d}: loading {rate:.4e} N m/m per yr, splays {rate_sp:.4e}")
    tmax = 0.0
    for lab, r, c in (("QD", o.qd, QD), ("FD", o.fd, FD)):
        if not os.path.exists(os.path.join(d, r, "rsf_events.dat")):
            print(f"{d}: no {lab} run, left out")
            continue
        t, f = read_series(os.path.join(d, r, "rsf_series.bin"))
        slip = f[3].astype(float)
        ev = events(os.path.join(d, r), t)
        m, ms = slip @ w, slip[:, sp] @ w[sp]
        m, ms = m - m[0], ms - ms[0]
        dm = np.array([m[k1] - m[k0] for k0, k1, _ in ev])
        te = np.array([q[2] for q in ev])
        a[0].plot(t, m/1e18, color=c, lw=1.8, label=lab)
        a[1].step(np.r_[0.0, te, t[-1]], np.r_[0.0, np.cumsum(dm), dm.sum()]/1e18, where="post", color=c, lw=1.8, label=lab)
        if sp.any():
            a[2].plot(t, ms/1e15, color=c, lw=1.8, label=lab)
        tmax = max(tmax, t[-1])
        if len(ev) < 3:
            txt.append(f"  {lab}: {len(ev)} events to {t[-1]:.0f} yr, too few for means")
            continue
        # whole cycles only: from just before the second event to just before the last
        k0, k1 = ev[1][0], ev[-1][0]
        span = t[k1] - t[k0]
        txt.append(f"  {lab}: {len(ev)} events to {t[-1]:.0f} yr; from before event 2 to before event {len(ev)} ({span:.0f} yr): all slip "
                   f"{(m[k1] - m[k0])/span/rate:.4f} of the loading, earthquakes {dm[1:-1].sum()/span/rate:.4f}; "
                   f"event moment {dm[1:].mean():.3e} (mean of 2 on); splays {ms[-1]:.3e} N m/m in all, "
                   f"{ms[ev[0][1]]:.3e} by the end of event 1, {ms[-1] - ms[ev[0][1]]:.3e} after")
        txt.append(f"     loading minus release before each event [1e18 N m/m]: " + " ".join(f"{(rate*t[k] - m[k])/1e18:.3f}" for k, _, _ in ev)
                   + "; after: " + " ".join(f"{(rate*t[k] - m[k])/1e18:.3f}" for _, k, _ in ev))
    tl = np.array([0.0, tmax])
    a[0].plot(tl, rate*tl/1e18, "--", color=INK, lw=1.2, label="loading, all faults", zorder=1)
    a[1].plot(tl, rate*tl/1e18, "--", color=INK, lw=1.2, label="loading, all faults", zorder=1)
    if sp.any():
        a[2].plot(tl, rate_sp*tl/1e15, "--", color=INK, lw=1.2, label="loading, splays" + ("" if rate_sp > 0 else " (zero)"), zorder=1)
    else:
        a[2].text(0.5, 0.5, "no splays in this case", transform=a[2].transAxes, ha="center", color=INK2)
    a[0].set_title(f"{os.path.basename(os.path.abspath(d))}\nall slip, creep and earthquakes", loc="left", fontsize=10, color=INK)
    a[1].set_title("earthquakes only", loc="left", fontsize=10, color=INK)
    a[2].set_title("splays alone, all slip", loc="left", fontsize=10, color=INK)
    a[2].set_xlabel("time [yr]", color=INK2)
    for b in a:
        b.grid(color="#e6e6e6", lw=0.6)
        b.tick_params(colors=INK2, labelsize=8)
        b.set_xlim(0, tmax)
        for s in ("top", "right"):
            b.spines[s].set_visible(False)
        if b is not a[2] or sp.any():
            b.legend(frameon=False, fontsize=9, loc="best" if b is a[2] else "upper left", labelcolor=INK)
for b, u in zip(ax[:, 0], (18, 18, 15)):
    b.set_ylabel(f"cumulative moment [$10^{{{u}}}$ N m per m]", color=INK2)
fig.tight_layout()
fig.savefig(o.figure, dpi=150, facecolor="white")
open(os.path.splitext(o.figure)[0] + ".txt", "w").write("\n".join(txt) + "\n")
print("\n".join(txt))
