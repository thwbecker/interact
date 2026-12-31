#!/usr/bin/env python3
"""Overview of QD against FD cycles for several cases, one column per case: the geometry, event magnitude against time,
cumulative moment of all slip against the loading, the net moment of each splay (thrust positive, so it drops where a splay
slips backwards), and the moment of all splays from the absolute value of slip, which can only grow.

Usage: plot_cascadia_overview.py figure.png "title|geomdir|qddir|fddir" ... [--tmax yr] [--mu 3.0e10] [--strike_km 1000]
geomdir holds geom_*.in, rsf_ab.in, rsf_ic.in, rsf_vpl.in; qddir and fddir hold rsf_series.bin and rsf_events.dat. The numbers go
to figure.txt. Magnitude as in plot_cascadia_compare.py: Mw = (2/3)(log10(M0' L) - 9.1) with an assumed length L along strike
(--strike_km), so only differences between events mean something. An event is called a splay event if the splays carry more than
half of its moment. An empty qddir or fddir leaves that
run out. A run that ends before --tmax is marked where it ends."""
import argparse
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_cascadia_cycles import read_series, read_geometry, events, moment_weights   # noqa: E402

QD, FD, SP, INK, INK2 = "#257de0", "#f47230", "#00b894", "#191919", "#666666"
YR = 3.15576e7


def draw_faults(a, x, y, grp, vw, names=False):
    """megathrust dark, splays green, velocity weakening parts thick"""
    for g in sorted(set(grp)):
        el = np.where(grp == g)[0]
        c = INK if g == 0 else SP
        a.plot(x[el], y[el], "-", lw=1.3, color=c)
        for k in np.split(el, np.where(np.diff(vw[el].astype(int)) != 0)[0] + 1):
            if vw[k[0]] and len(k) > 1:
                a.plot(x[k], y[k], "-", lw=4.0, color=c, solid_capstyle="butt")
        if names and g > 0:
            a.text(x[el[np.argmax(y[el])]], 0.5, f"{g}", ha="center", va="bottom", fontsize=8, color=INK)
    a.axhline(0, color=INK2, lw=0.8)
    a.set_aspect("equal")


p = argparse.ArgumentParser()
p.add_argument("figure")
p.add_argument("cases", nargs="+")
p.add_argument("--tmax", type=float, default=5000.0)
p.add_argument("--mu", type=float, default=3.0e10)
p.add_argument("--strike_km", type=float, default=1000.0)
o = p.parse_args()

fig, ax = plt.subplots(5, len(o.cases), figsize=(7.4*len(o.cases), 16.5), squeeze=False, height_ratios=[1.05, 1, 1.15, 0.9, 0.9])
STYLE = ["-", "--", ":", "-."]
txt = []
for a, c in zip(ax.T, o.cases):
    title, gdir, qdir, fdir = c.split("|")
    x, y, grp, _ = read_geometry(gdir)
    x, y = x/1e3, y/1e3
    ab = np.loadtxt(os.path.join(gdir, "rsf_ab.in"))
    vw = ab[:, 0] < ab[:, 1]
    vpl = np.loadtxt(os.path.join(gdir, "rsf_vpl.in"))
    w = moment_weights(gdir, grp, o.mu)
    sp = grp > 0
    rate = np.sum(w*vpl)*YR
    txt.append(f"{title}: {len(x)} elements, loading {rate:.4e} N m/m per yr")
    draw_faults(a[0], x, y, grp, vw)
    a[0].set_xlim(x.min() - 5, x.max() + 5)
    a[0].set_ylim(-75, 12)
    a[0].set_xlabel("distance [km]", color=INK2)
    if sp.any():
        x0, x1, y0 = x[sp].min() - 4, x[sp].max() + 4, y[sp].min() - 3
        i = a[0].inset_axes([0.05, 0.11, 0.48, 0.38])
        draw_faults(i, x, y, grp, vw, True)
        i.set_xlim(x0, x1)
        i.set_ylim(y0, 4)
        i.tick_params(colors=INK2, labelsize=7)
        i.set_title("splays, enlarged", loc="left", fontsize=8, color=INK)
        a[0].add_patch(plt.Rectangle((x0, y0), x1 - x0, 4 - y0, fill=False, ec=INK2, lw=0.8, ls="--"))
    for lab, r, col, mk in (("QD", qdir, QD, "o"), ("FD", fdir, FD, "s")):
        if not r:
            continue
        t, f = read_series(os.path.join(r, "rsf_series.bin"))
        slip = f[3].astype(float)
        m, ms = slip @ w, slip[:, sp] @ w[sp]
        m, ms = m - m[0], ms - ms[0]
        ev = [e for e in events(r, t) if e[2] <= o.tmax]
        dm, dms = np.array([m[k1] - m[k0] for k0, k1, _ in ev]), np.array([ms[k1] - ms[k0] for k0, k1, _ in ev])
        te = np.array([e[2] for e in ev])
        mw = 2.0/3.0*(np.log10(np.maximum(dm, 1.0)*o.strike_km*1e3) - 9.1)
        big = dms <= 0.5*dm
        a[1].vlines(te[big], 0, mw[big], color=col, lw=1.3)
        a[1].plot(te[big], mw[big], mk, color=col, ms=7, mec="white", mew=0.8, label=f"{lab}, megathrust event")
        if (~big).any():
            a[1].vlines(te[~big], 0, mw[~big], color=col, lw=1.3)
            a[1].plot(te[~big], mw[~big], "D", mfc="white", mec=col, mew=1.6, ms=7, label=f"{lab}, splay event")
        k = t <= o.tmax
        a[2].plot(t[k], m[k]/1e18, color=col, lw=2, label=lab)
        if sp.any():
            ma = np.concatenate(([0.0], np.cumsum(np.abs(np.diff(slip[:, sp], axis=0)) @ np.abs(w[sp]))))
            for g in sorted(set(grp[sp])):
                mg = slip[:, grp == g] @ w[grp == g]
                a[3].plot(t[k], (mg[k] - mg[0])/1e15, STYLE[(g - 1) % 4], color=col, lw=1.6, label=f"{lab}, splay {g}")
            a[4].plot(t[k], ma[k]/1e15, color=col, lw=2, label=lab)
        if t[-1] < 0.99*o.tmax:
            for b in (a[1:] if sp.any() else a[1:3]):
                b.axvline(t[-1], color=col, lw=1, ls=":")
            (a[4] if sp.any() else a[2]).annotate(f"{lab} run ends: {t[-1]:.0f} yr", (t[-1], 0.08 if lab == "QD" else 0.16), xycoords=("data", "axes fraction"), xytext=(-5, 0), textcoords="offset points", ha="right", va="center", fontsize=8, color=INK2)
        txt.append(f"  {lab} ({r}): {len(ev)} events to {min(t[-1], o.tmax):.0f} yr, {int((~big).sum())} of them on splays; moment at the end {m[k][-1]:.4e} N m/m, {m[k][-1]/(rate*t[k][-1]):.3f} of the loading; earthquakes {dm.sum():.4e}")
        for e, b, q, s in zip(te, mw, dm, dms):
            txt.append(f"     {e:9.2f} yr  Mw {b:.2f}  M0' {q:.4e}, splays {s:.3e} N m/m")
        for g in sorted(set(grp[sp])):
            mg = slip[:, grp == g] @ w[grp == g]
            txt.append(f"     splay {g}: net moment at the end {mg[k][-1] - mg[0]:.3e} N m/m")
        if sp.any():
            txt.append(f"     all splays: net {ms[k][-1]:.3e}, from the absolute value of slip {ma[k][-1]:.3e} N m/m")
    tl = np.array([0.0, o.tmax])
    a[2].plot(tl, rate*tl/1e18, "--", color=INK, lw=1.3, label="plate loading", zorder=1)
    a[0].set_title(title, loc="left", fontsize=12, color=INK, fontweight="bold")
    a[1].set_title("earthquake magnitude", loc="left", fontsize=10, color=INK)
    a[2].set_title("cumulative net moment, all slip (earthquakes and creep)", loc="left", fontsize=10, color=INK)
    a[1].set_ylabel(f"Mw (if {o.strike_km:g} km long)", color=INK2)
    a[2].set_ylabel("moment [$10^{18}$ N m per m]", color=INK2)
    a[-1].set_xlabel("time [yr]", color=INK2)
    if sp.any():
        a[3].set_title("net moment of each splay, thrust positive (scale 1000 times smaller)", loc="left", fontsize=10, color=INK)
        a[3].set_ylabel("moment [$10^{15}$ N m per m]", color=INK2)
        a[3].axhline(0, color=INK2, lw=0.6)
        lo, hi = a[3].get_ylim()
        a[3].set_ylim(lo, hi + 0.45*(hi - lo))
        a[3].legend(frameon=False, fontsize=8, loc="upper left", ncol=2, labelcolor=INK)
        a[4].set_title("moment of all splays from the absolute value of slip (same units)", loc="left", fontsize=10, color=INK)
        a[4].set_ylabel("moment [$10^{15}$ N m per m]", color=INK2)
        a[4].set_ylim(0, None)
        a[4].legend(frameon=False, fontsize=9, loc="lower right", labelcolor=INK)
    else:
        a[3].set_axis_off()
        a[4].set_axis_off()
        a[3].text(0.5, 0.5, "no splays in this case", transform=a[3].transAxes, ha="center", fontsize=10, color=INK2)
        a[2].set_xlabel("time [yr]", color=INK2)
    a[2].legend(frameon=False, fontsize=9, loc="upper left", labelcolor=INK)
    for b in a:
        b.tick_params(colors=INK2, labelsize=8)
        for s in ("top", "right"):
            b.spines[s].set_visible(False)
    for b in a[1:]:
        b.set_xlim(0, o.tmax)
        b.grid(color="#e6e6e6", lw=0.6)
    a[0].set_ylabel("depth [km]", color=INK2)
lo = min(float(l.split("Mw")[1].split()[0]) for l in txt if " Mw " in l)
hi = max(float(l.split("Mw")[1].split()[0]) for l in txt if " Mw " in l)
top = max(b.get_ylim()[1] for b in ax[2])
for b in ax[1]:
    b.set_ylim(np.floor(2*lo)/2 - 0.5, hi + 0.75)
    b.legend(frameon=False, fontsize=9, loc="upper center", ncol=4, labelcolor=INK)
for b in ax[2]:
    b.set_ylim(0, top)
h = [plt.Line2D([], [], color=INK, lw=4), plt.Line2D([], [], color=INK, lw=1.3), plt.Line2D([], [], color=SP, lw=4)]
ax[0, 0].legend(h, ["megathrust, can lock (velocity weakening)", "megathrust, creeps", "splay fault, can lock"], frameon=False, fontsize=9, loc="upper right", bbox_to_anchor=(1.0, 0.84), labelcolor=INK)
fig.tight_layout()
fig.savefig(o.figure, dpi=140, facecolor="white")
open(os.path.splitext(o.figure)[0] + ".txt", "w").write("\n".join(txt) + "\n")
print("\n".join(txt))
