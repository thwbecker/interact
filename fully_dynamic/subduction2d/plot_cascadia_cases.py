#!/usr/bin/env python3
"""Figure of the two geometries of run_cascadia_case.sh: the megathrust alone, and with the splay faults; below, the splays
enlarged. Thick: velocity weakening (a < b). No vertical exaggeration.
Usage: plot_cascadia_cases.py outdir   (reads outdir/megathrust/geom and outdir/splays/geom, writes outdir/geometry.png)"""
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_cascadia_cycles import read_geometry   # noqa: E402

MT, SP, INK, INK2 = "#257de0", "#f47230", "#191919", "#666666"


def faults(a, d, label=False):
    x, y, grp, _ = read_geometry(os.path.join(d, "geom"))
    x, y = x/1e3, y/1e3
    ab = np.loadtxt(os.path.join(d, "geom", "rsf_ab.in"))
    vw = ab[:, 0] < ab[:, 1]
    for g in sorted(set(grp)):
        el = np.where(grp == g)[0]
        c = MT if g == 0 else SP
        a.plot(x[el], y[el], "-", lw=1.5, color=c, solid_capstyle="butt")
        cut = np.where(np.diff(vw[el].astype(int)) != 0)[0] + 1
        for k in np.split(el, cut):
            if vw[k[0]] and len(k) > 1:
                a.plot(x[k], y[k], "-", lw=4.5, color=c, solid_capstyle="butt")
        if label and g > 0:
            i = el[np.argmax(y[el])]
            a.text(x[i], 0.2, f"splay {g}", ha="center", va="bottom", fontsize=9, color=INK)
    a.axhline(0, color=INK2, lw=0.8)
    a.set_aspect("equal")
    a.set_ylabel("y [km]", color=INK2)
    a.tick_params(colors=INK2, labelsize=8)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
    return x, y, grp, vw


out = sys.argv[1]
fig, ax = plt.subplots(3, 1, figsize=(11, 11.5), height_ratios=[1, 1, 0.8])
for a, c, t in zip(ax, ("megathrust", "splays"), ("Case 1: megathrust alone", "Case 2: the same megathrust with four splay faults")):
    x, y, grp, vw = faults(a, os.path.join(out, c))
    a.set_title(f"{t} ({len(x)} elements)", loc="left", fontsize=11, color=INK)
    a.set_ylim(-73, 4)
    n = [int(np.sum(vw & (grp == g))) for g in sorted(set(grp))]
    print(c, "elements", len(x), "velocity weakening per fault", n, "VW depth of the megathrust %.1f to %.1f km" % (-y[(grp == 0) & vw].max(), -y[(grp == 0) & vw].min()))
h = [plt.Line2D([], [], color=MT, lw=4.5), plt.Line2D([], [], color=MT, lw=1.5), plt.Line2D([], [], color=SP, lw=1.5)]
ax[0].legend(h, ["megathrust, velocity weakening (locks, a < b)", "megathrust, velocity strengthening", "splay fault (velocity strengthening)"],
             fontsize=9, frameon=False, loc="lower left", labelcolor=INK)
sx, sy = x[grp > 0], y[grp > 0]
x0, x1, y0 = sx.min() - 6, sx.max() + 6, sy.min() - 3
faults(ax[2], os.path.join(out, "splays"), True)
ax[2].set_xlim(x0, x1)
ax[2].set_ylim(y0, 1.5)
ax[2].set_title("Case 2, enlarged around the splay faults", loc="left", fontsize=11, color=INK)
ax[1].add_patch(plt.Rectangle((x0, y0), x1 - x0, 1.5 - y0, fill=False, ec=INK2, lw=0.8, ls="--"))
ax[2].set_xlabel("x [km]", color=INK2)
fig.tight_layout()
fn = os.path.join(out, "geometry.png")
fig.savefig(fn, dpi=150, facecolor="white")
print("wrote", fn)
