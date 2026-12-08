#!/usr/bin/env python3
"""QD against FD comparison figures for run_cascadia_cycles.sh output (2-D sections with a megathrust
and splays, runs with -rsf_series_file rsf_series.bin).

Usage: plot_cascadia_compare.py outdir [outdir ...] [--strike_km 1000] [--geometry file.png]
                                [--qd qd] [--fd fd_mpi]
For each outdir (a run_2d_cascadia.sh directory with geom/, qd/ and fd_mpi/) writes compare.png:
  top: the section's faults (megathrust and splays by colour, velocity weakening, a < b, thick);
  middle: event magnitude against time, QD (filled) and FD (open). In 2-D the moment is per unit
    length along strike, M0' = mu sum(slip_i ds_i) over all elements (megathrust and splays,
    signed slip, so backward splay slip counts against); the magnitude Mw = (2/3)(log10(M0' L) - 9.1)
    assumes an along-strike rupture length L (--strike_km, default 1000 km, about the length of the
    Cascadia margin), so Mw is relative: only differences between events and between QD and FD
    mean something;
  bottom: mean cumulative slip of each fault against time, QD solid, FD dashed.
and compare.txt with the events (onset, M0', Mw, mean slip per fault). With --geometry, also one
figure of the fault geometries of all given outdirs. Events are those of rsf_events.dat, merged
within a day (as compare_runs_2d.py); slips are taken from the series records just before the onset
and after the arrest (the dynamic phases of an FD run write no series records). The shear modulus is
3.0e10 Pa as in run_2d_cascadia.sh (--mu to change).
"""
import argparse
import glob
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_cascadia_cycles import read_series, read_geometry, events   # noqa: E402


def load_run(d, r):
    t, f = read_series(os.path.join(d, r, "rsf_series.bin"))
    ev = events(os.path.join(d, r), t)
    return t, f, ev


def draw_geometry(a, x, y, grp, names, vw, plt, title):
    """the faults of a section: each group in its colour, velocity weakening elements thick"""
    for gi, g in enumerate(sorted(set(grp))):
        el = np.where(grp == g)[0]
        c = plt.cm.tab10(gi % 10)
        a.plot(x[el]/1e3, y[el]/1e3, ".", ms=1.5, color=c, label=names.get(g, g))
        w = el[vw[el]]
        a.plot(x[w]/1e3, y[w]/1e3, ".", ms=4, color=c)
    a.axhline(0, color="k", lw=0.5)
    a.set_aspect("equal")
    a.set_xlabel("x [km]")
    a.set_ylabel("y [km]")
    a.set_title(title)
    a.legend(fontsize=6, ncol=6, loc="lower left")


def compare(d, qd, fd, plt, strike_km, mu):
    x, y, grp, names = read_geometry(os.path.join(d, "geom"))
    g = sorted(glob.glob(os.path.join(d, "geom", "geom_*.in")))[0]
    ds = 2.0*np.loadtxt(g)[:, 5]                    # element lengths (2 x half length)
    ab = np.loadtxt(os.path.join(d, "geom", "rsf_ab.in"))
    vw = ab[:, 0] < ab[:, 1]
    groups = sorted(set(grp))
    els = {k: np.where(grp == k)[0] for k in groups}
    runs = {}
    for lab, r in (("QD", qd), ("FD", fd)):
        if os.path.exists(os.path.join(d, r, "rsf_series.bin")):
            runs[lab] = load_run(d, r)
    if len(runs) < 2:
        print(d + ": QD or FD series missing, skipped")
        return
    fig = plt.figure(figsize=(12, 11))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.0, 1.0, 1.2])
    name = os.path.basename(os.path.abspath(d))
    draw_geometry(fig.add_subplot(gs[0]), x, y, grp, names, vw, plt,
                  f"{name}: {len(x)} elements; thick: velocity weakening (a < b)")
    # magnitude against time
    a = fig.add_subplot(gs[1])
    txt = []
    L = strike_km*1e3
    for lab, mk, fill, col in (("QD", "o", True, "C0"), ("FD", "s", False, "C3")):
        t, f, ev = runs[lab]
        slip = f[3]
        tt, mw = [], []
        txt.append(f"{lab}: {len(ev)} events")
        for (k0, k1, te) in ev:
            dsl = slip[k1] - slip[k0]
            m0 = mu*float(np.sum(dsl*ds))           # per unit length along strike [N m / m]
            mwv = (2.0/3.0)*(np.log10(max(m0*L, 1.0)) - 9.1)
            tt.append(te)
            mw.append(mwv)
            per = " ".join(f"{names.get(k, k)} {np.mean(dsl[els[k]]):.3f}" for k in groups)
            txt.append(f"  onset {te:9.3f} yr  M0' {m0:.4e} N m/m  Mw {mwv:.2f}  mean slip [m]: {per}")
        a.plot(tt, mw, mk, color=col, mfc=col if fill else "none", ms=8, label=lab)
    a.set_xlabel("time [yr]")
    a.set_ylabel(f"Mw (along-strike length {strike_km:g} km)")
    a.set_title("event magnitude: QD filled, FD open (Mw relative: 2-D moment per unit length times the assumed length)")
    a.legend(fontsize=8)
    # cumulative slip against time
    a = fig.add_subplot(gs[2])
    cols = plt.cm.tab10(np.arange(len(groups)) % 10)
    for gi, k in enumerate(groups):
        for lab, ls in (("QD", "-"), ("FD", "--")):
            t, f, ev = runs[lab]
            a.plot(t, f[3][:, els[k]].mean(axis=1), ls, color=cols[gi], lw=1.0,
                   label=f"{names.get(k, k)}" if lab == "QD" else None)
    a.set_xlabel("time [yr]")
    a.set_ylabel("mean cumulative slip [m]")
    a.set_title("cumulative slip of each fault: QD solid, FD dashed")
    a.legend(fontsize=7, ncol=4)
    fig.tight_layout()
    fig.savefig(os.path.join(d, "compare.png"), dpi=130)
    open(os.path.join(d, "compare.txt"), "w").write("\n".join(txt) + "\n")
    print("\n".join(txt))
    print("wrote", os.path.join(d, "compare.png"))


def geometry(dirs, fn, plt):
    """one panel per section (the first outdir of each section name)"""
    secs = []
    for d in dirs:
        base = os.path.basename(os.path.abspath(d))
        s = base.split("_")[1] if "_" in base else base
        if s not in [q[0] for q in secs]:
            secs.append((s, d))
    fig, ax = plt.subplots(len(secs), 1, figsize=(12, 3.2*len(secs)), squeeze=False)
    for i, (s, d) in enumerate(secs):
        x, y, grp, names = read_geometry(os.path.join(d, "geom"))
        ab = np.loadtxt(os.path.join(d, "geom", "rsf_ab.in"))
        draw_geometry(ax[i, 0], x, y, grp, names, ab[:, 0] < ab[:, 1], plt,
                      f"{s}: {len(x)} elements; thick: velocity weakening (a < b)")
    fig.tight_layout()
    fig.savefig(fn, dpi=130)
    print("wrote", fn)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("outdirs", nargs="+")
    p.add_argument("--geometry", default=None)
    p.add_argument("--qd", default="qd")
    p.add_argument("--fd", default="fd_mpi")
    p.add_argument("--strike_km", type=float, default=1000.0)
    p.add_argument("--mu", type=float, default=3.0e10)
    a = p.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for d in a.outdirs:
        compare(d, a.qd, a.fd, plt, a.strike_km, a.mu)
    if a.geometry:
        geometry(a.outdirs, a.geometry, plt)


if __name__ == "__main__":
    main()
