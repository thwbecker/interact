#!/usr/bin/env python3
"""QD against FD comparison figures for run_cascadia_cycles.sh output (2-D sections with a megathrust
and splays, runs with -rsf_series_file rsf_series.bin).

Usage: plot_cascadia_compare.py outdir [outdir ...] [--geometry geometry.png] [--qd qd] [--fd fd_mpi]
For each outdir (a run_2d_cascadia.sh directory with geom/, qd/ and fd_mpi/) writes compare.png:
  top left: the onset difference FD - QD of each event (years, and percent of the QD recurrence);
  top right: mean slip of each fault in each event, QD (filled) and FD (open), per fault;
  bottom left: mean cumulative slip of each fault against time, QD solid, FD dashed;
  bottom right: shear stress change on the megathrust in the last complete event, QD and FD, with
    the event slip (the stress drop: a lower final stress in FD than in QD where FD slipped as
    much or more would be dynamic overshoot).
With --geometry, also one figure of the fault geometries of all given outdirs (one panel per
section, megathrust and splays coloured by group, velocity-weakening parts (a < b) drawn thick).
Events are those of rsf_events.dat, merged within a day (as compare_runs_2d.py); slips and stresses
are taken from the series records just before the onset and after the arrest (the dynamic phases of
an FD run write no series records).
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


def group_slip(slip, k, el):
    return float(np.mean(slip[k, el]))


def compare(d, qd, fd, plt):
    x, y, grp, names = read_geometry(os.path.join(d, "geom"))
    depth = -y/1e3
    groups = sorted(set(grp))
    els = {g: np.where(grp == g)[0] for g in groups}
    mt = els[groups[0]]
    order = mt[np.argsort(depth[mt])]
    runs = {}
    for lab, r in (("QD", qd), ("FD", fd)):
        if os.path.exists(os.path.join(d, r, "rsf_series.bin")):
            runs[lab] = load_run(d, r)
    if len(runs) < 2:
        print(d + ": QD or FD series missing, skipped")
        return
    fig, ax = plt.subplots(2, 2, figsize=(13, 9.5))
    # onsets: FD minus QD, in years and in percent of the QD recurrence before the event
    a = ax[0, 0]
    tq = [e[2] for e in runs["QD"][2]]
    tf = [e[2] for e in runs["FD"][2]]
    n = min(len(tq), len(tf))
    dt = [tf[i] - tq[i] for i in range(n)]
    a.plot(tq[:n], dt, "o-", color="C1")
    for i in range(1, n):
        a.annotate(f"{100*dt[i]/(tq[i] - tq[i - 1]):+.1f} %", (tq[i], dt[i]), textcoords="offset points",
                   xytext=(4, 4), fontsize=7)
    a.axhline(0, color="k", lw=0.5)
    a.set_xlabel("QD event onset [yr]")
    a.set_ylabel("FD minus QD onset [yr]")
    a.set_title(f"event timing ({len(tq)} QD, {len(tf)} FD events; labels: % of the QD recurrence)")
    # event slip per fault
    a = ax[0, 1]
    cols = plt.cm.tab10(np.arange(len(groups)) % 10)
    for gi, g in enumerate(groups):
        for lab, mk, fill in (("QD", "o", True), ("FD", "s", False)):
            t, f, ev = runs[lab]
            ds = [group_slip(f[3], k1, els[g]) - group_slip(f[3], k0, els[g]) for (k0, k1, te) in ev]
            a.plot([te for (k0, k1, te) in ev], ds, mk, color=cols[gi], mfc=cols[gi] if fill else "none",
                   label=f"{names.get(g, g)} {lab}" if gi < 6 else None)
    a.axhline(0, color="k", lw=0.5)
    a.set_xlabel("event onset [yr]")
    a.set_ylabel("mean slip in the event [m]")
    a.set_title("event size by fault (filled QD, open FD)")
    a.legend(fontsize=7, ncol=2)
    # cumulative slip histories
    a = ax[1, 0]
    for gi, g in enumerate(groups):
        for lab, ls in (("QD", "-"), ("FD", "--")):
            t, f, ev = runs[lab]
            a.plot(t, f[3][:, els[g]].mean(axis=1), ls, color=cols[gi], lw=1.0,
                   label=f"{names.get(g, g)}" if lab == "QD" and gi < 6 else None)
    a.set_xlabel("time [yr]")
    a.set_ylabel("mean cumulative slip [m]")
    a.set_title("slip history by fault (QD solid, FD dashed)")
    a.legend(fontsize=7)
    # stress change in the last complete event common to both
    a = ax[1, 1]
    m = min(len(runs["QD"][2]), len(runs["FD"][2]))
    if m > 0:
        e = m - 1
        b = a.twiny()
        for lab, ls in (("QD", "-"), ("FD", "--")):
            t, f, ev = runs[lab]
            k0, k1, te = ev[e]
            dtau = f[1][k1, order] - f[1][k0, order]
            dslip = f[3][k1, order] - f[3][k0, order]
            a.plot(dtau, depth[order], ls, color="C3", label=f"{lab} stress change, event {e + 1} ({te:.0f} yr)")
            b.plot(dslip, depth[order], ls, color="C0", label=f"{lab} slip")
            print(f"{os.path.basename(d)} {lab} event {e + 1}: final minus initial shear stress on the "
                  f"megathrust, mean over the slipping part {np.mean(dtau[dslip > 0.1]) if np.any(dslip > 0.1) else 0:.3f} MPa")
        a.axvline(0, color="k", lw=0.5)
        a.invert_yaxis()
        a.set_xlabel("shear stress change [MPa] (red)")
        b.set_xlabel("event slip [m] (blue)")
        a.set_ylabel("megathrust depth [km]")
        a.legend(fontsize=7, loc="lower left")
        b.legend(fontsize=7, loc="lower right")
    fig.suptitle(os.path.basename(os.path.abspath(d)) + ": QD against FD")
    fig.tight_layout()
    fig.savefig(os.path.join(d, "compare.png"), dpi=130)
    print("wrote", os.path.join(d, "compare.png"))


def geometry(dirs, fn, plt):
    secs = []
    for d in dirs:
        s = os.path.basename(os.path.abspath(d)).split("_")[1] if "_" in os.path.basename(os.path.abspath(d)) else d
        if s not in [q[0] for q in secs]:
            secs.append((s, d))
    fig, ax = plt.subplots(len(secs), 1, figsize=(12, 3.2*len(secs)), squeeze=False)
    for i, (s, d) in enumerate(secs):
        x, y, grp, names = read_geometry(os.path.join(d, "geom"))
        ab = np.loadtxt(os.path.join(d, "geom", "rsf_ab.in"))
        vw = ab[:, 0] < ab[:, 1]
        a = ax[i, 0]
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
        a.set_title(f"{s}: {len(x)} elements; thick: velocity weakening (a < b)")
        a.legend(fontsize=6, ncol=6, loc="lower left")
    fig.tight_layout()
    fig.savefig(fn, dpi=130)
    print("wrote", fn)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("outdirs", nargs="+")
    p.add_argument("--geometry", default=None)
    p.add_argument("--qd", default="qd")
    p.add_argument("--fd", default="fd_mpi")
    a = p.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for d in a.outdirs:
        compare(d, a.qd, a.fd, plt)
    if a.geometry:
        geometry(a.outdirs, a.geometry, plt)


if __name__ == "__main__":
    main()
