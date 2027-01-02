#!/usr/bin/env python3
"""Figures of the quasi-dynamic (QD) and fully dynamic (FD) earthquake cycles of one 2-D section
run by run_2d_cascadia.sh with -rsf_series_file rsf_series.bin (see run_cascadia_cycles.sh).

Usage: plot_cascadia_cycles.py outdir [--runs qd fd_mpi] [--dt_profile 50] [--title text]
  outdir: a run_2d_cascadia.sh output directory (geom/, qd/, fd_mpi/ or fd_omp/).
Writes outdir/cycles.png with, for each run (one column each):
  1. log10 of the slip rate on the megathrust against time and depth (the series records),
  2. cumulative slip on the megathrust against depth every --dt_profile years (thin grey) and
     after each event (coloured),
  3. mean slip of each fault group (megathrust and splays) in each event of rsf_events.dat,
     from the series records before its onset and after its arrest,
and outdir/cycles.txt with the event slips by group. Series records are written by rsf_solve at
quiescent intervals and at every accepted QD step while the slip rate is high; in an FD run the
dynamic phases themselves write no records, so an event shows as the jump between the records
before and after its phase.
"""
import argparse
import glob
import os
import struct
import sys
import numpy as np


def read_series(fn):
    """t [yr] and the fields log10|v|, tau, log10 theta, slip, sigma as (nrec, ncell) arrays"""
    with open(fn, "rb") as f:
        magic, ncell, nfield = struct.unpack("3i", f.read(12))
        if magic != 0x52534631:
            raise ValueError(fn + ": not an rsf_solve series file")
    r = np.memmap(fn, dtype=[("t", "<f8"), ("f", "<f4", (nfield, ncell))], mode="r", offset=12,
                  shape=((os.path.getsize(fn) - 12)//(8 + 4*nfield*ncell),))
    t = np.array(r["t"])
    fld = np.array(r["f"]).transpose(1, 0, 2)
    return t/3.15576e7, fld


def read_geometry(gdir):
    """element centres (x, y), group number per element, and group names (from geom_*.in.idx)"""
    g = sorted(glob.glob(os.path.join(gdir, "geom_*.in")))[0]
    a = np.loadtxt(g)
    x, y, grp = a[:, 0], a[:, 1], a[:, 7].astype(int)
    names = {}
    for k in sorted(set(grp)):
        names[k] = "megathrust" if k == 0 else f"splay{k}"
    idx = g + ".idx"
    if os.path.exists(idx):
        for line in open(idx):
            w = line.split()
            if len(w) >= 3 and not w[2].lstrip("-").isdigit():
                names[int(w[1])] = w[2]
    return x, y, grp, names


def events(rundir, t, merge_s=86400.0):
    """(i_before, i_after) series records around each event of rsf_events.dat (onsets and arrests
    at |v| = vel_event; an onset within merge_s seconds of the previous arrest belongs to the same
    event, as in compare_runs_2d.py). The records are taken from the series, so in an FD run, whose
    dynamic phases write no records, the event is the change between the records around its phase"""
    fn = os.path.join(rundir, "rsf_events.dat")
    ev = []
    if not os.path.exists(fn):
        return ev
    on = None
    last_off = None
    for line in open(fn):
        w = line.split()
        if not w or w[0].startswith("#"):
            continue
        ty, kind = float(w[1]), int(float(w[2]))
        if kind == 1:
            if ev and last_off is not None and (ty - last_off)*3.15576e7 < merge_s:
                on = ev.pop()[0]
            else:
                on = ty
        elif kind == -1 and on is not None:
            ev.append((on, ty))
            last_off = ty
            on = None
    out = []
    eps = 2e-10                                    # yr, 6 ms
    for (t0, t1) in ev:
        # eps: the records at the onset and the arrest themselves count, rsf_events.dat holds their times with 10 decimals only
        k0 = max(int(np.searchsorted(t, t0 + eps, side="right")) - 1, 0)
        k1 = min(int(np.searchsorted(t, t1 - eps)), len(t) - 1)
        out.append((k0, k1, t0))
    return out

def moment_weights(gdir, grp, mu):
    """weight of the slip of each element in the moment per unit length along strike [N/m], mu ds with the sign that counts
    slip in the sense of the initial shear stress of its fault (thrust) positive, so that splays of either dip direction add up"""
    ds = 2.0*np.loadtxt(sorted(glob.glob(os.path.join(gdir, "geom_*.in")))[0])[:, 5]
    tau0 = np.loadtxt(os.path.join(gdir, "rsf_ic.in"))[:, 0]
    w = np.zeros(len(grp))
    for g in set(grp):
        el = grp == g
        w[el] = mu*ds[el]*np.sign(np.sum(tau0[el]*ds[el]))
    return w


def main():
    p = argparse.ArgumentParser()
    p.add_argument("outdir")
    p.add_argument("--runs", nargs="*", default=None)
    p.add_argument("--dt_profile", type=float, default=50.0)
    p.add_argument("--title", default=None)
    a = p.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    runs = a.runs or [r for r in ("qd", "fd_mpi", "fd_omp") if os.path.exists(os.path.join(a.outdir, r, "rsf_series.bin"))]
    if not runs:
        sys.exit("no run with rsf_series.bin in " + a.outdir)
    x, y, grp, names = read_geometry(os.path.join(a.outdir, "geom"))
    depth = -y/1e3
    groups = sorted(set(grp))
    mt = np.where(grp == groups[0])[0]                 # the megathrust: the first group
    order = mt[np.argsort(depth[mt])]
    fig, ax = plt.subplots(3, len(runs), figsize=(6.5*len(runs), 13), squeeze=False)
    txt = []
    for c, r in enumerate(runs):
        t, f = read_series(os.path.join(a.outdir, r, "rsf_series.bin"))
        logv, slip = f[0], f[3]
        # 1. slip rate history on the megathrust
        a0 = ax[0, c]
        im = a0.pcolormesh(t, depth[order], logv[:, order].T, shading="nearest", cmap="viridis", vmin=-12, vmax=0)
        a0.invert_yaxis()
        a0.set_xlabel("time [yr]")
        a0.set_ylabel("megathrust depth [km]")
        a0.set_title(f"{r}: log10 slip rate [m/s]")
        fig.colorbar(im, ax=a0)
        # 2. cumulative slip profiles
        a1 = ax[1, c]
        tp = np.arange(t[0], t[-1], a.dt_profile)
        for tt in tp:
            k = np.searchsorted(t, tt)
            a1.plot(slip[min(k, len(t) - 1), order], depth[order], color="0.75", lw=0.6)
        ev = events(os.path.join(a.outdir, r), t)
        cols = plt.cm.plasma(np.linspace(0, 0.9, max(len(ev), 1)))
        for e, (k0, k1, te) in enumerate(ev):
            a1.plot(slip[k1, order], depth[order], color=cols[e], lw=1.2, label=f"{te:.1f} yr")
        a1.invert_yaxis()
        a1.set_xlabel("cumulative slip [m]")
        a1.set_ylabel("megathrust depth [km]")
        a1.set_title(f"{r}: every {a.dt_profile:g} yr (grey), after each event")
        if ev:
            a1.legend(fontsize=7, ncol=2)
        # 3. event slip by fault group
        a2 = ax[2, c]
        txt.append(f"{r}: {len(ev)} events")
        w = 0.8/max(len(groups), 1)
        for gi, g in enumerate(groups):
            el = np.where(grp == g)[0]
            ds = [float(np.mean(slip[k1, el] - slip[k0, el])) for (k0, k1, te) in ev]
            a2.bar(np.arange(len(ev)) + gi*w, ds, width=w, label=names.get(g, str(g)))
            txt.append(f"  {names.get(g, str(g)):12s} mean event slip [m]: " + " ".join(f"{d:7.3f}" for d in ds))
        a2.set_xticks(np.arange(len(ev)) + 0.4)
        a2.set_xticklabels([f"{te:.0f}" for (k0, k1, te) in ev], fontsize=7)
        a2.set_xlabel("event onset [yr]")
        a2.set_ylabel("mean slip in the event [m]")
        a2.set_title(f"{r}: slip by fault in each event")
        a2.legend(fontsize=7)
        txt.append("  event onsets [yr]: " + " ".join(f"{te:.3f}" for (k0, k1, te) in ev))
    fig.suptitle(a.title or os.path.basename(os.path.abspath(a.outdir)))
    fig.tight_layout()
    fig.savefig(os.path.join(a.outdir, "cycles.png"), dpi=130)
    open(os.path.join(a.outdir, "cycles.txt"), "w").write("\n".join(txt) + "\n")
    print("\n".join(txt))
    print("wrote", os.path.join(a.outdir, "cycles.png"))


if __name__ == "__main__":
    main()
