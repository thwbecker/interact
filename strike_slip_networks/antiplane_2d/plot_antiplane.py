#!/usr/bin/env python3
"""
plot_antiplane.py [rundir]: analysis of the 2-D antiplane runs of
run_antiplane_sweep (directories <model>_<law>_X<X>)

Events from rsf_catalog.dat (threshold 1e-3 m/s); events starting within
one hour of the end of the previous one are merged (this absorbs the
slip-rate bursts at the fault ends after large slip-law events and the
brief threshold crossings about a minute before some events); the first quarter of each
run is discarded. Rupture length = number of cells above the threshold
times the cell size; full rupture: slips the surface cell by more than
SURF_DC dc (runs of the Cattania setup with a surface station), otherwise
at least 0.9 W (or 0.9 times the longest event if none reaches W, e.g. at
a 0.1 m/s threshold). The nucleation point
of an event is the cell of maximum slip rate in the first series record
after onset with max |v| above 1e-3 m/s, given as position along the
velocity-weakening part (0 = top or one end, 1 = bottom or other end).

Writes antiplane_bifurcation.png (interevent time / mean and rupture
length / W against X), antiplane_nucleation.png (nucleation position
against X), antiplane_summary.png (events per full-rupture cycle, CV,
fraction of central nucleation), antiplane_spacetime.png and
antiplane_summary.txt.

X is W/hc for Wu & Chen (2014), with their boundaries at W/h* = 1.2, 5.5,
33, 105, i.e. W/hc = 2.4, 11, 66, 210 for b/a = 2, and W/L_inf for
Cattania (2019), with her estimate alpha = 0.45 (W/L_inf)^1/2 and onset
of partial ruptures at W/L_inf = 5 +- 2.
"""
import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import warnings

import numpy as np

YR = 365.25 * 86400.0
SETS = (("wuchen", "aging", "Wu & Chen model A, aging"), ("wuchen", "slip", "Wu & Chen model A, slip law"),
        ("cattania", "aging", "Cattania (2019), aging"), ("cattania", "slip", "Cattania (2019), slip law"))
COL = {"aging": "C0", "slip": "C3"}
# surface slip [dc] above which a rupture has reached the surface; of 27941
# events 5350 slip the surface by up to 1 dc, none by 1 to 10 dc
SURF_DC = 5.0


def params(d):
    w = open(os.path.join(d, "params.txt")).read().split()
    return {w[i]: (w[i + 1] if w[i] in ("model", "law") else float(w[i + 1])) for i in range(0, len(w) - 1, 2)}


def read_series(d, nc):
    # memory-mapped: the series of the larger runs do not fit in memory
    fn = os.path.join(d, "series.bin")
    h = np.fromfile(fn, "<i4", 3)
    rec = np.dtype([("t", "<f8"), ("f", "<f4", (h[2], h[1]))])
    nrec = (os.path.getsize(fn) - 12) // rec.itemsize      # whole records only
    s = np.memmap(fn, dtype=rec, mode="r", offset=12, shape=(nrec,))
    return np.array(s["t"]) / YR, s["f"][:, 0, :]


def run_finished(d):
    """True if rsf_solve.log ends with the /usr/bin/time line of a run that
    exited normally (a failed or killed run also gets a "wall" line, after
    "Command exited with non-zero status" or "Command terminated by signal")"""
    try:
        tail = open(os.path.join(d, "rsf_solve.log")).read().splitlines()[-3:]
    except OSError:
        return False
    if not tail or not tail[-1].startswith("wall"):
        return False
    return not any("non-zero status" in t or "terminated by signal" in t for t in tail)


def read_monitor(d, cols=(2, 4)):
    """columns of rsf_monitor.dat (default time [yr], log10 max slip rate),
    skipping comment lines and lines cut off when a run was interrupted
    (on restart the marker is appended to the cut line)"""
    fn = os.path.join(d, "rsf_monitor.dat")
    with open(fn) as f:
        nf = None
        for line in f:
            if not line.startswith("#"):
                nf = len(line.split())
                break
    def good(f):
        for line in f:
            w = line.split()
            if len(w) == nf and "#" not in line:
                yield line
    with open(fn) as f:
        return np.loadtxt(good(f), usecols=cols, ndmin=2)


def analyze(d):
    """events, rupture lengths and nucleation points of one run; cached in
    events.npz in the run directory, so that series.bin can be removed
    afterwards to save space"""
    cache = os.path.join(d, "events.npz")
    newest = max(os.path.getmtime(os.path.join(d, f)) for f in ("series.bin", "rsf_catalog.dat")
                 if os.path.exists(os.path.join(d, f)))
    if os.path.exists(cache) and os.path.getmtime(cache) >= newest:
        z = np.load(cache)
        p, r = params(d), dict(on=z["on"], ln=z["ln"], nuc=z["nuc"])
        if "us" in z:
            r["us"] = z["us"]
            return p, r
        r["us"] = surface_slip(d, p, r["on"])   # cache of an older version
    else:
        p, r = _analyze(d)
    # written under another name first: several scripts may read the cache
    tmp = "%s.%i.tmp.npz" % (cache[:-4], os.getpid())
    np.savez(tmp, on=r["on"], ln=r["ln"], nuc=r["nuc"], us=r["us"])
    os.replace(tmp, cache)
    return p, r


def surface_slip(d, p, on):
    """slip [dc] of the surface cell in each of the merged events starting at
    on, from one hour before onset to one hour after the last arrest; nan
    without a surface station or if the setup has no free surface"""
    us = np.full(len(on), np.nan)
    fn = os.path.join(d, "fltst_top.dat")
    if len(on) == 0 or p["model"] != "cattania" or not os.path.exists(fn):
        return us
    c = np.loadtxt(os.path.join(d, "rsf_catalog.dat"), ndmin=2)
    t, u = np.loadtxt(fn, usecols=(0, 1), unpack=True, ndmin=2)
    nxt = np.append(on[1:], np.inf)
    for i in range(len(on)):
        end = c[(c[:, 1] >= on[i]) & (c[:, 1] < nxt[i]), 2].max()
        us[i] = np.interp(end * YR + 3600.0, t, u) - np.interp(on[i] * YR - 3600.0, t, u)
    return us / p["dc"]


def full_ruptures(p, r):
    """True for each event that breaks the whole fault: it slips the surface
    cell by more than SURF_DC; where that is not known, its length is at
    least 0.9 W, or 0.9 times the longest event if no event reaches W (at a
    high catalog threshold such as 0.1 m/s the length above the threshold can
    be shorter than the slipping region)"""
    ln = r["ln"]
    us = r.get("us")
    if len(ln) == 0:
        return np.zeros(0, bool)
    if us is not None and np.all(np.isfinite(us)):
        return us > SURF_DC
    return ln >= 0.9 * min(p["W"], ln.max())


def _analyze(d):
    p = params(d)
    with warnings.catch_warnings():     # runs without events have an empty catalog
        warnings.simplefilter("ignore", UserWarning)
        c = np.loadtxt(os.path.join(d, "rsf_catalog.dat"), ndmin=2)
    tmax = float(open(os.path.join(d, "rsf_solve.log")).read().split("stop ")[1].split()[0]) \
        if "stop " in open(os.path.join(d, "rsf_solve.log")).read() else None
    have_series = os.path.exists(os.path.join(d, "series.bin"))
    if have_series:
        t, lv = read_series(d, int(p["nvw"] + p["nvs"]))
    else:                               # run without series: events from the catalog only
        t, lv = read_monitor(d, (2,))[:, 0], None
    if tmax is None:
        tmax = t[-1]
    if c.size == 0:
        return p, dict(on=np.zeros(0), ln=np.zeros(0), nuc=np.zeros(0), us=np.zeros(0))
    on, ar, nc = c[:, 1], c[:, 2], c[:, 4]
    mon, mln, last = [], [], -1e30
    for i in range(len(on)):
        if mon and (on[i] - last) * YR < 3600.0:
            mln[-1] = max(mln[-1], nc[i] * p["ds"])
            last = max(last, ar[i])
            continue
        mon.append(on[i])
        mln.append(nc[i] * p["ds"])
        last = ar[i]
    mon, mln = np.array(mon), np.array(mln)
    keep = mon >= 0.25 * t[-1]
    mon, mln = mon[keep], mln[keep]
    us = surface_slip(d, p, mon)
    nvw = int(p["nvw"])
    nuc = []
    if lv is None:
        return p, dict(on=mon, ln=mln, nuc=np.full(len(mon), np.nan), us=us)
    for t0 in mon:
        i = np.searchsorted(t, t0 - 1e-12)
        while i < len(t) and np.max(lv[i]) < -3:
            i += 1
        nuc.append((np.argmax(lv[i][:nvw]) + 0.5) / nvw if i < len(t) else np.nan)
    return p, dict(on=mon, ln=mln, nuc=np.array(nuc), us=us, t=t, lv=lv)


def n_lengths(ln, scale, gap=0.05):
    """number of distinct rupture lengths: sorted lengths / scale split
    where neighbours differ by more than gap"""
    if len(ln) == 0:
        return 0
    v = np.sort(np.asarray(ln) / scale)
    return 1 + int(np.sum(np.diff(v) > gap))


def repeat_period(on, ln, scale, tol=0.01, pmax=16):
    """smallest p such that, over the second half of the sequence (at least
    3 p values), interevent times repeat after p events to tol times their
    mean and rupture lengths to tol times scale; 0 if no such p <= pmax"""
    dt = np.diff(on)
    ln = np.asarray(ln)[:-1]
    for per in range(1, pmax + 1):
        m = max(3 * per, len(dt) // 2)
        if len(dt) < m + per:
            return 0
        a, b = dt[-m - per:-per], dt[-m:]
        c, d = ln[-m - per:-per], ln[-m:]
        if np.max(np.abs(b - a)) <= tol * dt.mean() and np.max(np.abs(d - c)) <= tol * scale:
            return per
    return 0


def stats(p, r):
    on, ln = r["on"], r["ln"]
    full = full_ruptures(p, r)
    s = dict(n=len(on), nfull=int(full.sum()), alpha=np.nan, cv=np.nan, cvfull=np.nan,
             ffull=full.mean() if len(on) else np.nan,
             fcenter=np.mean(np.abs(r["nuc"] - 0.5) < 0.25) if len(on) else np.nan)
    if len(on) > 2:
        dt = np.diff(on)
        s["cv"] = dt.std(ddof=1) / dt.mean()
    if full.sum() > 2:
        s["cvfull"] = np.diff(on[full]).std(ddof=1) / np.diff(on[full]).mean()
        s["alpha"] = len(on) / full.sum()
    # distinct rupture lengths and repeat period of the event sequence,
    # lengths relative to W or the longest event if none reaches W
    scale = min(p["W"], ln.max()) if len(ln) else p["W"]
    s["nlen"] = n_lengths(ln, scale)
    s["period"] = repeat_period(on, ln, scale) if len(on) > 3 else 0
    return s


def main():
    rd = sys.argv[1] if len(sys.argv) > 1 else "."
    res = {}
    for d in sorted(glob.glob(os.path.join(rd, "*_X*"))):
        if not os.path.exists(os.path.join(d, "rsf_catalog.dat")):
            continue
        if not run_finished(d):
            continue                    # run not finished or failed
        p, r = analyze(d)
        res[(p["model"], p["law"], p["X"])] = (p, r, stats(p, r))
    lines = ["%-9s %-6s %6s %6s %5s %6s %6s %6s %6s %6s" % ("model", "law", "X", "events", "full", "alpha", "CV",
                                                          "CVfull", "f_full", "f_cent")]
    for k in sorted(res):
        s = res[k][2]
        lines.append("%-9s %-6s %6.1f %6i %5i %6.2f %6.3f %6.3f %6.2f %6.2f" % (k[0], k[1], k[2], s["n"], s["nfull"],
                     s["alpha"], s["cv"], s["cvfull"], s["ffull"], s["fcenter"]))
    open(os.path.join(rd, "antiplane_summary.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    rng = np.random.default_rng(1)

    def bounds(a, model):
        xb = (2.4, 11, 66, 210) if model == "wuchen" else (3, 5, 7)
        for x in xb:
            a.axvline(x, color="0.8", ls=":" if model == "wuchen" else "--", lw=1)

    # bifurcation diagrams
    fig, ax = plt.subplots(2, 4, figsize=(18, 7), sharey="row")
    for j, (model, law, lab) in enumerate(SETS):
        for k in [k for k in res if k[0] == model and k[1] == law]:
            p, r, s = res[k]
            if len(r["on"]) < 3:
                continue
            dt = np.diff(r["on"])
            ax[0, j].plot(k[2] * np.exp(rng.uniform(-0.06, 0.06, len(dt))), dt / dt.mean(), ".", ms=3,
                          color=COL[law], alpha=0.6)
            ax[1, j].plot(k[2] * np.exp(rng.uniform(-0.06, 0.06, len(r["ln"]))), r["ln"] / p["W"], ".", ms=3,
                          color=COL[law], alpha=0.6)
        for i in range(2):
            ax[i, j].set_xscale("log")
            ax[i, j].set_yscale("log")
            bounds(ax[i, j], model)
        ax[0, j].set_title(lab, fontsize=9)
        ax[1, j].set_xlabel("W/hc" if model == "wuchen" else "W/L_inf")
    ax[0, 0].set_ylabel("interevent time / mean")
    ax[1, 0].set_ylabel("rupture length / W")
    fig.text(0.01, 0.005, "dotted: Wu & Chen boundaries (W/hc 2.4, 11, 66, 210); dashed: Cattania onset of partial "
             "ruptures (W/L_inf 5 +- 2)", fontsize=8, color="0.4")
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(os.path.join(rd, "antiplane_bifurcation.png"), dpi=130)

    # nucleation position
    fig, ax = plt.subplots(1, 4, figsize=(18, 3.6), sharey=True)
    for j, (model, law, lab) in enumerate(SETS):
        for k in [k for k in res if k[0] == model and k[1] == law]:
            p, r, s = res[k]
            full = r["ln"] >= 0.9 * p["W"]
            xj = k[2] * np.exp(rng.uniform(-0.06, 0.06, len(r["nuc"])))
            ax[j].plot(xj[full], r["nuc"][full], "o", ms=3, mfc="none", color=COL[law])
            ax[j].plot(xj[~full], r["nuc"][~full], ".", ms=3, color="k")
        ax[j].set_xscale("log")
        bounds(ax[j], model)
        ax[j].set_title(lab, fontsize=9)
        ax[j].set_xlabel("W/hc" if model == "wuchen" else "W/L_inf")
    ax[0].set_ylabel("nucleation position / W\n(open: full ruptures, dots: partial)")
    fig.tight_layout()
    fig.savefig(os.path.join(rd, "antiplane_nucleation.png"), dpi=130)

    # summary
    fig, ax = plt.subplots(1, 2, figsize=(12, 4))
    for j, model in enumerate(("wuchen", "cattania")):
        for law in ("aging", "slip"):
            ks = sorted(k for k in res if k[0] == model and k[1] == law)
            ax[j].plot([k[2] for k in ks], [res[k][2]["alpha"] for k in ks], "o-", color=COL[law],
                       label="%s law, events per cycle" % law)
            ax[j].plot([k[2] for k in ks], [res[k][2]["cv"] + 1 for k in ks], "s--", color=COL[law], mfc="none",
                       label="%s law, 1 + CV" % law)
        if model == "cattania":
            xx = np.logspace(0, 2, 50)
            ax[j].plot(xx, np.maximum(1, 0.45 * np.sqrt(xx)), "k-", lw=1, label="Cattania: 0.45 (W/L_inf)^1/2")
        bounds(ax[j], model)
        ax[j].set_xscale("log")
        ax[j].set_yscale("log")
        ax[j].set_xlabel("W/hc" if model == "wuchen" else "W/L_inf")
        ax[j].set_title("Wu & Chen (2014) model A" if model == "wuchen" else "Cattania (2019)", fontsize=10)
        ax[j].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(rd, "antiplane_summary.png"), dpi=130)

    # space-time for the largest X of each set
    fig, ax = plt.subplots(1, 4, figsize=(18, 3.8))
    for j, (model, law, lab) in enumerate(SETS):
        ks = sorted(k for k in res if k[0] == model and k[1] == law)
        if not ks:
            ax[j].axis("off")
            continue
        p, r, s = res[ks[-1]]
        if "lv" not in r:               # from the events cache, series removed
            ax[j].axis("off")
            continue
        lv = r["lv"]
        w = slice(max(0, len(lv) - 4000), len(lv), max(1, len(lv[-4000:]) // 2000))
        im = ax[j].pcolormesh(np.arange(lv[w].shape[0]), (np.arange(lv.shape[1]) + 0.5) * p["ds"], lv[w].T,
                              cmap="magma", vmin=-12, vmax=0, shading="nearest", rasterized=True)
        ax[j].invert_yaxis()
        ax[j].axhline(p["W"], color="w", lw=0.5, ls="--")
        ax[j].set_title("%s, X %g (last 4000 records)" % (lab, ks[-1][2]), fontsize=8)
        ax[j].set_ylabel("position along fault [m]")
    fig.colorbar(im, ax=ax, fraction=0.02, label="log10 V [m/s]")
    fig.savefig(os.path.join(rd, "antiplane_spacetime.png"), dpi=120, bbox_inches="tight")


if __name__ == "__main__":
    main()
