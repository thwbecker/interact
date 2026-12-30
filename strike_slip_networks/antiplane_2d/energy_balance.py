#!/usr/bin/env python3
"""
energy_balance.py [--progress F] [-o name] rundir ... [--two rundir ...]: slip deficit
at the first event after each full rupture against the slip deficit needed
for a full rupture, for the aging and the slip law (Cattania setup, si_*
runs; the finest cells win at each point, under-resolved runs are left out,
--progress as in plot_phase_diagram.py). --two adds runs with two state
variables from the directories that follow it, with dc and b those of the
one-state law they are matched to; they are drawn as squares in the
slip-law panel. ln(r) is for the first state variable there and not
comparable.

A stress-free crack from the depth W up to the depth h, below a free
surface, with slip S imposed at and below W has at its upper tip (antiplane,
exact, E = h/W, F the complete elliptic integral of the first kind)

    K = mu S/(pi W)^(1/2) f(E),  f = pi/(2 F((1-E^2)^(1/2)) (E (1-E^2))^(1/2))

f has its minimum 1.141 at h = 0.34 W. A rupture with fracture energy Gc =
K^2/(2 mu) can thus reach the surface if S exceeds

    S_c/dc = 0.876 (2 pi g W/L_b)^(1/2),  g = Gc/(b sigma dc), L_b = mu dc/(b sigma)

This is Cattania's (2019) eq. 3 with a free-surface factor of 0.62 instead of
the published 0.71. There is no fitted constant. The slip below W is not uniform in the runs and
the stress on the fault is not that after the previous rupture, see
tip_budget.py for the stress intensity with all terms.

S = vpl times the time since the full rupture. Only first events are used,
as later ones start from the stress left by a partial rupture.

g is measured at the surface cell (station top) in full ruptures: the
integral of (tau - tau_min) over slip from the stress peak to the stress
minimum tau_min of the event, i.e. the breakdown energy, median over up to
NEV events; kept in breakdown.npz in the directories of finished runs. For a
jump from steady state, g is about ln(r)^2/2 for the aging law and ln(r) for
the slip law, r = v theta_i/dc.

Writes <name>.txt and <name>.png (default energy_balance).
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import ellipk

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import antiplane as pa              # noqa: E402
import check_runs as cr             # noqa: E402

E0 = np.linspace(0.01, 0.99, 9801)
CF = 1.0 / (np.pi / (2 * ellipk(1 - E0 ** 2) * (E0 * (1 - E0 ** 2)) ** 0.5)).min()    # 0.876
NEV = 6
NTAIL = 20000000                    # bytes read from the end of a station file


def breakdown(d, p):
    """median g, ln(r) and peak log10 slip rate at the surface cell"""
    fn = os.path.join(d, "fltst_top.dat")
    if not os.path.exists(fn):
        return np.nan, np.nan, np.nan, 0
    with open(fn, "rb") as f:
        f.seek(0, 2)
        n = f.tell()
        f.seek(max(0, n - NTAIL))
        rows = [w.split() for w in f.read().decode(errors="ignore").splitlines()[1:-1]]
    x = np.array([[float(v) for v in w] for w in rows if len(w) == 6 and w[0] != "#"])
    if len(x) < 100:
        return np.nan, np.nan, np.nan, 0
    slip, lv, tau, th = x[:, 1], x[:, 2], x[:, 3] * 1e6, x[:, 5]
    fast = lv > -1.0
    st = np.flatnonzero(fast[1:] & ~fast[:-1]) + 1
    out = []
    last = -1e30
    for i in st[::-1]:
        if abs(x[i, 0] - last) < 3600.0:        # several crossings in one event
            continue
        last = x[i, 0]
        i0 = i
        while i0 > 0 and lv[i0] > -9.0:         # slip rate before the rupture arrives
            i0 -= 1
        i1 = i
        while i1 < len(x) - 1 and lv[i1] > -3.0:
            i1 += 1
        if i0 == 0 or i1 == len(x) - 1 or i1 - i0 < 20:
            continue
        ip = i0 + np.argmax(tau[i0:i1])
        im = ip + np.argmin(tau[ip:i1])
        if im - ip < 10:
            continue
        t, s = tau[ip:im + 1], slip[ip:im + 1]
        g = np.sum(0.5 * (t[1:] + t[:-1] - 2 * t[-1]) * np.diff(s))
        vmax = lv[ip:im + 1].max()
        out.append((g / (p["b"] * p["sigma"] * p["dc"]), (vmax + th[i0]) * np.log(10) - np.log(p["dc"]), vmax))
        if len(out) == NEV:
            break
    if not out:
        return np.nan, np.nan, np.nan, 0
    m = np.median(np.array(out), axis=0)
    return m[0], m[1], m[2], len(out)


def breakdown_cached(d, p, done):
    """breakdown(), kept in breakdown.npz for finished runs"""
    fn = os.path.join(d, "breakdown.npz")
    top = os.path.join(d, "fltst_top.dat")
    if done < 1.0 or not os.path.exists(top):
        return breakdown(d, p)
    if os.path.exists(fn) and os.path.getmtime(fn) >= os.path.getmtime(top):
        z = np.load(fn)
        if int(z["nev_max"]) == NEV:
            return float(z["g"]), float(z["lnr"]), float(z["vm"]), int(z["ne"])
    g, lnr, vm, ne = breakdown(d, p)
    np.savez(fn, g=g, lnr=lnr, vm=vm, ne=ne, nev_max=NEV)
    return g, lnr, vm, ne


def collect(dirs, progress, laws=("aging", "slip")):
    """{(law, b, a/b, W/L_inf): values} of the runs with at least three full ruptures; finished runs and the finest cells win.
    s1: plate motion [dc] from each full rupture to the next event, stop: that event is partial, l1: its length [W], x: W/L_b"""
    res = {}
    for rd in dirs:
        for d in cr.runs(rd):
            law = os.path.basename(d).split("_")[1]
            if law not in laws:
                continue
            c, _, fl = cr.resolution(d)
            p, k = pa.params(d), pa.run_key(d)
            if fl:
                continue
            if k in res and (res[k]["done"] >= 1.0, res[k]["cells"]) >= (pa.run_finished(d), c):
                continue
            done = 1.0
            if pa.run_finished(d):
                r = pa.analyze(d)[1]
            else:
                q = cr.in_progress(d, progress) if progress else None
                if q is None:
                    continue
                r, done = q[1], q[2]
            ln = r["ln"] / p["W"]
            full = pa.full_ruptures(p, r)
            on = r["on"][full]
            if len(on) < 3:
                continue
            i = np.flatnonzero(full[:-1])
            s1 = (r["on"][i + 1] - r["on"][i]) * pa.YR * p["vpl"] / p["dc"]
            stop = ~full[i + 1]
            p["sigma"] = pa.option(d, "-sigma_init")
            res[k] = dict(d=d, p=p, cells=c, done=done, x=p["W"] / p["Lb"], alpha=len(ln) / len(on),
                          S=np.diff(on).mean() * pa.YR * p["vpl"] / p["dc"],
                          s1=s1, stop=stop, l1=ln[i + 1])
    return res


def score(res, law):
    """runs in which the first events that stop (largest S) and those that
    break the whole fault (smallest S) lie on the expected side of S_c;
    without runs whose W is below 9 L_b, where nucleation fills the fault"""
    n, out = [0, 0, 0, 0], []
    for k in sorted(res):
        s = res[k]
        if k[0] != law or s["x"] < 9 or not np.isfinite(s["sc"]):
            continue
        q = s["s1"] / s["sc"]
        for j, sel, m in ((0, s["stop"], np.argmax), (2, ~s["stop"], np.argmin)):
            if sel.any():
                i = np.flatnonzero(sel)[m(q[sel])]
                ok = q[i] < 1 if j == 0 else q[i] > 1
                n[j] += ok
                n[j + 1] += 1
                if not ok:
                    out.append("#   b %.2f a/b %.3f W/Linf %g: S/S_c %.2f, rupture length %.2f W" % (k[1:] + (q[i], s["l1"][i])))
    return ["# %s law: S below S_c for %i of %i runs with first events that stop, above for %i of %i with first events that do not; exceptions:" %
            ((law,) + tuple(n))] + out


def table(res):
    """lines of <o>.txt; adds the breakdown work g and S_c to the values of each run"""
    lines = ["# S1: slip deficit at the first event after a full rupture [dc], largest that stops and smallest that breaks the whole fault"]
    lines.append("# %-5s %5s %6s %6s %7s %8s %6s %8s %8s %8s %6s %6s %6s %3s %5s" %
                 ("law", "b", "a/b", "W/Linf", "W/Lb", "S/dc", "alpha", "S1 stop", "S1 full", "S_c", "g", "ln(r)", "lgvmax", "nev", "done"))
    for k in sorted(res):
        s = res[k]
        s["g"], s["lnr"], s["vm"], s["ne"] = breakdown_cached(s["d"], s["p"], s["done"])
        s["sc"] = CF * (2 * np.pi * s["g"] * s["x"]) ** 0.5
        a, b = s["s1"][s["stop"]], s["s1"][~s["stop"]]
        lines.append("  %-5s %5.2f %6.3f %6g %7.1f %8.1f %6.2f %8.1f %8.1f %8.1f %6.1f %6.1f %6.2f %3i %5.2f" %
                     (k + (s["x"], s["S"], s["alpha"], a.max() if len(a) else np.nan, b.min() if len(b) else np.nan, s["sc"],
                           s["g"], s["lnr"], s["vm"], s["ne"], s["done"])))
    for law in pa.LAWS:
        if any(k[0] == law for k in res):
            lines += score(res, law)
    return lines


def plot(res, fn):
    """slip deficit over S_c against W/L_b for the aging and the slip law, and the breakdown work against ln(r)"""
    fig, ax = plt.subplots(1, 3, figsize=(16, 5))
    abs_all = sorted(set(k[2] for k in res))
    norm = matplotlib.colors.Normalize(min(abs_all), max(abs_all))
    for j, law in enumerate(("aging", "slip")):
        a = ax[j]
        a.axhline(1.0, color="k", lw=1.2)
        for k in sorted(res):
            if k[0] != law and not (law == "slip" and k[0] == "two"):
                continue
            s = res[k]
            col = plt.cm.plasma(norm(k[2]))
            for sel, fc in ((~s["stop"], "none"), (s["stop"], col)):
                q = np.unique(np.round(s["s1"][sel] / s["sc"], 2))
                a.plot(np.full(len(q), s["x"]), q, "s" if k[0] == "two" else "o" if k[1] == 0.02 else "D", ms=6, mfc=fc, mec=col,
                       mew=1.4, alpha=1.0 if s["done"] == 1.0 else 0.55)
        a.set(xscale="log", yscale="log", xlim=(0.7, 800), ylim=(0.015, 12), xlabel="W/L$_b$",
              ylabel="slip deficit at first event after a full rupture / S$_c$")
        a.set_title("%s law (open: breaks the whole fault, filled: stops)" % law, fontsize=10)
        g = np.array([(s["lnr"], s["g"], k[2]) for k, s in res.items() if k[0] == law and np.isfinite(s["g"])])
        if len(g):
            ax[2].scatter(g[:, 0], g[:, 1], c=g[:, 2], cmap=plt.cm.plasma, norm=norm, marker="os"[j], s=26,
                          edgecolor="k", lw=0.4, label=law + " law")
    xx = np.linspace(10, 40, 50)
    ax[2].plot(xx, 0.5 * xx ** 2, "k-", lw=1, label="ln(r)$^2$/2")
    ax[2].plot(xx, xx, "k--", lw=1, label="ln(r)")
    ax[2].set(yscale="log", xlabel="ln(r), r = v$_{max}$ $\\theta_i$/d_c, surface cell", ylabel="breakdown energy / (b $\\sigma$ d_c)")
    ax[2].legend(fontsize=8)
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=plt.cm.plasma), ax=ax, fraction=0.02, label="a/b")
    fig.savefig(fn, dpi=140, bbox_inches="tight")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("dirs", nargs="+", help="directories with the runs with one state variable")
    p.add_argument("--two", nargs="+", metavar="dir", default=[], help="directories with the runs with two state variables")
    p.add_argument("--progress", type=float, metavar="F", help="also unfinished runs that have covered this fraction")
    p.add_argument("-o", default="energy_balance", metavar="name", help="output files (default energy_balance)")
    a = p.parse_args()
    res = {**collect(a.dirs, a.progress), **collect(a.two, a.progress, ("two",))}
    if not res:
        sys.exit("no runs found, nothing written")
    lines = table(res)
    plot(res, a.o + ".png")
    open(a.o + ".txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
