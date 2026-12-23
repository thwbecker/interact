#!/usr/bin/env python3
"""
energy_balance.py [--progress F] [-o name] rundir ... [--two rundir ...]: slip deficit
accumulated between full ruptures against fault width, and breakdown
energy of the full ruptures, for the aging and the slip law (Cattania
setup, si_* runs; the finest cells win at each point, under-resolved runs
are left out, --progress as in plot_phase_diagram.py). --two adds runs with
two state variables from the directories that follow it, with dc and b those
of the one-state law they are matched to; they are listed in <name>.txt
and drawn as squares in the slip-law panel. ln(r) is for the first state
variable there and not comparable.

A strip locked to width W and loaded by slip S below it has at its lower
edge a stress intensity K = mu S/(pi W)^(1/2) (antiplane, free surface, S
uniform below W), so a rupture with fracture energy Gc crosses it if

    S/dc > C (W/L_b)^(1/2),   C = c (2 pi g)^(1/2),   g = Gc/(b sigma dc)

with L_b = mu dc/(b sigma). This is Cattania's (2019) eq. 3 with her factor
0.71 for the free surface and Kc^2 = 2 mu Gc: S = 0.71 (2 pi W)^(1/2) Kc/mu
gives c = 0.71 2^(1/2) = 1.00. She sets the stress intensity from a uniform
stress change to zero there. With a resisting stress dtau = k (b - a) sigma
kept instead (K = dtau (pi W)^(1/2), crack from a free surface) it is

    S/dc = (2 pi g W/L_b)^(1/2) + k (1 - a/b) pi W/L_b

and <name>.txt lists the k that each onset interval allows, with the g of
the largest W below the onset. k is a fit, dtau is not measured. For a jump from steady state, g is about ln(r)^2/2
for the aging law and ln(r) for the slip law, r = v theta_i/dc.

S = vpl times the mean interval between full ruptures. In runs with full
ruptures only, S is what the nucleation at the lower edge needs; partial
ruptures are expected where this is less than C (W/L_b)^(1/2).

g is measured at the surface cell (station top) in full ruptures: the
integral of (tau - tau_min) over slip from the stress peak to the stress
minimum tau_min of the event, i.e. the breakdown energy, median over up to
NEV events; kept in breakdown.npz in the directories of finished runs.

Writes <name>.txt and <name>.png (default energy_balance).
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_runs as cr             # noqa: E402
import plot_antiplane as pa         # noqa: E402
import plot_phase_diagram as pd     # noqa: E402

YR = 365.25 * 86400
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
    res = {}
    for rd in dirs:
        for d in cr.runs(rd):
            law = os.path.basename(d).split("_")[1]
            if law not in laws:
                continue
            c, _, fl = cr.resolution(d)
            p = pa.params(d)
            k = (law, p["b"], round(p["a"] / p["b"], 3), p["X"])
            if fl or (k in res and res[k]["cells"] >= c):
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
            on = r["on"][ln >= 0.9]
            if len(on) < 3:
                continue
            p["sigma"] = cr.option(d, "-sigma_init")
            res[k] = dict(d=d, p=p, cells=c, done=done, x=p["W"] / p["Lb"], alpha=len(ln) / len(on),
                          S=np.diff(on).mean() * YR * p["vpl"] / p["dc"])
    return res


def constant(res, law):
    """range of C from the runs with full ruptures only (largest W of each
    a/b that has partial ruptures at a larger W) and from the next W, with
    the slip deficit of the former"""
    lo, hi = {}, {}
    for b, ab in sorted(set(k[1:3] for k in res if k[0] == law)):
        ks = sorted(k for k in res if k[:3] == (law, b, ab))
        first = next((i for i, k in enumerate(ks) if res[k]["alpha"] > 1.05), None)
        if first:
            s = res[ks[first - 1]]
            hi[(b, ab)] = s["S"] / s["x"] ** 0.5
            lo[(b, ab)] = s["S"] / res[ks[first]]["x"] ** 0.5
    return lo, hi


def stress_term(res, law):
    """for each a/b the range of k (see above) from the largest W with full
    ruptures only (upper bound) and the next W, with S and g of the former
    (lower bound, None without partial ruptures)"""
    out = {}
    for b, ab in sorted(set(k[1:3] for k in res if k[0] == law)):
        ks = sorted(k for k in res if k[:3] == (law, b, ab))
        first = next((i for i, k in enumerate(ks) if res[k]["alpha"] > 1.05), None)
        if first == 0:
            continue
        s = res[ks[first - 1 if first else -1]]
        x = [s["x"], res[ks[first]]["x"] if first else None]
        q = [None if v is None else (s["S"] - (2 * np.pi * s["g"] * v) ** 0.5) / (np.pi * v * (1 - ab)) for v in x]
        out[(b, ab)] = (q[1], q[0], (2 * np.pi * s["g"]) ** 0.5)
    return out


def main():
    args = sys.argv[1:]
    if "-h" in args or "--help" in args:
        sys.exit(__doc__)
    progress, out = None, "energy_balance"
    if "--progress" in args:
        i = args.index("--progress")
        progress = float(args[i + 1])
        del args[i:i + 2]
    if "-o" in args:
        i = args.index("-o")
        out = args[i + 1]
        del args[i:i + 2]
    two = pd.two_dirs(args)
    if not args:
        sys.exit(__doc__)
    res = collect(args, progress)
    if two:
        res.update(collect(two, progress, ("two",)))
    if not res:
        sys.exit("no runs found, nothing written")
    lines = ["# %-5s %5s %6s %6s %7s %8s %6s %9s %6s %6s %6s %3s %5s" %
             ("law", "b", "a/b", "W/Linf", "W/Lb", "S/dc", "alpha", "S/dc/sqrt", "g", "ln(r)", "lgvmax", "nev", "done")]
    for k in sorted(res):
        s = res[k]
        s["g"], s["lnr"], s["vm"], s["ne"] = breakdown_cached(s["d"], s["p"], s["done"])
        lines.append("  %-5s %5.2f %6.3f %6g %7.1f %8.1f %6.2f %9.1f %6.1f %6.1f %6.2f %3i %5.2f" %
                     (k + (s["x"], s["S"], s["alpha"], s["S"] / s["x"] ** 0.5, s["g"], s["lnr"], s["vm"], s["ne"], s["done"])))
    for law in ("aging", "slip", "two"):
        for (b, ab), (k1, k2, cg) in stress_term(res, law).items():
            lines.append("# %-5s b %.2f a/b %.3f: C from g %5.1f, k %s%.2f" %
                         (law, b, ab, cg, "below " if k1 is None else "%.2f to " % k1, k2))
    fig, ax = plt.subplots(1, 3, figsize=(16, 5))
    abs_all = sorted(set(k[2] for k in res))
    norm = matplotlib.colors.Normalize(min(abs_all), max(abs_all))
    lo, hi = constant(res, "two")
    if lo:
        lines.append("# two state variables: C between %s (onset intervals)" % " ".join("%.1f-%.1f" % (lo[q], hi[q]) for q in lo))
    for j, law in enumerate(("aging", "slip")):
        lo, hi = constant(res, law)
        a = ax[j]
        if lo:
            c1, c2 = max(lo.values()), min(hi.values())
            lines.append("# %s law: C between %s (onset intervals), all contain %.1f to %.1f%s" %
                         (law, " ".join("%.1f-%.1f" % (lo[q], hi[q]) for q in lo), c1, c2, "" if c1 <= c2 else " (no overlap)"))
            c0 = 0.5 * (c1 + c2)
            xx = np.array([1.0, 1000.0])
            a.plot(xx, c0 * xx ** 0.5, "k-", lw=1.2, label="%.0f (W/L_b)$^{1/2}$" % c0)
        for k in sorted(res):
            if k[0] != law and not (law == "slip" and k[0] == "two"):
                continue
            s = res[k]
            col = plt.cm.plasma(norm(k[2]))
            part = s["alpha"] > 1.05
            a.plot(s["x"], s["S"], "s" if k[0] == "two" else "o" if k[1] == 0.02 else "D", ms=6, mfc=col if part else "none", mec=col, mew=1.4,
                   alpha=1.0 if s["done"] == 1.0 else 0.55)
        a.set_xscale("log")
        a.set_yscale("log")
        a.set_xlim(0.7, 800)
        a.set_ylim(25, 2500)
        a.set_xlabel("W/L_b")
        a.set_ylabel("slip deficit between full ruptures, S/d_c")
        a.set_title("%s law (open: full ruptures only, filled: with partial)" % law, fontsize=10)
        a.legend(loc="upper left", fontsize=9)
        g = [(s["lnr"], s["g"], k[2]) for k, s in res.items() if k[0] == law and np.isfinite(s["g"])]
        if g:
            g = np.array(g)
            ax[2].scatter(g[:, 0], g[:, 1], c=g[:, 2], cmap=plt.cm.plasma, norm=norm, marker="os"[j], s=26,
                          edgecolor="k", lw=0.4, label=law + " law")
    xx = np.linspace(10, 40, 50)
    ax[2].plot(xx, 0.5 * xx ** 2, "k-", lw=1, label="ln(r)$^2$/2")
    ax[2].plot(xx, xx, "k--", lw=1, label="ln(r)")
    ax[2].set_yscale("log")
    ax[2].set_xlabel("ln(r), r = v$_{max}$ $\\theta_i$/d_c, surface cell")
    ax[2].set_ylabel("breakdown energy / (b $\\sigma$ d_c)")
    ax[2].legend(fontsize=8)
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=plt.cm.plasma), ax=ax, fraction=0.02, label="a/b")
    fig.savefig(out + ".png", dpi=140, bbox_inches="tight")
    open(out + ".txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
