#!/usr/bin/env python3
"""
first_events.py: every first event after a full rupture, for the runs of the onset maps (a - b 0.005 in the creeping
part, b 0.02 and 0.01) and of creep_test.py (0.0015, 0.015), and the onset with two rules for a partial sequence.

Plate motion runs from the end of the full rupture (slip rate below 0.1 m/s everywhere) to the onset of the next event, over
S_c (energy_balance.py). As in plot_phase_diagram.py the finished run with the finest cells is used at each point, under-resolved
runs are left out, and the first quarter of each run is discarded. Full: surface slip above 5 dc.

Two rules: (N) more than 1.05 events per full rupture, as in the maps and the benchmark; (any) at least one partial rupture.

For a - b 0.0015 and 0.015 S_c is interpolated in W from the runs with 0.005 (g of the creeping part not varied): marked "i".

S_top: slip of the first creeping cell in the same interval. S_n: Cattania (2019) eq. 2 with L_n of onset_theory.py, only at the
a/b where L_n was measured.

Writes first_events.txt, first_events.png and first_events.npz (all events).
"""
import glob
import os
import sys
import warnings
from multiprocessing import Pool

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.simplefilter("ignore")
import check_runs as cr             # noqa: E402
import plot_antiplane as pa         # noqa: E402

ONE = "slip_space aging_half creep_aging_0.005 slip_conv slip_half slip_conv_h slip_x512 slip_fine_h slip_fine_k creep_slip_0.005 slip_fine_i slip_fine_j slip_fine_l review_slip".split()
TWO = "two_r0.2 two_matched two_grid two_fine_h two_fine_i two_fine_j two_fine_l review_two".split()
VS = {"0.0015": "creep_aging_0.0015 creep_slip_0.0015 creep_fine_0.0015".split(),
      "0.015": "creep_aging_0.015 creep_slip_0.015 creep_fine_0.015".split()}
LN = {("aging", 0.2): 2.1, ("aging", 0.3): 2.9, ("aging", 0.5): 4.2, ("aging", 0.625): 7.2, ("aging", 0.75): 16.0, ("aging", 0.875): 53.0,
      ("slip", 0.2): 1.9, ("slip", 0.3): 2.5, ("slip", 0.5): 5.7, ("slip", 0.625): 8.1, ("slip", 0.75): 16.0, ("slip", 0.875): 48.0}


def one(z):
    """events(), kept in first_events.npz in the run directory"""
    key, d = z
    fn, cat = os.path.join(d, "first_events.npz"), os.path.join(d, "rsf_catalog.dat")
    if os.path.exists(fn) and os.path.getmtime(fn) >= os.path.getmtime(cat):
        r = {k: v for k, v in np.load(fn).items()}
        return key, d, dict(r, n=int(r["n"]), nf=int(r["nf"]), nl=int(r["nl"])) if "n" in r else None
    r = events(d)
    np.savez(fn, **(r or {}))
    return key, d, r


def events(d):
    """events of one run after the first quarter: counts and the first events after full ruptures"""
    p = pa.params(d)
    c = np.loadtxt(os.path.join(d, "rsf_catalog.dat"), ndmin=2)
    if c.size == 0:
        return None
    on, en, ln = [], [], []
    for r in c:
        if on and (r[1] - en[-1]) * pa.YR < 3600.0:
            en[-1] = max(en[-1], r[2])
            ln[-1] = max(ln[-1], r[4] * p["ds"])
            continue
        on.append(r[1])
        en.append(r[2])
        ln.append(r[4] * p["ds"])
    on, en, ln = np.array(on), np.array(en), np.array(ln)
    us = pa.surface_slip(d, p, on)
    full = pa.full_ruptures(p, dict(ln=ln, us=us))
    m = pa.read_monitor(d, (2,))
    keep = on >= 0.25 * m[-1, 0]
    i = np.arange(1, len(on))
    i = i[keep[i] & full[i - 1]]
    S = (on[i] - en[i - 1]) * pa.YR * p["vpl"] / p["dc"]
    S0 = (on[i] - on[i - 1]) * pa.YR * p["vpl"] / p["dc"]
    fn = os.path.join(d, "fltst_load.dat")
    top = np.full(len(i), np.nan)
    if os.path.exists(fn):
        t, u = np.loadtxt(fn, usecols=(0, 1), unpack=True, comments="#")
        top = (np.interp(on[i] * pa.YR, t, u) - np.interp(en[i - 1] * pa.YR, t, u)) / p["dc"]
    return dict(n=int(keep.sum()), nf=int(full[keep].sum()), nl=int((ln[keep] >= 0.9 * p["W"]).sum()), S=S, S0=S0,
                        top=top, full=full[i], ln=ln[i] / p["W"])


def pick(dirs, laws):
    """finished, resolved run with the finest cells at each point"""
    best = {}
    for rd in dirs:
        for d in cr.runs(rd):
            nm = os.path.basename(d)
            law = nm.split("_")[1]
            if law not in laws or not pa.run_finished(d) or not os.path.exists(os.path.join(d, "rsf_catalog.dat")):
                continue
            cells, _, fl = cr.resolution(d)
            if fl:
                continue
            k = (law, float(nm.split("_b")[1].split("_ab")[0]), float(nm.split("_ab")[1].split("_X")[0]), float(nm.split("_X")[1]))
            if k not in best or cells > best[k][0]:
                best[k] = (cells, d)
    return {k: v[1] for k, v in best.items()}


def bracket(R, sel, rule):
    x = sorted((k[4], R[k]) for k in R if k[:4] == sel and R[k] is not None)
    part = [w for w, r in x if (r["nf"] > 0 and r["n"] > 0) and (r["n"] / r["nf"] > 1.05 if rule == "N" else r["n"] > r["nf"])]
    fu = [w for w, r in x if r["n"] and r["n"] == r["nf"] or (rule == "N" and r["nf"] and r["n"] / r["nf"] <= 1.05)]
    fu = [w for w in fu if not part or w < part[0]]
    return fu[-1] if fu else None, part[0] if part else None


def main():
    J = [(("0.005",) + k, d) for k, d in {**pick(ONE, ("aging", "slip")), **pick(TWO, ("two",))}.items()]
    for vs, dirs in VS.items():
        J += [((vs,) + k, d) for k, d in pick(dirs, ("aging", "slip")).items()]
    J.sort(key=lambda z: -os.path.getsize(os.path.join(z[1], "fltst_top.dat")) if os.path.exists(os.path.join(z[1], "fltst_top.dat")) else 0)
    R, D = {}, {}
    with Pool(32) as P:
        for k, d, r in P.imap_unordered(one, J):
            q = (k[0], k[1], k[2], k[3], k[4])
            R[q], D[q] = r, d
    sc = {}
    for line in open("energy_balance.txt"):
        w = line.split()
        if line[0] != "#" and len(w) > 12:
            sc[(w[0], float(w[1]), float(w[2]), float(w[3]))] = float(w[9])
    out = ["# onsets [W/L_inf] with two rules: N, more than 1.05 events per full rupture; any, at least one partial rupture",
           "# vs a-b  law      b    a/b   rule N              rule any            differ"]
    for sel in sorted(set(k[:4] for k in R)):
        a, b = bracket(R, sel, "N"), bracket(R, sel, "any")
        out.append("%7s  %-5s %5.2f %6.3f   %6s to %-6s    %6s to %-6s    %s" % (sel + a + b + ("DIFFERENT" if a != b else "",)))
    out.append("# runs where the rules differ, or where a rupture is longer than 0.9 W without surface slip or the reverse: events, full by surface slip, by length")
    for k in sorted(R):
        r = R[k]
        if r is None:
            continue
        nn = r["n"] / r["nf"] if r["nf"] else np.nan
        if (nn > 1.05) != (r["n"] > r["nf"]) or r["nf"] != r["nl"]:
            out.append("%7s  %-5s %5.2f %6.3f %6g  %4i %4i %4i%s" % (k + (r["n"], r["nf"], r["nl"], "  rules differ" if (nn > 1.05) != (r["n"] > r["nf"]) else "")))
    out.append("# runs with events but without a full rupture: " + (", ".join("%s %s b %g a/b %g W/L_inf %g" % k for k in sorted(R) if R[k] and R[k]["n"] and not R[k]["nf"]) or "none"))
    E = []
    for k in sorted(R):
        r = R[k]
        if r is None or len(r["S"]) == 0:
            continue
        s = sc.get(k[1:], np.nan) if k[0] == "0.005" else np.nan
        if k[0] != "0.005":
            z = sorted((q[3], v / q[3] ** 0.5) for q, v in sc.items() if q[:3] == k[1:4] and np.isfinite(v))
            if z:
                s = np.interp(np.log(k[4]), np.log([v[0] for v in z]), [v[1] for v in z]) * k[4] ** 0.5
        W_Lb = k[4] / (np.pi * (1 - k[3]) ** 2)
        for j in range(len(r["S"])):
            E.append((float(k[0]), ("aging", "slip", "two").index(k[1])) + k[2:] + (W_Lb, s, r["S"][j], r["S0"][j], r["top"][j], r["full"][j], r["ln"][j]))
    E = np.array(E, float)
    np.savez("first_events.npz", E=E, columns="vs law b ab X W_Lb S_c S S_onset S_top full length")
    E = E[(E[:, 5] >= 9) & np.isfinite(E[:, 6])]     # nucleation fills smaller faults
    out.append("# first events after a full rupture, W above 9 L_b. Every event counts, large catalogues more than small ones.")
    out.append("# cut: best single value of S/S_c; both: runs with full and stopping first events, reversed: those in which one that stops has a larger S than one that is full")
    for vs, law, b in sorted(set(map(tuple, E[:, :3]))):
        q = E[(E[:, 0] == vs) & (E[:, 1] == law) & (E[:, 2] == b)]
        x, f = q[:, 7] / q[:, 6], q[:, 10] > 0
        nm = "%6.4f %-5s b %.2f" % (vs, ("aging", "slip", "two")[int(law)], b)
        both = rev = 0
        lst = []
        for ab, X in sorted(set(map(tuple, q[:, 3:5]))):
            m = (q[:, 3] == ab) & (q[:, 4] == X)
            if f[m].any() and (~f[m]).any():
                both += 1
                if x[m][~f[m]].max() > x[m][f[m]].min():
                    rev += 1
                    lst.append("a/b %g W/L_inf %g: stops up to %.2f (%i), full from %.2f (%i)" %
                               (ab, X, x[m][~f[m]].max(), (~f[m]).sum(), x[m][f[m]].min(), f[m].sum()))
        if f.all() or not f.any():
            out.append("%s: %i events, all %s" % (nm, len(x), "full" if f.all() else "stop"))
            continue
        c = np.unique(x)
        # balanced: mean of the fractions of both classes that are right
        bal = [0.5 * ((x[f] >= v).mean() + (x[~f] < v).mean()) for v in c]
        v = c[int(np.argmax(bal))]
        out.append("%s: full %i, S/S_c %.2f to %.2f (median %.2f); stop %i, %.2f to %.2f (median %.2f); cut %.2f: full right %.0f, stop right %.0f percent; both %i, reversed %i" %
                   (nm, f.sum(), x[f].min(), x[f].max(), np.median(x[f]), (~f).sum(), x[~f].min(), x[~f].max(), np.median(x[~f]),
                    v, 100 * (x[f] >= v).mean(), 100 * (x[~f] < v).mean(), both, rev))
        out += ["    " + v for v in lst]
        g = []
        for ab, X in sorted(set(map(tuple, q[:, 3:5]))):
            m = (q[:, 3] == ab) & (q[:, 4] == X)
            g += [(np.median(x[m & c]), c is f) for c in (f, ~f) if (m & c).any()]
        gx, gf = np.array([v[0] for v in g]), np.array([v[1] for v in g])
        n = [((gx >= v) == gf).sum() for v in np.unique(gx)]
        best = [v for v, k in zip(np.unique(gx), n) if k == max(n)]
        old = {0: 0.97, 1: 1.45, 2: 1.89}[int(law)]
        out.append("    medians per run and class: full %i, stop %i; best cut %.2f to %.2f, right %i of %i; cut %.2f: full %i, stop %i right; full from %.2f, stop up to %.2f" %
                   (gf.sum(), (~gf).sum(), min(best), max(best), max(n), len(gf), old, (gx[gf] >= old).sum(), (gx[~gf] < old).sum(), gx[gf].min(), gx[~gf].max()))
    out.append("# the same event by event, medians per point next to the onset (largest size with full ruptures only, smallest with partial ones), in dc:")
    out.append("# law a/b W/L_inf class n   S(end to onset)  S(onset to onset)  S_top   S_n(eq. 2)   S_c")
    for sel in sorted(set(k[:4] for k in R)):
        if sel[0] != "0.005" or sel[2] != 0.02:
            continue
        for X in bracket(R, sel, "N"):
            m = (E[:, 0] == 0.005) & (E[:, 1] == ("aging", "slip", "two").index(sel[1])) & (E[:, 2] == sel[2]) & (E[:, 3] == sel[3]) & (E[:, 4] == (X or -1))
            for g in (1, 0):
                q = E[m & (E[:, 10] == g)]
                if len(q):
                    sn = np.pi * (1 - sel[3]) * np.log(1e9) * LN.get((sel[1], sel[3]), np.nan)
                    out.append("%-5s %5.3f %5g %-4s %4i  %7.1f %7.1f %7.1f %7.1f %7.1f" % ((sel[1], sel[3], X, "full" if g else "stop", len(q)) +
                               tuple(np.median(q[:, j]) for j in (7, 8, 9)) + (sn, q[0, 6])))
    open("first_events.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))
    plot(E)


def plot(E):
    ink, grid = "#52514e", "#e4e3df"
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#b5b4ae", "xtick.color": ink, "ytick.color": ink,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(1, 3, figsize=(10.2, 3.9), sharey=True)
    rng = np.random.default_rng(1)
    for a, law, t in zip(ax, (0, 1, 2), ("aging law", "slip law", "two state variables")):
        q = E[(E[:, 0] == 0.005) & (E[:, 1] == law) & (E[:, 2] == 0.02)]
        f = q[:, 10] > 0
        ab = sorted(set(q[:, 3]))
        pos = np.array([ab.index(v) for v in q[:, 3]], float)
        for m, dx, col, mk, lab in ((f, -0.17, "#2a78d6", "o", "breaks the fault"), (~f, 0.17, "#eb6834", "v", "stops")):
            a.plot(pos[m] + dx + rng.uniform(-0.12, 0.12, m.sum()), q[m, 7] / q[m, 6], mk, ms=3.4, color=col, mec="w", mew=0.25, label=lab)
        a.axhline(1.0, color=ink, lw=1)
        a.set(yscale="log", xticks=range(len(ab)), xlabel="a/b", ylim=(0.008, 12))
        a.set_xticklabels(["%g" % v for v in ab])
        a.set_title(t, loc="left")
        a.grid(axis="y", color=grid, lw=0.7)
        a.set_axisbelow(True)
    ax[0].set_ylabel(r"plate motion since the full rupture / S$_c$")
    ax[0].yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
    h, lb = ax[0].get_legend_handles_labels()
    fig.legend(h, lb, loc="lower center", ncol=2, frameon=False, markerscale=1.8)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig("first_events.png", dpi=200)


if __name__ == "__main__":
    main()
