#!/usr/bin/env python3
"""
plot_phase_diagram.py [rundir ... | table.txt] [-o phase_diagram]
[--progress F] [--two rundir ...]: regime
diagrams of the Cattania setup for the aging law, the slip law and two
state variables (b = 0.02; slip law with b = 0.01 as diamonds), from the
si_* run directories in rundir (plot_antiplane.stats) or from a table
written by plot_slip_space.py (columns law b a/b W/Linf events full alpha
CV nlen period). With several run directories the run with the most cells
per min(L_inf, L_b) is used at each point. --progress F also uses runs that
are not finished but have covered at least the fraction F of their length;
they get a red ring, and onsets that depend on them are marked with "*".
--two takes the runs with two state variables only from the directories that
follow it (up to the next option), e.g. those matched to the slip law; give
the other directories first.

Per run:
  open circle       no catalog events
  small grey dot    periodic full ruptures (period 1)
  grey triangle     full ruptures only, longer period or none (period
                    shown next to it, 0: no repetition within 16 events)
  coloured circle   partial ruptures, colour = events per full-rupture
                    cycle; thick black edge if the sequence does not
                    repeat (period 0)
  open square       events, but none reaches 0.9 W: neither full nor
                    partial ruptures of W are established
  light grey cross  under-resolved (check_runs.py: fewer than 5.9 cells per
                    min(L_inf, L_b), or with two state variables fewer than
                    3 per L_b1); not used for the onsets and the collapse
                    figures
The last two need the run directories; a table has no such information.
Lines: the onset of partial ruptures per law (geometric mean of the
largest W/L_inf without and the smallest with partial ruptures at each
a/b), lines of constant W/L_b (L_b = G dc/(b sigma), L_inf/L_b =
1/(pi (1 - a/b)^2)), and Cattania's onset W/L_inf = 5 +- 2 (grey band).

Writes <o>.png (W/L_inf axis), <o>_Lb.png (W/L_b axis) and <o>_Lnuc.png
(W/L_nuc, L_nuc = max(L_inf, 1.3774 L_b), the two nucleation half-lengths
of Rubin and Ampuero 2005 for the aging law; they are equal at a/b 0.52), and <o>_onsets.txt with the onset intervals, also in
W/L_nuc. <o>_collapse_Lnuc.png and <o>_collapse_Lb.png show events per
full-rupture cycle and the CV of interevent times against W/L_nuc and
W/L_b, all a/b of a law in one panel (colour: a/b), with the onset
brackets as bars; if the onset of a law is set by one length scale, its
curves and bars line up in that version.
"""
import glob
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

LAWS = (("aging", "aging law"), ("slip", "slip law"), ("two", "two state variables (slip law)"))


def ratio(ab):
    """L_inf / L_b"""
    return 1.0 / (math.pi * (1.0 - ab) ** 2)


def read_all(srcs, progress=None):
    """runs of several directories; finer cells replace coarser ones"""
    res = {}
    for src in srcs:
        for k, s in read(src, progress).items():
            if k not in res or s.get("cells", 0) > res[k].get("cells", 0):
                res[k] = s
    return res


def two_dirs(args):
    """take --two rundir ... out of args; None if not given"""
    if "--two" not in args:
        return None
    i = args.index("--two")
    j = i + 1
    while j < len(args) and not args[j].startswith("-"):
        j += 1
    dirs = args[i + 1:j]
    del args[i:j]
    return dirs


def read(src, progress=None):
    res = {}
    if src.endswith(".txt"):
        for line in open(src).readlines()[1:]:
            w = line.split()
            if len(w) < 10:
                continue
            res[(w[0], float(w[1]), float(w[2]), float(w[3]))] = dict(
                n=int(w[4]), nfull=int(w[5]), alpha=float(w[6]), cv=float(w[7]), nlen=int(w[8]), period=int(w[9]))
        return res
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import check_runs as cr
    for d in sorted(glob.glob(os.path.join(src, "si_*_b*_ab*_X*"))):
        nm = os.path.basename(d)
        law = nm.split("_")[1]
        if not os.path.isdir(d) or ".failed." in nm:
            continue
        try:
            s = cr.load(d, progress)
        except Exception as e:          # noqa: BLE001
            print("%s: not read (%s)" % (nm, e), file=sys.stderr)
            continue
        if s is None:                   # not finished
            continue
        fl = cr.flags(s).split(",")
        s["coarse"] = any(f.startswith("coarse") for f in fl)
        s["short"] = "short" in fl
        res[(law, float(nm.split("_b")[1].split("_ab")[0]), float(nm.split("_ab")[1].split("_X")[0]),
             float(nm.split("_X")[1]))] = s
    return res


def coarse(s):
    return s.get("coarse", False)


def unfinished(s):
    return s.get("done", 1.0) < 1.0


def short(s):
    return s["n"] > 0 and s.get("short", False)


def partial(s):
    return s["n"] > 0 and not short(s) and np.isfinite(s["alpha"]) and s["alpha"] > 1.05


def onsets(res, law, b):
    out = {}
    res = {k: v for k, v in res.items() if not coarse(v)}
    for ab in sorted(set(k[2] for k in res if k[0] == law and k[1] == b)):
        ks = sorted(k for k in res if k[0] == law and k[1] == b and k[2] == ab)
        first = next((k[3] for k in ks if partial(res[k])), None)
        below = [k[3] for k in ks if not partial(res[k]) and (first is None or k[3] < first)]
        out[ab] = (max(below) if below else None, first, max(k[3] for k in ks))
    return out


def xfac(ab, mode):
    """factor from W/L_inf to the x axis: inf (W/L_inf), b (W/L_b) or nuc
    (W/L_nuc). L_nuc is the larger of the two half-lengths of Rubin and
    Ampuero (2005) for the aging law, 1.3774 L_b (fixed-length solution)
    and L_inf (crack-like limit), which is continuous in a/b (equal at a/b
    0.52). For the slip law it is only a reference length."""
    if mode == "b":
        return ratio(ab)
    if mode == "nuc":
        return min(1.0, ratio(ab) / 1.3774)
    return 1.0


def draw(res, mode, fn):
    xlb = mode != "inf"
    fig, ax = plt.subplots(1, 3, figsize=(17, 5.2), sharey=True)
    norm = matplotlib.colors.Normalize(1, 4)
    cmap = plt.cm.viridis_r
    xmin, xmax = (0.7, 700) if not xlb else (0.3, 2000)
    for j, (law, title) in enumerate(LAWS):
        a = ax[j]
        abs_line = np.linspace(0.05, 0.92, 100)
        if not xlb:
            a.axvspan(3, 7, color="0.92", zorder=0)
            for c, ls in ((10, ":"), (30, "--"), (100, ":"), (300, "--")):
                a.plot(c / ratio(abs_line), abs_line, ls, color="0.6", lw=0.8, zorder=1)
                a.text(c / ratio(0.2), 0.2, "W/L_b=%g" % c, fontsize=6.5, color="0.4", ha="center", va="center",
                       rotation=75, clip_on=True, zorder=2, bbox=dict(fc="w", ec="none", pad=0.5))
        for b, mk, off in ((0.02, "o", 0.0), (0.01, "D", 0.03)):
            ks = [k for k in res if k[0] == law and k[1] == b]
            for k in ks:
                s = res[k]
                x = k[3] * xfac(k[2], mode)
                y = k[2] + off
                if unfinished(s):
                    a.scatter(x, y, marker="o", s=130, facecolor="none", edgecolor="C3", lw=0.8, zorder=5)
                if coarse(s):
                    a.scatter(x, y, marker="x", s=14, color="0.75", lw=0.8, zorder=2)
                elif s["n"] == 0:
                    a.scatter(x, y, marker=mk, s=40, facecolor="w", edgecolor="k", lw=0.8, zorder=3)
                elif short(s):
                    a.scatter(x, y, marker="s", s=32, facecolor="w", edgecolor="0.3", lw=0.9, zorder=3)
                elif partial(s):
                    a.scatter(x, y, marker=mk, s=70, c=[s["alpha"]], cmap=cmap, norm=norm,
                              edgecolor="k", lw=2.0 if s["period"] == 0 else 0.6, zorder=4)
                elif s["period"] == 1:
                    a.scatter(x, y, marker="." if b == 0.02 else "d", s=40, color="0.5", zorder=3)
                else:
                    a.scatter(x, y, marker="^", s=45, color="0.55", edgecolor="k", lw=0.4, zorder=3)
                    a.text(x * (1.08 if b == 0.02 else 0.92), y + (0.014 if b == 0.02 else 0.02), "%i" % s["period"],
                           fontsize=5.5, color="0.3", ha="left" if b == 0.02 else "right", zorder=5)
            on = onsets(res, law, b)
            pts = [(ab, math.sqrt(v[0] * v[1])) for ab, v in on.items() if v[0] and v[1]]
            if len(pts) > 1 and b == 0.02:
                yy = [q[0] for q in pts]
                xx = [q[1] * xfac(q[0], mode) for q in pts]
                a.plot(xx, yy, "-", color="C3", lw=1.5, zorder=2, label="onset of partial ruptures")
        a.set_xscale("log")
        a.set_xlim(xmin, xmax)
        a.set_ylim(0.03, 0.93)
        a.set_xlabel({"inf": "W/L_inf", "b": "W/L_b", "nuc": "W/L_nuc (Rubin & Ampuero 2005)"}[mode])
        a.set_title(title, fontsize=11)
    ax[0].set_ylabel("a/b")
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    fig.colorbar(sm, ax=ax, fraction=0.02, label="events per full-rupture cycle (partial ruptures)")
    fig.text(0.01, -0.04, "open: no events; grey dot: periodic full ruptures; triangle: full ruptures with longer "
             "period (number; 0 = none); coloured: partial ruptures (thick edge: no repetition); diamonds: b 0.01; "
             "square: no event reaches 0.9 W; cross: under-resolved; red ring: run not finished; "
             "red: onset of partial ruptures" + ("" if xlb else "; dashed/dotted: constant W/L_b; grey band: "
                                                  "Cattania's onset W/L_inf 5 +- 2"), fontsize=7, color="0.35")
    fig.savefig(fn, dpi=150, bbox_inches="tight")


def collapse(res, mode, fn):
    """events per full-rupture cycle and CV of interevent times against W
    in units of L_b or L_nuc, all a/b of one law in one panel (b 0.02 solid,
    b 0.01 dashed), with the onset brackets as horizontal bars"""
    fig, ax = plt.subplots(2, 3, figsize=(16, 8), sharex=True, sharey="row")
    abs_all = sorted(set(k[2] for k in res))
    norm = matplotlib.colors.Normalize(min(abs_all), max(abs_all))
    cmap = plt.cm.plasma
    for j, (law, title) in enumerate(LAWS):
        for b, ls, mk in ((0.02, "-", "o"), (0.01, "--", "D")):
            for ab in abs_all:
                ks = sorted(k for k in res if k[0] == law and k[1] == b and k[2] == ab and res[k]["n"] > 2
                            and not coarse(res[k]) and not short(res[k]))
                if not ks:
                    continue
                x = [k[3] * xfac(ab, mode) for k in ks]
                c = cmap(norm(ab))
                ax[0, j].plot(x, [res[k]["alpha"] for k in ks], ls=ls, marker=mk, ms=3.5, lw=1, color=c)
                ax[1, j].plot(x, [res[k]["cv"] for k in ks], ls=ls, marker=mk, ms=3.5, lw=1, color=c)
            for ab, (lo, hi, xm) in onsets(res, law, b).items():
                if lo and hi:
                    f = xfac(ab, mode)
                    y = 0.95 - 0.032 * abs_all.index(ab) - (0.28 if b == 0.01 else 0.0)
                    ax[0, j].plot([lo * f, hi * f], [y, y], ls, color=cmap(norm(ab)), lw=3, solid_capstyle="butt",
                                  transform=ax[0, j].get_xaxis_transform())
                    ax[0, j].text(hi * f * 1.06, y, "%g" % ab, fontsize=6, va="center",
                                  transform=ax[0, j].get_xaxis_transform())
        ax[0, j].set_title(title, fontsize=11)
        ax[1, j].set_xlabel({"b": "W/L_b", "nuc": "W/L_nuc (Rubin & Ampuero 2005)"}[mode])
        ax[1, j].set_xscale("log")
    ax[0, 0].set_ylabel("events per full-rupture cycle")
    ax[1, 0].set_ylabel("CV of interevent times")
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    fig.colorbar(sm, ax=ax, fraction=0.02, label="a/b")
    fig.text(0.01, 0.005, "b 0.02 solid, b 0.01 dashed; bars at the top: onset of partial ruptures (between the "
             "largest W without and the smallest with partial ruptures) for each a/b (number)", fontsize=7, color="0.35")
    fig.savefig(fn, dpi=150, bbox_inches="tight")


def main():
    args = [v for v in sys.argv[1:]]
    if "-h" in args or "--help" in args:
        sys.exit(__doc__)
    out = "phase_diagram"
    if "-o" in args:
        i = args.index("-o")
        out = args[i + 1]
        del args[i:i + 2]
    progress = None
    if "--progress" in args:
        i = args.index("--progress")
        progress = float(args[i + 1])
        del args[i:i + 2]
    two = two_dirs(args)
    res = read_all(args if args else ["."], progress)
    if two is not None:
        res = {k: s for k, s in res.items() if k[0] != "two"}
        res.update({k: s for k, s in read_all(two, progress).items() if k[0] == "two"})
    if not res:
        sys.exit("no runs found, no figures written")
    draw(res, "inf", out + ".png")
    draw(res, "b", out + "_Lb.png")
    draw(res, "nuc", out + "_Lnuc.png")
    collapse(res, "nuc", out + "_collapse_Lnuc.png")
    collapse(res, "b", out + "_collapse_Lb.png")
    lines = ["%-6s %5s %6s %22s %22s %22s %8s" % ("law", "b", "a/b", "onset W/L_inf", "onset W/L_b", "onset W/L_nuc",
                                                  "max X")]
    for law, _ in LAWS:
        for b in (0.02, 0.01):
            for ab, (lo, hi, xm) in onsets(res, law, b).items():
                r = ratio(ab)
                q = xfac(ab, "nuc")
                if hi is None:
                    s1, s2, s3 = ("none up to %g" % xm, "none up to %.0f" % (xm * r), "none up to %.0f" % (xm * q))
                elif lo is None:
                    s1, s2, s3 = ("at or below %g" % hi, "at or below %.0f" % (hi * r),
                                  "at or below %.0f" % (hi * q))
                else:
                    s1, s2, s3 = ("%g to %g" % (lo, hi), "%.0f to %.0f" % (lo * r, hi * r),
                                  "%.1f to %.1f" % (lo * q, hi * q))
                if any(x is not None and unfinished(res[(law, b, ab, x)]) for x in (lo, hi)) or \
                        (hi is None and unfinished(res[(law, b, ab, xm)])):
                    s1 += "*"
                lines.append("%-6s %5.2f %6.3f %22s %22s %22s %8g" % (law, b, ab, s1, s2, s3, xm))
    open(out + "_onsets.txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
