#!/usr/bin/env python3
"""
plot_phase_diagram.py [rundir ... | table.txt] [-o phase_diagram]
[--progress F] [--two rundir ...]: regime
diagrams of the Cattania setup for the aging law, the slip law and two
state variables (b = 0.02), from the
si_* run directories in rundir (plot_antiplane.stats) or from a table
written by plot_slip_space.py (columns law b a/b W/Linf events full alpha
CV nlen period). With several run directories the finished run with the most
cells per min(L_inf, L_b) is used at each point. --progress F also uses runs that
are not finished but have covered at least the fraction F of their length;
they get an orange ring, and onsets that depend on them are marked with "*".
--two takes the runs with two state variables only from the directories that
follow it (up to the next option), e.g. those matched to the slip law; give
the other directories first.

--fd table adds the fully dynamic aging-law runs (fd_check/fd_table.py),
--states file lists points where the sequence depends on the starting state.

<o>.png: one panel per law and one for the fully dynamic runs, b = 0.02, same
axes, symbols and event rule (events above 0.1 m/s, first quarter of each run
left out) in all panels. A full rupture slips the surface; for the fully
dynamic runs it is at least 0.9 W long:
  open circle       no events
  grey dot          full ruptures only, equal intervals (period 1)
  grey triangle     full ruptures only, unequal intervals
  blue circle       partial and full ruptures, colour = events per full rupture
  half-filled       full ruptures only or partial ones, depending on the start
  open square       events, but no full rupture
  orange ring       run not finished (--progress)
  shaded            between the largest size without and the smallest with
                    partial ruptures at each a/b; arrow: none up to that size
Under-resolved runs (check_runs.py) are left out. <o>_compare.png shows the
onset intervals of all laws, also for b = 0.01, against W/L_inf and W/L_b.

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
import matplotlib.ticker
import numpy as np

LAWS = (("aging", "aging law"), ("slip", "slip law"), ("two", "two state variables (slip law)"))


def ratio(ab):
    """L_inf / L_b"""
    return 1.0 / (math.pi * (1.0 - ab) ** 2)


def read_all(srcs, progress=None):
    """runs of several directories; finished runs replace unfinished ones, then finer cells coarser ones"""
    res = {}
    for src in srcs:
        for k, s in read(src, progress).items():
            if k not in res or (not unfinished(s), s.get("cells", 0)) > (not unfinished(res[k]), res[k].get("cells", 0)):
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


FULL, INK, SOFT, BAND = "#9a9a98", "#0b0b0b", "#5c5b57", "#fbd9c4"
BLUES = ("#84b9f3", "#519ced", "#2370cd", "#1757ac", "#0e3d7e")        # one hue, light to dark
XLAB = {"inf": "W/L$_{inf}$", "b": "W/L$_b$", "nuc": "W/L$_{nuc}$"}
XLIM = {"inf": (0.8, 1000), "b": (0.6, 1500), "nuc": (0.25, 700)}


def style(a, mode):
    a.set_xscale("log")
    a.set_xlim(*XLIM[mode])
    a.set_ylim(0.04, 0.94)
    a.set_yticks([0.1, 0.2, 0.3, 0.4, 0.5, 0.625, 0.75, 0.875])
    a.set_yticklabels(["0.1", "0.2", "0.3", "0.4", "0.5", "0.625", "0.75", "0.875"])
    a.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: "%g" % v))
    a.grid(color="#e7e7e7", lw=0.6)
    a.set_axisbelow(True)
    a.tick_params(colors=SOFT, labelsize=8.5)
    for q in ("top", "right"):
        a.spines[q].set_visible(False)
    for q in ("left", "bottom"):
        a.spines[q].set_color("#c2c2c2")


def draw_onset(a, res, law, mode):
    """shaded: between the largest size without and the smallest with partial
    ruptures; arrow: no partial ruptures up to the largest size"""
    on = onsets(res, law, 0.02)
    v = [(ab, q[0] * xfac(ab, mode), q[1] * xfac(ab, mode)) for ab, q in on.items() if q[0] and q[1]]
    if len(v) > 1:
        y = [q[0] for q in v]
        a.fill_betweenx(y, [q[1] for q in v], [q[2] for q in v], color=BAND, lw=0, zorder=1)
    for ab, q in on.items():
        if q[1] is None and q[2] >= 16:
            x = q[2] * xfac(ab, mode)
            a.annotate("", (min(x * 1.75, XLIM[mode][1]), ab), (x * 1.12, ab), zorder=5, annotation_clip=False,
                       arrowprops=dict(arrowstyle="->", color="#c4521a", lw=1.2))


def draw(res, fd, both, mode, fn):
    """the three laws, quasi-dynamic, and the aging law fully dynamic: same
    axes, symbols and event rule in all panels (b 0.02)"""
    fig, ax = plt.subplots(2, 2, figsize=(11.5, 8.2), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.07, right=0.985, top=0.93, bottom=0.17, wspace=0.05, hspace=0.14)
    norm = matplotlib.colors.Normalize(1, 3, clip=True)
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("ev", BLUES)
    pan = [(ax.flat[j], res, law, "%s   %s, quasi-dynamic" % ("abc"[j], t)) for j, (law, t) in enumerate(LAWS)]
    pan.append((ax.flat[3], fd, "aging", "d   aging law, fully dynamic"))
    for a, rs, law, title in pan:
        style(a, mode)
        a.set_title(title, fontsize=10.5, loc="left", color=INK)
        draw_onset(a, rs, law, mode)
        if mode == "inf":
            yy = np.linspace(0.05, 0.93, 100)
            for c in (10, 100, 1000):
                a.plot(c / ratio(yy), yy, ls=(0, (1, 2.5)), color="#8a8a86", lw=0.8, zorder=1.5)
                y = 0.055
                if c / ratio(y) < XLIM[mode][1]:
                    a.text(c / ratio(y) * 1.04, y, "W/L$_b$ %g" % c, fontsize=7, color=SOFT, va="center")
        for k in rs:
            s = rs[k]
            if k[0] != law or k[1] != 0.02 or coarse(s):
                continue
            x, y = k[3] * xfac(k[2], mode), k[2]
            if k in both:
                a.plot(x, y, "o", ms=8.5, fillstyle="left", mfc=cmap(norm(2.0)), mfcalt="w", mec=INK, mew=0.7, zorder=4)
            elif s["n"] == 0:
                a.plot(x, y, "o", ms=4.5, mfc="w", mec=FULL, mew=0.9, zorder=3)
            elif short(s):
                a.plot(x, y, "s", ms=4.5, mfc="w", mec=FULL, mew=0.9, zorder=3)
            elif partial(s):
                a.plot(x, y, "o", ms=8.5, mfc=cmap(norm(s["alpha"])), mec=INK, mew=0.5, zorder=4)
            elif s["period"] == 1:
                a.plot(x, y, "o", ms=4.5, mfc=FULL, mec="none", zorder=3)
            else:
                a.plot(x, y, "^", ms=5.5, mfc=FULL, mec="none", zorder=3)
            if unfinished(s):
                a.plot(x, y, "o", ms=12.5, mfc="none", mec="#c4521a", mew=0.9, zorder=5)
        if law == "two":
            a.axhspan(0.04, 1.0 / 6.0, color="#f3f3f1", zorder=0.5)
            a.axhspan(5.0 / 6.0, 0.94, color="#f3f3f1", zorder=0.5)
            for y in (0.13, 0.875):
                a.text(XLIM[mode][0] * 1.15, y, "no match to the slip law possible", fontsize=7.5, color=SOFT, va="center",
                       bbox=dict(fc="#f3f3f1", ec="none", pad=1), zorder=2)
    for a in ax[1]:
        a.set_xlabel(XLAB[mode], color=INK)
    for a in ax[:, 0]:
        a.set_ylabel("a/b", color=INK)
    L = matplotlib.lines.Line2D
    h = [L([], [], ls="", marker="o", ms=4.5, mfc="w", mec=FULL, label="no events"),
         L([], [], ls="", marker="o", ms=4.5, mfc=FULL, mec="none", label="full ruptures, equal intervals"),
         L([], [], ls="", marker="^", ms=5.5, mfc=FULL, mec="none", label="full ruptures, unequal intervals"),
         L([], [], ls="", marker="o", ms=8.5, mfc=cmap(norm(2.0)), mec=INK, mew=0.5, label="partial and full ruptures"),
         matplotlib.patches.Patch(fc=BAND, ec="none", label="onset of partial ruptures lies here"),
         L([], [], ls="-", marker=">", ms=4, color="#c4521a", label="no partial ruptures up to this size")]
    if both:
        h.insert(4, L([], [], ls="", marker="o", ms=8.5, fillstyle="left", mfc=cmap(norm(2.0)), mfcalt="w", mec=INK, mew=0.7,
                      label="either, depends on the starting state"))
    if any(short(s) for s in res.values()):
        h.append(L([], [], ls="", marker="s", ms=4.5, mfc="w", mec=FULL, label="events, none a full rupture"))
    if any(unfinished(s) for r in (res, fd) for k, s in r.items() if k[1] == 0.02):
        h.append(L([], [], ls="", marker="o", ms=11, mfc="none", mec="#c4521a", label="run not finished"))
    fig.legend(handles=h, loc="lower left", bbox_to_anchor=(0.06, 0.005), ncol=3, frameon=False, fontsize=8.5,
               labelcolor=INK, columnspacing=1.6, handletextpad=0.6)
    ca = fig.add_axes([0.76, 0.06, 0.19, 0.016])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=ca, orientation="horizontal", ticks=(1, 2, 3))
    cb.ax.set_xticklabels(["1", "2", "3 or more"], fontsize=8)
    cb.outline.set_visible(False)
    ca.set_title("events per full rupture", fontsize=8.5, color=INK, loc="left")
    fig.savefig(fn, dpi=170)
    plt.close(fig)


def compare(res, fd, both, fn):
    """onset intervals of all laws in one figure, in W/L_inf and W/L_b"""
    ser = [("aging law, quasi-dynamic", res, "aging", 0.02, "#257de0", {}),
           ("aging law, fully dynamic", fd, "aging", 0.02, "#f47230", {}),
           ("slip law, quasi-dynamic", res, "slip", 0.02, "#00b894", {}),
           ("slip law, quasi-dynamic, b 0.01", res, "slip", 0.01, "#00b894", dict(fc="w")),
           ("two state variables, quasi-dynamic", res, "two", 0.02, "#6a4ce2", {})]
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 5.4), sharey=True)
    fig.subplots_adjust(left=0.06, right=0.985, top=0.93, bottom=0.21, wspace=0.05)
    dy = 0.0125
    for a, mode in zip(ax, ("inf", "b")):
        style(a, mode)
        a.set_xlim((3, 1000) if mode == "inf" else (7, 1500))
        a.set_xlabel(XLAB[mode], color=INK)
        for m, (lab, rs, law, b, c, kw) in enumerate(ser):
            for ab, (lo, hi, xm) in onsets(rs, law, b).items():
                y = ab + (2 - m) * dy * 1.25
                f = xfac(ab, mode)
                if lo and hi:
                    a.add_patch(matplotlib.patches.Rectangle((lo * f, y - dy / 2), (hi - lo) * f, dy, fc=kw.get("fc", c), ec=c, lw=1.1, zorder=3))
                    for k in both:
                        if k[:3] == (law, b, ab) and k[3] <= lo:     # the range in which both kinds of sequence exist
                            g = [q[3] for q in rs if q[:3] == k[:3] and q[3] < k[3]]
                            a.plot([max(g) * f, lo * f], [y, y], ls=(0, (2, 1)), color=c, lw=1.8, zorder=3)
                elif hi is None and xm >= 16:
                    a.annotate("", (xm * f * 1.45, y), (xm * f, y), arrowprops=dict(arrowstyle="->", color=c, lw=1.6), zorder=3)
    ax[0].set_ylabel("a/b", color=INK)
    h = [matplotlib.patches.Patch(fc=kw.get("fc", c), ec=c, label=lab) for lab, _, _, _, c, kw in ser]
    h.append(matplotlib.lines.Line2D([], [], color=SOFT, ls="-", marker=">", ms=4, label="no partial ruptures up to this size"))
    if both:
        h.append(matplotlib.lines.Line2D([], [], color="#00b894", ls=(0, (2, 1)), lw=1.8, label="onset lower from an alternating start"))
    fig.legend(handles=h, loc="lower left", bbox_to_anchor=(0.05, 0.0), ncol=4, frameon=False, fontsize=8.5, labelcolor=INK)
    ax[0].set_title("a   onset of partial ruptures, W/L$_{inf}$", fontsize=10.5, loc="left", color=INK)
    ax[1].set_title("b   the same, W/L$_b$", fontsize=10.5, loc="left", color=INK)
    fig.savefig(fn, dpi=170)
    plt.close(fig)


def read_fd(fn):
    """table written by fd_check/fd_table.py"""
    r = {}
    for line in open(fn):
        w = line.split()
        if line.startswith("#") or len(w) < 9:
            continue
        n, full = int(w[4]), int(w[5])
        r[("aging", 0.02, float(w[0]), float(w[1]))] = dict(n=n, nfull=full, alpha=float(w[6]), period=1, cv=float("nan"),
                                                            cells=float(w[2]), done=float(w[8]))
    return r


def take(args, key):
    """value of option key, removed from args; None if absent"""
    if key not in args:
        return None
    i = args.index(key)
    v = args[i + 1]
    del args[i:i + 2]
    return v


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
    fdt = take(args, "--fd")
    fd = read_fd(fdt) if fdt else {}
    stf = take(args, "--states")
    both = set()
    if stf:
        for line in open(stf):
            w = line.split()
            if len(w) > 3 and not line.startswith("#"):
                both.add((w[0], float(w[1]), float(w[2]), float(w[3])))
    two = two_dirs(args)
    res = read_all(args if args else ["."], progress)
    if two is not None:
        res = {k: s for k, s in res.items() if k[0] != "two"}
        res.update({k: s for k, s in read_all(two, progress).items() if k[0] == "two"})
    if not res:
        sys.exit("no runs found, no figures written")
    draw(res, fd, both, "inf", out + ".png")
    draw(res, fd, both, "b", out + "_Lb.png")
    draw(res, fd, both, "nuc", out + "_Lnuc.png")
    compare(res, fd, both, out + "_compare.png")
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
