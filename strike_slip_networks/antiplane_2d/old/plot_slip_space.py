#!/usr/bin/env python3
"""
plot_slip_space.py [rundir]: complexity measures for all si_<law>_b<b>_
ab<a/b>_X<X> runs in rundir (run_cattania_si.py, run_slip_space.py), one
column per a/b and one line per law (including two-state variants
two-r<rho>-q<b2/b1>) and b:

  row 1  events per full-rupture cycle
  row 2  CV of the interevent times
  row 3  number of distinct rupture lengths (sorted lengths split where
         neighbours differ by more than 0.05 W)
  row 4  repeat period of the event sequence (0: no period up to 16)

Events as in ../antiplane.py (merged within one hour, first quarter
discarded, full rupture at least 0.9 W or 0.9 times the longest event).
Writes slip_space.png and slip_space.txt.
"""
import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import antiplane as pa  # noqa: E402


def main():
    rd = sys.argv[1] if len(sys.argv) > 1 else "."
    res = {}
    for d in sorted(glob.glob(os.path.join(rd, "si_*_b*_ab*_X*"))):
        if not pa.run_finished(d):
            continue
        name = os.path.basename(d)
        law = name.split("_")[1]
        b = float(name.split("_b")[1].split("_ab")[0])
        ab = float(name.split("_ab")[1].split("_X")[0])
        x = float(name.split("_X")[1])
        try:
            p, r = pa.analyze(d)
        except Exception:               # noqa: BLE001
            continue
        res[(law, b, ab, x)] = pa.stats(p, r)
    lines = ["%-16s %5s %6s %6s %6s %5s %6s %6s %5s %6s" % ("law", "b", "a/b", "W/Linf", "events", "full", "alpha",
                                                           "CV", "nlen", "period")]
    for k in sorted(res):
        s = res[k]
        lines.append("%-16s %5.2f %6.3f %6g %6i %5i %6.2f %6.3f %5i %6i" % (k + (s["n"], s["nfull"], s["alpha"],
                                                                                s["cv"], s["nlen"], s["period"])))
    open(os.path.join(rd, "slip_space.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    abs_ = sorted(set(k[2] for k in res))
    series = sorted(set((k[0], k[1]) for k in res))
    # fixed styles for the main series, grey shades with distinct markers and
    # dashed lines for the two-state ratio variants, so no two series look alike
    main = {("aging", 0.02): ("C0", "o", "-"), ("slip", 0.02): ("C2", "o", "-"), ("slip", 0.01): ("C1", "D", "-"),
            ("two", 0.02): ("C3", "o", "-"), ("aging", 0.01): ("C9", "D", "-"), ("two", 0.01): ("C6", "D", "-")}
    vmark = ("s", "^", "v", "<", ">", "p", "h", "*", "X", "P")
    variants = [sr for sr in series if sr not in main]
    style = dict(main)
    for i, sr in enumerate(variants):
        style[sr] = (str(0.15 + 0.6 * i / max(1, len(variants) - 1)), vmark[i % len(vmark)], "--")
    fig, ax = plt.subplots(4, len(abs_), figsize=(4.2 * len(abs_), 13), squeeze=False, sharex=True, sharey="row")
    for j, ab in enumerate(abs_):
        for law, b in series:
            ks = sorted(k for k in res if k[0] == law and k[1] == b and k[2] == ab and res[k]["n"] > 2)
            if not ks:
                continue
            x = [k[3] for k in ks]
            c, m, ls = style[(law, b)]
            kw = dict(marker=m, color=c, ls=ls, lw=1 if ls == "-" else 0.8, ms=5 if ls == "-" else 4,
                      label="%s, b %g" % (law, b))
            ax[0, j].plot(x, [res[k]["alpha"] for k in ks], **kw)
            ax[1, j].plot(x, [res[k]["cv"] for k in ks], **kw)
            ax[2, j].plot(x, [res[k]["nlen"] for k in ks], **kw)
            ax[3, j].plot(x, [res[k]["period"] for k in ks], **kw)
        ax[0, j].set_title("a/b %g" % ab, fontsize=11)
        ax[3, j].set_xlabel("W/L_inf")
        for i in range(4):
            ax[i, j].set_xscale("log")
    ax[0, 0].set_ylabel("events per full-rupture cycle")
    ax[1, 0].set_ylabel("CV of interevent times")
    ax[2, 0].set_ylabel("distinct rupture lengths")
    ax[3, 0].set_ylabel("repeat period (0: none up to 16)")
    handles, labels = [], []
    for a_ in ax.flat:                  # one legend with every series of any panel
        for h, l in zip(*a_.get_legend_handles_labels()):
            if l not in labels:
                handles.append(h)
                labels.append(l)
    fig.legend(handles, labels, loc="upper center", ncol=min(6, len(labels)), fontsize=8, frameon=False)
    fig.subplots_adjust(top=0.92)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(rd, "slip_space.png"), dpi=110)


if __name__ == "__main__":
    main()
