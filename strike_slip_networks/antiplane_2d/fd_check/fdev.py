#!/usr/bin/env python3
"""
fdev.py [-s] rundir ...: events of fully dynamic runs (rsf_solve -fd_mode 1), finished or not. Rupture length: cells above W whose slip
rate exceeded 0.1 m/s in the dynamic phase, as in the quasi-dynamic catalog, over W; a full rupture has at least 0.9 W. Also slip
deficit since the previous event [dc], mean slip above W [dc] and median speed of the rupture tip (time of peak slip rate against
depth, 0.2 to 0.8 of the ruptured part). -s: only the sequence, F: full, p: partial, and the times of the partial ones / run length.

Functions: events(rundir), sequence(rundir), quasi_dynamic(rundir) for the quasi-dynamic run with the same input.
"""
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import antiplane as pa              # noqa: E402

YR = pa.YR
PHASE = r"phase (\d+): t ([\d.]+) yr, (\d+) steps over ([\d.]+) s, peak slip rate ([\d.]+).*?wall ([\d.]+)"


def events(d):
    """one row per event: time [yr], length [W], upper and lower end [W], mean slip above W [dc], peak slip rate [m/s], speed of the
    tip [m/s], wall time [s]; and a function that gives a value of params.txt"""
    p = pa.params(d)
    nv, ds, w = int(p["nvw"]), p["ds"], p["W"]
    order = np.argsort(-np.loadtxt(os.path.join(d, "geom.in"), usecols=(1,)))
    rank = np.argsort(order)            # position of each cell from the surface downwards
    depth = (np.arange(nv) + 0.5) * ds
    out = []
    for m in re.finditer(PHASE, open(os.path.join(d, "rsf_solve.log"), errors="ignore").read()):
        x = np.loadtxt(os.path.join(d, "fd_phase_%s_slip.dat" % m[1]))
        x = x[np.argsort(rank[x[:, 1].astype(int)])]
        fast = np.flatnonzero(x[:nv, 5] > 0.1)
        if len(fast) < 1:
            continue
        q = fast[int(0.2 * len(fast)):max(int(0.8 * len(fast)), 1)]
        speed = abs(np.polyfit(x[q, 6], depth[q], 1)[0]) if len(q) > 20 else np.nan
        out.append((float(m[2]), len(fast) / nv, depth[fast[0]] / w, depth[fast[-1]] / w, x[:nv, 2].mean() / p["dc"],
                    float(m[5]), speed, float(m[6])))
    return np.array(out).reshape(-1, 8), p.__getitem__


def sequence(d):
    """onset [yr], length [W] and kind (full: at least 0.9 W) of all events, and the run length [yr]"""
    e = events(d)[0]
    return dict(on=e[:, 0], ln=e[:, 1], full=e[:, 1] >= pa.FULL_LENGTH, stop=pa.log_value(d, "stop "))


def quasi_dynamic(d):
    """onset [yr] and length [W] of the events of a quasi-dynamic run"""
    r = pa.whole_sequence(d)
    return r["on"], r["ln"] / pa.params(d)["W"]


def main():
    args = [v for v in sys.argv[1:] if v != "-s"]
    if not args or args[0] in ("-h", "--help"):
        sys.exit(__doc__)
    for d in args:
        if "-s" in sys.argv:
            r = sequence(d)
            print("%s: %d events up to %.1f of %.1f yr %s partial at %s" % (d, len(r["on"]), r["on"][-1], r["stop"], pa.letters(r["full"]),
                                                                          " ".join("%.2f" % v for v in r["on"][~r["full"]] / r["stop"]) or "-"))
            continue
        e, v = events(d)
        print("# %s: W/L_b %.1f, %d events, %d full" % (d, v("W") / v("Lb"), len(e), (e[:, 1] >= pa.FULL_LENGTH).sum()))
        for i, r in enumerate(e):
            deficit = (r[0] - e[i - 1, 0]) * YR * v("vpl") / v("dc") if i else np.nan
            print("  %3d t %9.4f yr  length %.3f (%.2f to %.2f W)  S %6.1f  slip %6.1f dc  vmax %6.1f m/s  tip %5.0f m/s  wall %5.0f s" %
                  ((i + 1, r[0]) + tuple(r[1:4]) + (deficit,) + tuple(r[4:])))


if __name__ == "__main__":
    main()
