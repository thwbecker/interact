#!/usr/bin/env python3
"""
ktip.py rundir ... : Cattania's (2019) condition for a full rupture tested with
the measured slip of the creeping zone, for runs of the Cattania setup with an
all-cell series (series.bin).

For each event that follows a full rupture: D(z) is the slip of all cells
between the end of that rupture (max slip rate back below 1e-2 m/s, afterslip
included; the series is dense only above 1e-3 m/s) and the
start of the event (last record with max slip rate below 1e-6 m/s). K at the
tip h of a crack h < z < W without stress change (her assumption, no net stress
change of the velocity-weakening part over a cycle), driven by D below W
(uniform slip S = vpl dt below the grid), minimum over h, in units of
(2 mu b sigma dc)^(1/2), so that friction alone needs K > g^(1/2).

columns: law a/b W/L_inf, event length [W], 1 if it slips the surface, S = vpl dt
[dc], D at the first creeping cell [dc], min K for uniform slip S, min K for
uniform slip D(W), min K for the slip D(z), and h/W of the last. No parameter
is fitted. The condition leaves out radiation damping, slip of the creeping
zone during the event and stress changes behind the tip (tip_budget.py).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_runs as cr             # noqa: E402
import plot_antiplane as pa         # noqa: E402

NCELL = 400
REF = -2.0                          # end of a rupture, log10 of max slip rate
JC = 12                             # cell from which K is taken
TIPS = np.array([0.03, 0.05, 0.08, 0.12, 0.16, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.7, 0.8])


def kern(z, a):
    """traction/mu at z from unit slip below a, free surface at 0"""
    return -(1 / (z - a) - 1 / (z + a)) / (2 * np.pi)


def tip_weights(h):
    """centers c and weights w on h < z < 1: K/mu = - w.t"""
    th = np.linspace(0, np.pi, NCELL + 1)
    e = h + (1 - h) * (1 - np.cos(th)) / 2
    c = 0.5 * (e[1:] + e[:-1])
    m = kern(c[:, None], e[None, :-1]) - kern(c[:, None], e[None, 1:])
    ej = np.zeros(NCELL)
    ej[JC] = np.sqrt(2 * np.pi / (c[JC] - h)) / 4
    return c, np.linalg.solve(m.T, ej)


WGT = [tip_weights(h) for h in TIPS]


def kmin(edges, slip):
    """min over h of K/mu for slip[i] between edges[i] and edges[i+1], the last below its edge"""
    jump = np.diff(np.concatenate(([0.0], slip)))
    k = np.array([-w @ (kern(c[:, None], edges[None, :]) @ jump) for c, w in WGT])
    return k.min(), TIPS[k.argmin()]


def events(d):
    p = pa.params(d)
    sigma, mu = cr.option(d, "-sigma_init"), cr.option(d, "-shear_modulus")
    n, nv, ds, W = int(p["nvw"] + p["nvs"]), int(p["nvw"]), p["ds"], p["W"]
    r = np.sqrt(W) * mu / np.sqrt(2 * mu * p["b"] * sigma * p["dc"]) / W
    fn = os.path.join(d, "series.bin")
    h3 = np.fromfile(fn, "<i4", 3)
    rec = np.dtype([("t", "<f8"), ("f", "<f4", (h3[2], h3[1]))])
    nr = (os.path.getsize(fn) - 12) // rec.itemsize
    s = np.memmap(fn, dtype=rec, mode="r", offset=12, shape=(nr,))
    t = np.array(s["t"])
    vm = np.array([s["f"][i, 0].max() for i in range(nr)])
    ev = []
    for i in np.flatnonzero(vm > -1):
        if ev and t[i] - t[ev[-1][1]] < 3600.0:
            ev[-1][1] = i
        else:
            ev.append([i, i])
    edges = np.append(np.arange(nv, n) * ds / W, n * ds / W)
    ref, out = None, []
    for i, j in ev:
        a, b = i, j
        while a > 0 and vm[a] > -6:
            a -= 1
        while b < nr - 1 and vm[b] > REF:
            b += 1
        if vm[b] > REF:
            break
        sa, sb = np.array(s["f"][a, 3], float), np.array(s["f"][b, 3], float)
        full = (sb[0] - sa[0]) / p["dc"] > pa.SURF_DC
        length = (np.array(s["f"][a:b + 1, 0]).max(0) > -1).sum() * ds / W
        if ref is not None:
            S = (t[a] - ref[1]) * p["vpl"]
            D = np.append(sa[nv:] - ref[0][nv:], S)
            one = np.array([1.0])
            ku, _ = kmin(one, one)
            kd, h = kmin(edges, D)
            out.append((length, int(full), S / p["dc"], D[0] / p["dc"], ku * S * r, ku * D[0] * r, kd * r, h))
        ref = (sb, t[b]) if full else None
    return p, out


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] in ("-h", "--help"):
        sys.exit(__doc__)
    print("#law a/b W/Linf length surface S D(W) K(S) K(D(W)) K(D(z)) h/W")
    for d in sys.argv[1:]:
        p, o = events(d)
        for x in o:
            print("%-5s %.3f %6g  %5.2f %i  %6.1f %6.1f  %6.2f %6.2f %6.2f  %.2f" % ((p["law"], p["a"] / p["b"], p["X"]) + x))
