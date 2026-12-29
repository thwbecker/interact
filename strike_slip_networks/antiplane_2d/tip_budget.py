#!/usr/bin/env python3
"""
tip_budget.py [--cut 3] [--ref -2] rundir ... : stress intensity at the tip of ruptures from its
parts, for runs of the Cattania setup with an all-cell series (series.bin).

Changes are relative to the end of the previous full rupture. At the time the
rupture passes the depth h, the fault from h to 2 W (end of the creeping
part) is a crack below a free surface with slip vpl dt imposed below 2 W, so
that K at its tip follows from elasticity as the sum of
  load   plate loading below 2 W and the stress change of the creeping part
  slide  stress change (friction) of the velocity-weakening part behind the tip
  damp   radiation damping, - mu/(2 cs) v there
Within the first CUT L_b behind the tip stress and slip rate are replaced by
their values at the end of that zone. The sum should then be (g + gd)^(1/2) in
units of (2 mu b sigma dc)^(1/2), where g + gd is the work of friction and of
radiation damping, above their sum at the end of the zone, over the slip that a
cell at h accumulates while the tip moves on by CUT L_b, over b sigma dc. No
parameter is fitted. Both sides depend on CUT, their agreement should not.
(An earlier version used the stress minimum within 3 L_b and friction only,
i.e. different zones on the two sides, which left 20 to 50 percent for the
slip law.) The column g^(1/2) is for friction alone (stress above its first
minimum). The last column is K for uniform slip S = vpl dt at and below W
(energy_balance.py).

Events: slip rate above 0.1 m/s, those within an hour merged; the first full
rupture only serves as the reference. A full rupture slips the surface by more
than 5 dc, as elsewhere. The last NEV events are listed; "after full" is 1 for
the first event after a full rupture. --cut: length of the zone in L_b;
--ref: log10 of the max slip rate at which a rupture counts as ended. K is
computed with 900 cells, about 1.5 percent accurate.
"""
import os
import sys

import numpy as np
from scipy.special import ellipk

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_runs as cr             # noqa: E402
import plot_antiplane as pa         # noqa: E402

NCELL = 900
REF = -2.0                          # end of a rupture, log10 of max slip rate (the series is dense above 1e-3 m/s)
CUT = 3.0                           # length of the breakdown zone [L_b]
JC = 25                             # cell from which K is taken
NEV = 6                             # events listed
DEPTHS = (0.75, 0.6, 0.5, 0.42, 0.34, 0.27, 0.2, 0.15, 0.1)


def tip_functional(h, L):
    """cell centers c, weights w with K/mu = - w.t for tractions t/mu to be
    cancelled on the crack h < z < L, and traction/mu of unit slip below L"""
    th = np.linspace(0, np.pi, NCELL + 1)
    e = h + (L - h) * (1 - np.cos(th)) / 2
    c = 0.5 * (e[1:] + e[:-1])

    def s(z, a):
        return -(1 / (z - a) - 1 / (z + a)) / (2 * np.pi)
    m = s(c[:, None], e[None, :-1]) - s(c[:, None], e[None, 1:])
    ej = np.zeros(NCELL)
    ej[JC] = np.sqrt(2 * np.pi / (c[JC] - h)) / 4
    return c, np.linalg.solve(m.T, ej), s(c, L)


def budget(d):
    p = pa.params(d)
    sigma, mu, cs = cr.option(d, "-sigma_init"), cr.option(d, "-shear_modulus"), cr.option(d, "-s_wave_speed")
    n, nv, ds, W = int(p["nvw"] + p["nvs"]), int(p["nvw"]), p["ds"], p["W"]
    z = (np.arange(n) + 0.5) * ds
    e0 = p["b"] * sigma * p["dc"]
    r = np.sqrt(W) * mu / np.sqrt(2 * mu * e0)
    fn = os.path.join(d, "series.bin")
    h3 = np.fromfile(fn, "<i4", 3)
    rec = np.dtype([("t", "<f8"), ("f", "<f4", (h3[2], h3[1]))])
    nr = (os.path.getsize(fn) - 12) // rec.itemsize
    s = np.memmap(fn, dtype=rec, mode="r", offset=12, shape=(nr,))
    t = np.array(s["t"])
    vc = os.path.join(d, "vmax.npz")    # max slip rate per record, kept: the series can be large
    if os.path.exists(vc) and os.path.getmtime(vc) >= os.path.getmtime(fn):
        vm = np.load(vc)["vm"]
    else:
        vm = np.array([s["f"][i, 0].max() for i in range(nr)])
        np.savez(vc, vm=vm)
    ev = []
    for i in range(1, nr):
        if vm[i] <= -1:
            continue
        if ev and t[i] - t[ev[-1][1]] < 3600.0:
            ev[-1][1] = i
        else:
            ev.append([i, i])
    print("%s a/b %.3f W/L_b %.1f, K in (2 mu b sigma dc)^(1/2)" % (d, p["a"] / p["b"], W / p["Lb"]))
    print("  %5s %6s %6s %6s %6s %10s %8s %8s" % ("h/W", "load", "slide", "damp", "sum", "(g+gd)^1/2", "g^(1/2)", "K(S)"))
    nz = max(4, int(CUT * p["Lb"] / ds))
    ref, after = None, False
    for k, (i, j) in enumerate(ev):
        a = i
        while a > 0 and vm[a] > -6:
            a -= 1
        b = j
        while b < nr - 1 and vm[b] > REF:
            b += 1
        if vm[b] > REF:              # series ends within the event
            break
        f = np.array(s["f"][a:b + 1])
        v, tau, sl = f[:, 0], f[:, 1] * 1e6, f[:, 3]
        rl = (v[:, :nv].max(0) > -1).sum() * ds / W         # velocity-weakening part only
        full = (sl[-1, 0] - sl[0, 0]) / p["dc"] > pa.SURF_DC
        if ref is not None and k >= len(ev) - NEV:
            tr, t0 = ref
            S = (t[i] - t0) * p["vpl"]
            print(" event at %.4f yr, rupture length %.2f W, full %i, after full %i, S/dc %.0f" %
                  (t[i] / pa.YR, rl, full, after, S / p["dc"]))
            for hh in DEPTHS:
                m = int(hh * nv)
                if v[:, m].max() < -1:
                    continue
                kk = np.argmax(v[:, m] > -1)
                i0 = max(0, kk - 60)
                ip = i0 + np.argmax(tau[i0:kk + 20, m])
                im = ip + np.argmin(tau[ip:ip + 4000, m])
                y = tau[ip:im + 1, m]
                g = np.sum((0.5 * (y[1:] + y[:-1]) - y[-1]) * np.diff(sl[ip:im + 1, m])) / e0
                tt, vv = tau[ip].copy(), 10.0 ** v[ip]
                m0 = min(nv - 1, m + nz)
                tt[m:m0], vv[m:m0] = tt[m0], vv[m0]
                ku = ip + 3
                if m >= nz and v[:, m - nz].max() > -1:
                    ku = max(ku, np.argmax(v[:, m - nz] > -1))
                y = tau[ip:ku + 1, m] + mu / (2 * cs) * 10.0 ** v[ip:ku + 1, m]
                gt = max(0.0, np.sum((0.5 * (y[1:] + y[:-1]) - y[-1]) * np.diff(sl[ip:ku + 1, m])) / e0)
                if m < nz:              # the tip reaches the surface within the zone
                    gt = np.nan
                E = m * ds / W
                c, w, ld = tip_functional(E, 2.0)
                dt = np.interp(c, z / W, tt - tr) / mu
                dd = np.interp(c, z / W, vv) / (2 * cs)
                load = (-w @ ld * S / W + w @ np.where(c > 1, dt, 0)) * r
                slide, damp = w @ np.where(c <= 1, dt, 0) * r, w @ dd * r
                ks = S / W * np.sqrt(np.pi) / (2 * ellipk(1 - E * E) * np.sqrt(E * (1 - E * E))) * r
                print("  %5.2f %6.1f %6.1f %6.1f %6.1f %10.1f %8.1f %8.1f"
                      % (E, load, slide, damp, load + slide + damp, gt ** 0.5, g ** 0.5, ks))
        after = full
        if full:
            ref = tau[-1].copy(), t[b]


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] in ("-h", "--help"):
        sys.exit(__doc__)
    args = sys.argv[1:]
    for o in ("--cut", "--ref"):
        if o in args:
            i = args.index(o)
            if o == "--cut":
                CUT = float(args[i + 1])
            else:
                REF = float(args[i + 1])
            del args[i:i + 2]
    for q in args:
        budget(q)
