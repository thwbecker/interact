#!/usr/bin/env python3
"""
tip_budget.py [--cut 3] [--ref -2] rundir ... : stress intensity K at the tip of ruptures from its parts, for runs with an all-cell
series (series.bin). tip_table.py summarises the output of all runs.

Changes are relative to the end of the previous full rupture. When the rupture passes the depth h, the fault from h to 2 W (end of
the creeping part) is a crack below a free surface with slip vpl dt imposed below 2 W, so that K at its tip is the sum of
  load   plate loading below 2 W and the stress change of the creeping part
  slide  stress change (friction) of the velocity-weakening part behind the tip
  damp   radiation damping there, - mu/(2 cs) v
Within the first CUT L_b behind the tip, stress and slip rate are replaced by their values at the end of that zone. The sum should
then be (g + gd)^(1/2) in units of (2 mu b sigma dc)^(1/2), where g + gd is the work of friction and of radiation damping, above their
sum at the end of the zone, over the slip that a cell at h accumulates while the tip moves on by CUT L_b, over b sigma dc. No
parameter is fitted. Both sides depend on CUT, their agreement should not. g^(1/2) is for friction alone (stress above its first
minimum). K(S) is for uniform slip S = vpl dt at and below W (energy_balance.py).

Events: slip rate above 0.1 m/s, those within an hour merged; the first full rupture only serves as the reference. The last LISTED
events are given; "after full" is 1 for the first event after a full rupture. --cut: length of the zone in L_b; --ref: log10 of the
max slip rate at which a rupture counts as ended. With 900 cells K is about 2 percent larger than closed-form solutions
(report_checks.py).
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import antiplane as pa              # noqa: E402
import crack_tip as ct              # noqa: E402

CELLS, K_CELL = 900, 25             # cells of the crack, cell from which K is taken
BOTTOM = 2.0                        # lower end of the creeping part [W]
CUT = 3.0                           # length of the breakdown zone [L_b]
LISTED = 6                          # number of events listed
DEPTHS = (0.75, 0.6, 0.5, 0.42, 0.34, 0.27, 0.2, 0.15, 0.1)


def work(stress, slip):
    """integral of the stress above its last value over the slip"""
    return np.sum((0.5 * (stress[1:] + stress[:-1]) - stress[-1]) * np.diff(slip))


class Rupture:
    """records of one rupture: slip rate v (log10, m/s), stress tau [Pa], slip [m] by record and cell; time of its first fast record"""

    def __init__(self, f, t0):
        self.v, self.tau, self.slip, self.t0 = f[:, pa.LOG_V], f[:, pa.TAU] * 1e6, f[:, pa.SLIP], t0

    def arrival(self, m):
        """first record in which the cell m is faster than 0.1 m/s, None if it never is"""
        fast = self.v[:, m] > pa.LOG_V_EVENT
        return np.argmax(fast) if fast.any() else None


def fracture_work(r, m, zone, damping):
    """at the cell m: record of the peak stress, work of friction down to the first stress minimum, and work of friction and damping
    while the tip moves on by zone cells (nan if it reaches the surface within that) [J/m^2]"""
    k = r.arrival(m)
    start = max(0, k - 60)
    peak = start + np.argmax(r.tau[start:k + 20, m])
    low = peak + np.argmin(r.tau[peak:peak + 4000, m])
    friction = work(r.tau[peak:low + 1, m], r.slip[peak:low + 1, m])
    if m < zone:
        return peak, friction, np.nan
    end = peak + 3
    passed = r.arrival(m - zone)
    if passed is not None:
        end = max(end, passed)
    stress = r.tau[peak:end + 1, m] + damping * 10.0 ** r.v[peak:end + 1, m]
    return peak, friction, max(0.0, work(stress, r.slip[peak:end + 1, m]))


def k_parts(r, m, peak, zone, reference, s, p, mu, damping):
    """K/mu at the tip in cell m from load, slide and damp (lengths in W); reference: stress after the last full rupture, s: vpl dt"""
    nv, ds = int(p["nvw"]), p["ds"] / p["W"]
    tau, v = r.tau[peak].copy(), 10.0 ** r.v[peak]
    end = min(nv - 1, m + zone)
    tau[m:end], v[m:end] = tau[end], v[end]
    c, w = ct.tip_functional(m * ds, BOTTOM, CELLS, K_CELL)
    z = (np.arange(len(tau)) + 0.5) * p["ds"]
    change = np.interp(c, z / p["W"], tau - reference) / mu
    drag = damping / mu * np.interp(c, z / p["W"], v)
    load = -w @ ct.traction(c, BOTTOM) * s / p["W"] + w @ np.where(c > 1, change, 0)
    return load, w @ np.where(c <= 1, change, 0), w @ drag


def print_rupture(r, last_full, p, mu, damping, unit, energy, zone):
    """lines for the depths that the rupture has passed; last_full: stress after the previous full rupture and its time"""
    s = (r.t0 - last_full[1]) * p["vpl"]
    for depth in DEPTHS:
        m = int(depth * int(p["nvw"]))
        if r.arrival(m) is None:
            continue
        peak, friction, total = fracture_work(r, m, zone, damping)
        load, slide, damp = (k * unit * p["W"] for k in k_parts(r, m, peak, zone, last_full[0], s, p, mu, damping))
        e = m * p["ds"] / p["W"]
        print("  %5.2f %6.1f %6.1f %6.1f %6.1f %10.1f %8.1f %8.1f" %
              (e, load, slide, damp, load + slide + damp, (total / energy) ** 0.5, (friction / energy) ** 0.5, s * ct.k_uniform_slip(e) * unit))


def budget(d, cut, log_v_after):
    """table of the last events of the run d"""
    p = pa.params(d)
    sigma, mu, cs = (pa.option(d, o) for o in ("-sigma_init", "-shear_modulus", "-s_wave_speed"))
    unit, energy, damping = ct.k_unit(p, sigma, mu), p["b"] * sigma * p["dc"], mu / (2 * cs)
    zone = max(4, int(cut * p["Lb"] / p["ds"]))
    t, f = pa.open_series(d)
    vm = pa.max_slip_rate(d)
    n = len(pa.fast_intervals(t, vm))
    print("%s a/b %.3f W/L_b %.1f, K in (2 mu b sigma dc)^(1/2)" % (d, p["a"] / p["b"], p["W"] / p["Lb"]))
    print("  %5s %6s %6s %6s %6s %10s %8s %8s" % ("h/W", "load", "slide", "damp", "sum", "(g+gd)^1/2", "g^(1/2)", "K(S)"))
    last_full, after_full = None, False
    for k, (i, a, b) in enumerate(ct.ruptures(t, vm, log_v_after)):
        full = ct.breaks_surface(f[a, pa.SLIP], f[b, pa.SLIP], p)
        if last_full is not None and k >= n - LISTED:
            r = Rupture(np.array(f[a:b + 1]), t[i])
            length = (r.v[:, :int(p["nvw"])].max(0) > pa.LOG_V_EVENT).sum() * p["ds"] / p["W"]
            print(" event at %.4f yr, rupture length %.2f W, full %i, after full %i, S/dc %.0f" %
                  (t[i] / pa.YR, length, full, after_full, (t[i] - last_full[1]) * p["vpl"] / p["dc"]))
            print_rupture(r, last_full, p, mu, damping, unit, energy, zone)
        after_full = full
        if full:
            last_full = np.array(f[b, pa.TAU]) * 1e6, t[b]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+", metavar="rundir")
    ap.add_argument("--cut", type=float, default=CUT)
    ap.add_argument("--ref", type=float, default=ct.LOG_V_AFTER)
    a = ap.parse_args()
    for d in a.runs:
        budget(d, a.cut, a.ref)


if __name__ == "__main__":
    main()
