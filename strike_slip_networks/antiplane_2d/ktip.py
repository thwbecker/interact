#!/usr/bin/env python3
"""
ktip.py rundir ... : Cattania's (2019) condition for a full rupture, tested with the measured slip of the creeping zone, for runs with
an all-cell series (series.bin).

For each event that follows a full rupture, D(z) is the slip of all cells between the end of that rupture (max slip rate back below
1e-2 m/s, so that afterslip is included) and the start of the event (last record with less than 1e-6 m/s everywhere). K is computed at
the tip h of a crack h < z < W without stress change (the published assumption: no net stress change of the velocity-weakening part
over a cycle), driven by D below W and by the slip S = vpl dt below the grid. The minimum over h is given in units of
(2 mu b sigma dc)^(1/2), so that friction alone needs K > g^(1/2).

Columns: law, a/b, W/L_inf, event length [W], 1 if it slips the surface, S [dc], D at the first creeping cell [dc], min K for uniform
slip S, for uniform slip D(W) and for the slip D(z), and h/W of the last. No parameter is fitted. The condition leaves out radiation
damping, slip of the creeping zone during the event and stress changes behind the tip (see tip_budget.py).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import antiplane as pa              # noqa: E402
import crack_tip as ct              # noqa: E402

CELLS, K_CELL = 400, 12             # cells of the crack, cell from which K is taken
TIPS = np.array([0.03, 0.05, 0.08, 0.12, 0.16, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.7, 0.8])


def smallest_k(edges, slip, weights):
    """min over the tips of K/mu for slip[i] between the depths edges[i] and edges[i+1], the last below its edge, and that tip"""
    jump = np.diff(np.concatenate(([0.0], slip)))
    k = np.array([-w @ (ct.traction(c[:, None], edges[None, :]) @ jump) for c, w in weights])
    return k.min(), TIPS[k.argmin()]


def events(d, weights):
    """parameters and the columns from the event length on, for each event of the run d after a full rupture"""
    p = pa.params(d)
    unit = ct.k_unit(p, pa.option(d, "-sigma_init"), pa.option(d, "-shear_modulus"))
    nv, n, ds = int(p["nvw"]), int(p["nvw"] + p["nvs"]), p["ds"] / p["W"]
    edges = np.append(np.arange(nv, n) * ds, n * ds)
    t, f = pa.open_series(d)
    k_one = smallest_k(np.array([1.0]), np.array([1.0]), weights)[0]
    last_full, out = None, []
    for _, a, b in ct.ruptures(t, pa.max_slip_rate(d)):
        before, after = np.array(f[a, pa.SLIP], float), np.array(f[b, pa.SLIP], float)
        full = ct.breaks_surface(before, after, p)
        length = (np.array(f[a:b + 1, pa.LOG_V]).max(0) > pa.LOG_V_EVENT).sum() * ds
        if last_full is not None:
            slip0, t0 = last_full
            s = (t[a] - t0) * p["vpl"]
            creep = np.append(before[nv:] - slip0[nv:], s)
            k, h = smallest_k(edges, creep, weights)
            out.append((length, int(full), s / p["dc"], creep[0] / p["dc"], k_one * s * unit, k_one * creep[0] * unit, k * unit, h))
        last_full = (after, t[b]) if full else None
    return p, out


def main():
    if len(sys.argv) < 2 or sys.argv[1] in ("-h", "--help"):
        sys.exit(__doc__)
    weights = [ct.tip_functional(h, 1.0, CELLS, K_CELL) for h in TIPS]
    print("#law a/b W/Linf length surface S D(W) K(S) K(D(W)) K(D(z)) h/W")
    for d in sys.argv[1:]:
        p, rows = events(d, weights)
        for r in rows:
            print("%-5s %.3f %6g  %5.2f %i  %6.1f %6.1f  %6.2f %6.2f %6.2f  %.2f" % ((p["law"], p["a"] / p["b"], p["X"]) + r))


if __name__ == "__main__":
    main()
