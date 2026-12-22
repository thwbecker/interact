#!/usr/bin/env python3
"""
compare_slip.py [-np N] [outfile]: how close is the slip law with two
state variables to the one-state slip law in a spring slider?

One-state law: b, dc. Two-state law: b1 + b2 = b, q = b2/b1, rho =
dc1/dc2, and dc1 such that the critical stiffness is the same,
(b - a) sigma/dc, as in ../../strike_slip_networks/antiplane_2d/
gen_antiplane.py. For a velocity jump the slip law weakens as
sum_k b_k ln(v/v0) (1 - exp(-slip/dc_k)), so that the fracture energy is
sigma ln(v/v0) (b1 dc1 + b2 dc2). The table gives its ratio to that of the
one-state law, Gc = (b1 dc1 + b2 dc2)/(b dc). qstar(ab, rho) is the b2/b1
for which Gc is 1 as well (besides the trivial q = 0).

Then integrates the nondimensional slider with radiation damping (time
in dc/v0, v0 = vpl, stress in a sigma) for several stiffnesses K/Kc,
start at 1.05 v0, and lists the second half of each run: mean interval of
the slip rate maxima, CV, stress range, log10 of the largest slip
rate [m/s] and the number of distinct stress maxima (2 percent).
"""
import math
import sys
from multiprocessing import Pool

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

B, SIG, V0, G, CS = 0.02, 50e6, 1e-9, 3e10, 3464.0
RHO0, Q0 = 0.048, 0.84                  # Gu et al. (1984), Becker (2000)


def kappa_c(be1, be2, r):
    """critical stiffness times dc1/(a sigma), as in slider2sv.py"""
    k0 = be1 - 1.0
    return (k0 + r * (2 * be1 + (be2 - 1) * (2 + r)) +
            math.sqrt(4 * r**2 * (k0 + be2) + (k0 + r**2 * (be2 - 1))**2)) / (2 * (1 + r))


def mapping(ab, q, r):
    """b1/a, b2/a, dc1/dc, dc2/dc and the fracture energy ratio"""
    be = 1.0 / ab
    be1, be2 = be / (1 + q), q * be / (1 + q)
    d1 = kappa_c(be1, be2, r) / (be - 1)
    return be1, be2, d1, d1 / r, (be1 * d1 + be2 * d1 / r) / be


def qstar(ab, r):
    """largest q > 0 where the fracture energy ratio falls through 1"""
    qs = np.logspace(-3, 3, 2000)
    g = np.array([mapping(ab, q, r)[4] for q in qs]) - 1.0
    i = np.where((g[:-1] > 0) & (g[1:] <= 0))[0]
    if len(i) == 0:
        return float("nan")
    return brentq(lambda q: mapping(ab, q, r)[4] - 1.0, qs[i[0]], qs[i[0] + 1])


def cycle(arg):
    """integrate one slider; q = 0 is the one-state law"""
    ab, q, r, kk = arg
    be1, be2, d1, d2, gc = mapping(ab, q, r) if q > 0 else (1.0 / ab, 0.0, 1.0, 1.0, 1.0)
    k = kk * (1.0 / ab - 1.0)
    eta = G / (2 * CS) * V0 / (ab * B * SIG)

    def rhs(t, u):
        x, p1, p2 = u
        e = math.exp(min(x, 60.0))
        f1 = -e / d1 * (p1 + be1 * x)
        f2 = -e / d2 * (p2 + be2 * x)
        return [(k * (1 - e) - f1 - f2) / (1 + eta * e), f1, f2]

    tmax = 60 * 30.0 / kk
    s = solve_ivp(rhs, (0, tmax), [math.log(1.05), 0.0, 0.0], method="LSODA", rtol=1e-8, atol=1e-10)
    if s.status != 0:
        return arg, None
    # maxima of the slip rate and extrema of the stress, from the time steps
    # of the solver (the stress is extreme at v = vpl, not at the slip rate
    # extrema)
    m = s.t > 0.5 * tmax
    t, u = s.t[m], s.y[:, m]
    x = u[0]
    y = u.sum(axis=0) + eta * np.exp(x)
    i = np.where((x[1:-1] > x[:-2]) & (x[2:] <= x[1:-1]) & (x[1:-1] > 0))[0] + 1
    if len(i) < 4:
        return arg, None
    tm = t[i]
    amp = y.max() - y.min()
    v = np.sort([y[p:q].max() for p, q in zip(i[:-1], i[1:])])
    nd = 1 + int(np.sum(np.diff(v) > 0.02 * max(amp, 1e-9)))
    dt = np.diff(tm)
    return arg, (dt.mean(), dt.std() / dt.mean(), amp, math.log10(V0) + x.max() / math.log(10), nd)


if __name__ == "__main__":
    np_ = 4
    w = sys.argv[1:]
    if w[:1] == ["-np"]:
        np_ = int(w[1])
        w = w[2:]
    out = open(w[0], "w") if w else sys.stdout
    abs_ = (0.1, 0.2, 0.3, 0.4, 0.5, 1 / 1.84, 0.625, 0.75)
    print("# fracture energy ratio and the b2/b1 that matches critical stiffness and fracture energy", file=out)
    print("# a/b    b1/a(q0) Gc(q0,rho0) | rho    qstar  b1/a  b2/a  dc1/dc  dc2/dc", file=out)
    for ab in abs_:
        g = mapping(ab, Q0, RHO0)
        for r in (0.048, 0.1, 0.2, 0.5):
            q = qstar(ab, r)
            m = mapping(ab, q, r)
            print("%6.3f  %6.3f %8.3f | %5.3f %7.3f %6.3f %6.3f %7.4f %7.3f" % ((ab, g[0], g[4], r, q) + m[:4]), file=out)
    jobs = []
    for ab in (0.3, 0.5, 1 / 1.84, 0.75):
        for q, r in ((0, 1), (Q0, RHO0), (qstar(ab, RHO0), RHO0), (qstar(ab, 0.2), 0.2), (Q0, 0.2), (Q0, 0.5)):
            for kk in (0.95, 0.9, 0.8, 0.5, 0.2, 0.05):
                jobs.append((ab, q, r, kk))
    print("# slider cycles (q 0: one-state slip law)", file=out)
    print("# a/b   b2/b1   rho  Gc   K/Kc | interval  CV  stress_range  log10_vmax  distinct", file=out)
    with Pool(np_) as pool:
        for (ab, q, r, kk), v in pool.imap(cycle, jobs):
            gc = mapping(ab, q, r)[4] if q > 0 else 1.0
            txt = "%8.2f %5.3f %7.2f %7.2f %4i" % v if v else "   no result"
            print("%6.3f %6.3f %6.3f %5.2f %5.2f | %s" % (ab, q, r, gc, kk, txt), file=out, flush=True)
