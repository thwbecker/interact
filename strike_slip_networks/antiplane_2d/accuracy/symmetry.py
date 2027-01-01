"""
symmetry.py W/hc noise [seed] [cells per hc] [tolerance] [events]: recurrence time, kind of sequence (F full, p partial rupture) and starting end of the uniform fault of Wu & Chen ("two" in setups.py, aging law)
with an exactly mirror-symmetric matrix and known errors in it: each entry times 1 + noise xi, xi uniform in -1..1. Without errors the
ends are equivalent, so that the start decides which one breaks first. noise "half": only half of the fault is computed and mirrored, so that
no asymmetry can develop: the limit without any error. Independent solver as in sensitivity.py, tolerance 1e-10 by default, ten events.
Full: at least 0.9 of the cells were faster than 0.01 m/s, as in bench_wuchen.py; the recurrence time is that of the full ruptures.
"""
import sys

import numpy as np
from scipy.integrate import DOP853

from setups import CS, DC, G, SIGMA, VPL, YR, Setup

x, half = float(sys.argv[1]), sys.argv[2] == "half"
noise = 0.0 if half else float(sys.argv[2])
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
s = Setup("two", x, int(sys.argv[4]) if len(sys.argv) > 4 else 20)
n, eta, asig, bsig = s.n, G / (2 * CS), s.a * SIGMA, s.b * SIGMA
d = np.arange(n) * s.h                                      # the matrix depends on the distance only
column = G / (2 * np.pi) * s.h / ((d - s.h / 2) * (d + s.h / 2))
K = column[np.abs(np.arange(n)[:, None] - np.arange(n)[None, :])]
if noise > 0:
    K = K * (1 + noise * np.random.default_rng(99).uniform(-1, 1, K.shape))
TOL, LEVEL, EVENTS = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-10, np.log(0.01 / VPL), int(sys.argv[6]) if len(sys.argv) > 6 else 10


def rate(t, y):
    v = VPL * np.exp(y[:n])
    dq = VPL / DC * np.exp(-y[n:]) * (1 - np.exp(y[:n] + y[n:]))
    return np.r_[(K @ (v - VPL) - bsig * dq) / (asig + eta * v), dq]


ln = np.log(s.start(seed, 0.5) / VPL)
if half:
    m = n // 2                                              # an even number of cells
    K = K[:m, :m] + K[:m, :m - 1 - n:-1][:, :m]
    asig, bsig, ln, n = asig[:m], bsig[:m], ln[:m], m
solver = DOP853(rate, 0.0, np.r_[ln, -ln], np.inf, rtol=TOL, atol=TOL, first_step=1.0, max_step=0.01 * YR)
onsets, last, ends, broken, moving, waiting = [], -1.0, "", [], False, False
while len(onsets) < EVENTS or moving:
    solver.step()
    u = solver.y[:n]
    top = u.max()
    if not moving and top > LEVEL:
        moving = True
        if solver.t / YR - last > 3600 / YR:                # otherwise still the same earthquake
            if waiting:
                ends += "-"                                 # the event before reached neither end
            waiting = True
            onsets.append(solver.t / YR)
            broken.append(np.zeros(n, bool))
    elif moving and top < LEVEL - np.log(2):
        moving, last = False, solver.t / YR
    if moving:
        broken[-1] |= u > LEVEL
    if waiting and (u[0] if half else max(u[0], u[-1])) > LEVEL:
        ends += "b" if half else str(int(u[-1] > u[0]))
        waiting = False
full = np.array([b.mean() >= 0.9 for b in broken])
print("W/hc %g c%g noise %s tol %g seed %i %s ends %s intervals %s" % (x, s.n / x, sys.argv[2], TOL, seed, "".join("F" if f else "p" for f in full), ends,
      np.diff(np.array(onsets)[full]).round(4)), flush=True)
