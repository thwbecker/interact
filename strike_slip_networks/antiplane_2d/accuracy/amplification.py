"""
amplification.py W/hc: why does the uniform fault of Wu & Chen ("two" in setups.py, aging law) amplify any error? A mirror-symmetric cycle and, along it, the
linearised equations for an infinitely small antisymmetric disturbance that is added at 15 percent of the cycle. Against theory: a zone of length L that
creeps uniformly at v, held at both ends, so that the longest disturbance has the wave number k = pi/L. With x = d ln v, q = d ln theta, time in dc/v:

    a x' = (b - kappa) x + b q,    q' = -x - q,    kappa = G k dc/(2 sigma)

which grows if kappa < b - a, i.e. L > (pi^2/4) hc = 2.5 hc, and for long zones as exp((b/a - 1) s/dc), s the slip of the zone. Nothing is fitted.
Zone: cells from the end faster than vpl/10, v their mean rate. Growth: logarithm of the largest d ln v.
"""
import sys

import numpy as np
from scipy.integrate import DOP853

from setups import CS, DC, G, HC, SIGMA, VPL, YR, Setup

TOL, FAST, START = 1e-10, np.log(0.01 / VPL), 0.15
x_hc = float(sys.argv[1])
s = Setup("two", x_hc)
n, m = s.n, s.n // 2
asig, bsig, eta = s.a[:m] * SIGMA, s.b[:m] * SIGMA, G / (2 * CS)
d = np.arange(n) * s.h
column = G / (2 * np.pi) * s.h / ((d - s.h / 2) * (d + s.h / 2))
K = column[np.abs(np.arange(n)[:, None] - np.arange(n)[None, :])]
other = K[:m, :m - 1 - n:-1][:, :m]                         # stress from the mirrored half
K_sym, K_anti = K[:m, :m] + other, K[:m, :m] - other


def cycle(t, y):
    """d ln v/dt and d ln theta/dt, theta in dc/vpl"""
    v = VPL * np.exp(y[:m])
    dq = VPL / DC * (np.exp(-y[m:2 * m]) - np.exp(y[:m]))
    return np.r_[(K_sym @ (v - VPL) - bsig * dq) / (asig + eta * v), dq]


def with_disturbance(t, y):
    dy = cycle(t, y)
    v, x, q = VPL * np.exp(y[:m]), y[2 * m:3 * m], y[3 * m:]
    dq = -VPL / DC * np.exp(-y[m:2 * m]) * q - v / DC * x
    dx = (K_anti @ (v * x) - bsig * dq - dy[:m] * eta * v * x) / (asig + eta * v)
    return np.r_[dy, dx, dq]


def growth_rate(length, v):
    """of the longest disturbance, 1/s"""
    a, b, kappa = s.a[0], s.b[0], G * np.pi / length * DC / (2 * SIGMA)
    return max(0.0, np.linalg.eigvals([[(b - kappa) / a, b / a], [-1, -1]]).real.max()) * v / DC


def solver(f, t, y, atol):
    return DOP853(f, t, y, np.inf, rtol=TOL, atol=atol, first_step=1.0, max_step=0.01 * YR)


# three onsets, and the state at START after the second
ln = np.log1p(1e-3 * np.random.default_rng(3).uniform(-1, 1, m))
run, onsets, moving, kept = solver(cycle, 0.0, np.r_[ln, -ln], TOL), [], False, None
while len(onsets) < 3:
    run.step()
    top = run.y[:m].max()
    if top > FAST and not moving:
        onsets.append(run.t)
    moving = top > FAST - (np.log(2) if moving else 0)
    if len(onsets) == 2 and kept is None and run.t > onsets[1] + START * (onsets[1] - onsets[0]):
        kept = run.t, run.y.copy()
period = onsets[2] - onsets[1]

xi = np.random.default_rng(5).uniform(-1, 1, m)
run = solver(with_disturbance, kept[0], np.r_[kept[1], xi, np.zeros(m)], np.r_[np.full(2 * m, TOL), np.full(2 * m, 1e-3)])
t, zone, speed, size = [], [], [], []
while run.y[:m].max() < FAST:
    run.step()
    creeps = run.y[:m] > np.log(0.1)
    cells = m if creeps.all() else max(1, int(np.argmin(creeps)))
    t.append(run.t)
    zone.append(cells * s.h)
    speed.append(np.exp(run.y[:cells]).mean())
    size.append(np.log(np.abs(run.y[2 * m:3 * m]).max()))
t = np.array(t)
rate = np.array([growth_rate(z, v * VPL) for z, v in zip(zone, speed)])
theory = np.r_[0, np.cumsum(0.5 * (rate[1:] + rate[:-1]) * np.diff(t))]
print("W/hc %g: cycle %.4f yr, plate motion in it %.0f dc" % (x_hc, period / YR, period * VPL / DC))
print("time/cycle  zone/hc  v/vpl   ln(growth): computed  theory")
for phase in (0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.98):
    i = np.searchsorted(t, onsets[1] + phase * period)
    if i < len(t):
        print("%10.2f %8.2f %6.2f %21.1f %7.1f" % (phase, zone[i] / HC, speed[i], size[i], theory[i]))
