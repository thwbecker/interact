"""
growth.py name W/hc [law]: growth of small disturbances over one cycle, solver of sensitivity.py.
scan: shift of the next onset for disturbances of 1e-9 to 1e-2 a sigma at 20 per cent of the cycle; growth: largest difference in ln v inside
the velocity-weakening part between disturbed (1e-8) and undisturbed run, and length of the creeping part of it (v > vpl/10) over L_inf
"""
import sys

import numpy as np

import sensitivity as se
from setups import A, B, HC, VPL, YR

s, n = se.s, se.n
ln = np.log(s.start() / VPL)
y0 = np.r_[ln, -ln]
first, _, _ = se.run(y0, 0.0, 4)
T = first[3] - first[2]
t = first[2] + 0.2 * T
_, _, (y,) = se.run(y0, 0.0, 3, [t])
xi = np.random.default_rng(7).uniform(-1, 1, n)


def start(eps):
    return np.r_[y[:n] + eps * xi, y[n:]]


base, place, _ = se.run(start(0), t, 1)
tag = "%s %g %s" % (se.name, se.x, se.law)
print("%s cycle %.4f yr place %.3f" % (tag, T / YR, place[0]), flush=True)
times = first[2] + np.linspace(0.21, 0.995 * (base[0] - first[2]) / T, 14) * T
_, _, u = se.run(start(0), t, 1, times)
_, _, w = se.run(start(1e-8), t, 1, times)
l_inf = HC * (B - A) / (B - A)                               # equal to hc for a/b 0.5
for q, p, r in zip(times, u, w):
    creep = (np.exp(p[:n]) > 0.1) & s.weak
    up = np.flatnonzero(s.weak)
    edge = (creep[up][::-1] if se.name.startswith("one") else creep[up])
    run_length = len(edge) if edge.all() else int(np.argmin(edge))
    print("%s growth phase %.3f  max dln v %.2e  creeping from the end %.2f L_inf  vmax/vpl %.2f" % (
        tag, (q - first[2]) / T, np.abs((r - p)[:n][s.weak]).max(), run_length * s.h / l_inf, np.exp(p[:n][s.weak].max())), flush=True)
for eps in (1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2):
    on, pl, _ = se.run(start(eps), t, 1)
    print("%s scan eps %.0e shift/cycle %.3e place %.3f" % (tag, eps, (on - base)[0] / T, pl[0]), flush=True)
