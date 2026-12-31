"""
sensitivity.py name W/hc [law]: how far does a small stress disturbance move the next earthquakes? Independent solver (8th order, all cells in
ln v and ln theta, relative and absolute tolerance 1e-10), so that its own errors stay below the disturbance. After three cycles a disturbance
eps a sigma xi (xi uniform in -1..1, on all cells) is added at a fraction of the cycle, and the onsets of the next two earthquakes are compared
with those of the undisturbed run. xi is symmetric, antisymmetric or neither about the centre of the velocity-weakening part.
"""
import sys

import numpy as np
from scipy.integrate import DOP853

from setups import A_CREEP, CS, DC, G, SIGMA, VPL, YR, Setup

name, x, law = sys.argv[1], float(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else "aging"
s = Setup(name, x)
K, n, eta, asig, bsig = s.kernel(), s.n, G / (2 * CS), s.a * SIGMA, s.b * SIGMA
TOL, V_EVENT, MERGE = 1e-10, 0.01, 0.01 * YR


def rate(t, y):
    v = VPL * np.exp(y[:n])
    omega = np.exp(y[:n] + y[n:])                           # v theta/dc
    dq = VPL / DC * np.exp(-y[n:]) * ((1 - omega) if law == "aging" else -omega * (y[:n] + y[n:]))
    return np.r_[(K @ (v - VPL) - bsig * dq) / (asig + eta * v), dq]


def run(y, t, events, keep=()):
    """from t until a number of onsets; onset times [s], place of the onset (0..1 along W), states at the times keep"""
    solver = DOP853(rate, t, y, np.inf, rtol=TOL, atol=TOL, first_step=1.0, max_step=0.01 * YR)
    onsets, place, states, moving, keep = [], [], [], bool(y[:n].max() > np.log(V_EVENT / VPL)), list(keep)
    level = np.log(V_EVENT / VPL)
    while len(onsets) < events or keep:
        before = solver.y[:n].max()
        solver.step()
        now = solver.y[:n].max()
        while keep and solver.t >= keep[0]:
            states.append(solver.dense_output()(keep.pop(0)))
        if not moving and now > level:
            moving = True
            if onsets and solver.t - onsets[-1] < MERGE:       # still the same earthquake
                continue
            onsets.append(solver.t_old + (level - before) / (now - before) * (solver.t - solver.t_old))
            place.append((s.z[np.argmax(solver.y[:n])] - s.z[s.weak][0]) / s.W)
        elif moving and now < level - np.log(2):
            moving = False
    return np.array(onsets), np.array(place), states


def main():
    ln = np.log(s.start() / VPL)
    first, where, _ = run(np.r_[ln, -ln], 0.0, 5)
    t3, t4 = first[2], first[3]
    print("# %s W/hc %g %s: onsets [yr] %s intervals %s places %s" % (name, x, law, first / YR, np.diff(first) / YR, where.round(3)), flush=True)
    phases = (0.05, 0.2, 0.4, 0.6, 0.8, 0.9, 0.97)
    _, _, states = run(np.r_[ln, -ln], 0.0, 5, [t3 + p * (t4 - t3) for p in phases])
    weak = np.flatnonzero(s.weak)
    for p, y in zip(phases, states):
        t = t3 + p * (t4 - t3)
        base, base_place, _ = run(y, t, 2)
        for kind in ("any", "sym", "anti"):
            for eps in (1e-6, 1e-4):
                xi = np.random.default_rng(7).uniform(-1, 1, n)
                mirror = xi.copy()
                mirror[weak] = xi[weak[::-1]]
                xi = {"any": xi, "sym": (xi + mirror) / 2, "anti": np.where(s.weak, (xi - mirror) / 2, 0)}[kind]
                on, place, _ = run(np.r_[y[:n] + eps * xi, y[n:]], t, 2)
                print("%-7s %4.0f %-5s phase %.2f %-4s eps %.0e  shift/cycle %10.2e %10.2e  gain %9.2e %9.2e  place %.3f %.3f (%.3f %.3f)" % (
                    name, x, law, p, kind, eps, *((on - base) / (t4 - t3)), *(np.abs(on - base) / (t4 - t3) / eps), *place, *base_place), flush=True)


if __name__ == "__main__":
    main()
