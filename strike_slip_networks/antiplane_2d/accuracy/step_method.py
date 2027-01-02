#!/usr/bin/env python3
"""
step_method.py W/hc [options]: what the recurrence time of a uniform fault without a creeping part depends on besides the equations: the order of the time
steps, which quantities are stored, how the constant loading is added, and the rounding error of each step. Independent of rsf_solve, but each of
its choices can be made here too. Fault "two" of setups.py (Wu & Chen, 2014), aging law, matrix without errors.

One line per run: steps, evaluations, number of partial ruptures (less than 0.9 of W faster than 0.01 m/s), mean time between full ruptures
after the third with its standard error and the scatter, and the end at which each rupture starts. README.md has the results.
Model D of the paper at W/hc 31.5 takes about ten minutes for 50 events with --order 8 and an hour with --order 5.
"""
import argparse
import math
import sys

import numpy as np
from scipy.integrate import DOP853, RK45
from scipy.integrate._ivp import rk

from setups import CS, DC, G, SIGMA, VPL, YR, Setup

FAST = 0.01                                                 # m/s, slip rate of an earthquake


def arguments():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("x", type=float, metavar="W/hc")
    p.add_argument("--a_over_b", type=float, default=0.25)
    p.add_argument("--b", type=float, default=0.004)
    p.add_argument("--cells", type=int, default=20, help="per hc")
    p.add_argument("--events", type=int, default=50)
    p.add_argument("--seed", type=int, default=1, help="of the disturbance of the start")
    p.add_argument("--order", type=int, choices=(5, 8), default=8,
                   help="8: DOP853; 5: 5dp with the error control of rsf_solve, i.e. the largest error of all cells, steps changed by 0.5 to 2")
    p.add_argument("--tol", type=float, default=1e-12, help="in ln v; with --full relative to stress and state, as -rtol")
    p.add_argument("--full", action="store_true", help="store tau and psi, as rsf_solve until 2027-01-01, instead of tau - f0 sigma and psi - f0")
    p.add_argument("--f0", type=float, default=0.6)
    p.add_argument("--loading", choices=("difference", "rounded", "exact"), default="difference",
                   help="K (v - vpl), or K v plus a constant that has the rounding error of the sum (rsf_solve until 2027-01-01) or none (now)")
    p.add_argument("--carry", action="store_true", help="add what was lost by rounding in a step to the next one")
    return p.parse_args()


class Fault:
    """equations of the uniform fault in the chosen variables y = (stress, state)"""
    def __init__(self, a):
        s = Setup("two", a.x, a.cells, a.a_over_b, a.b)
        d = np.arange(s.n) * s.h                            # the matrix depends on the distance only
        column = G / (2 * np.pi) * s.h / ((d - s.h / 2) * (d + s.h / 2))
        self.K = column[np.abs(np.arange(s.n)[:, None] - np.arange(s.n)[None, :])]
        self.n, self.a, self.b, self.eta = s.n, s.a, s.b, G / (2 * CS)
        self.stored = a.f0 if a.full else 0.0               # friction contained in the variables
        self.f0 = a.f0
        self.calls = 0
        if a.loading == "difference":
            self.loading = None
        elif a.loading == "rounded":
            self.loading = -(self.K @ np.full(s.n, VPL))
        else:
            self.loading = np.array([-math.fsum(row) * VPL for row in self.K])
        ln = np.log(s.start(a.seed, 0.5) / VPL)
        self.y0 = np.r_[(self.stored + (self.a - self.b) * ln) * SIGMA, self.stored - self.b * ln]

    def exponentials(self, y):
        """forward and backward part of 2 sinh(tau/(a sigma)) exp(-psi/a)"""
        q = y[:self.n] / (self.a * SIGMA)
        forward = np.exp(q - y[self.n:] / self.a)
        backward = np.exp(-q - (y[self.n:] + 2 * (self.f0 - self.stored)) / self.a)
        return forward, backward

    def slip_rate(self, y):
        forward, backward = self.exponentials(y)
        return VPL * (forward - backward)

    def rate(self, _, y):
        self.calls += 1
        forward, backward = self.exponentials(y)
        v = VPL * (forward - backward)
        state = self.b / DC * (VPL * np.exp((self.stored - y[self.n:]) / self.b) - v)
        stress = self.K @ (v - VPL) if self.loading is None else self.K @ v + self.loading
        stress = (stress + self.eta * v / self.a * state) / (1 + self.eta * VPL * (forward + backward) / (self.a * SIGMA))
        return np.r_[stress, state]


def solver(a, fault):
    if a.order == 5:
        rk.norm = lambda error: np.abs(error).max()
        rk.MIN_FACTOR, rk.MAX_FACTOR = 0.5, 2.0
    smallest = 3e-14                                        # relative tolerance below which scipy warns
    if a.full:
        rtol, atol = max(a.tol, smallest), 0.0
    else:
        rtol, atol = smallest, a.tol * np.r_[fault.a * SIGMA, fault.a]
    return (DOP853 if a.order == 8 else RK45)(fault.rate, 0.0, fault.y0, np.inf, rtol=rtol, atol=atol, first_step=1.0, max_step=0.01 * YR)


def step_with_carry(s, carry):
    """repeat the sum of the last step, old state plus increment, with the error carried over (two-sum); returns the new error"""
    increment = s.h_previous * (s.K[:s.n_stages].T @ s.B) + carry
    new = s.y_old + increment
    z = new - s.y_old
    s.y = new
    return (s.y_old - (new - z)) + (increment - z)


def main():
    a = arguments()
    fault = Fault(a)
    s = solver(a, fault)
    onsets, broken, ends = [], [], ""
    carry, steps, last, moving = np.zeros(2 * fault.n), 0, -1.0, False
    while len(onsets) < a.events or moving:
        s.step()
        steps += 1
        if s.status != "running":
            print("the step became too small at %.2f yr" % (s.t / YR))
            break
        if a.carry:
            carry = step_with_carry(s, carry)
        v = fault.slip_rate(s.y)
        if not moving and v.max() > FAST:
            moving = True
            if s.t / YR - last > 3600 / YR:                 # otherwise still the same earthquake
                onsets.append(s.t / YR)
                broken.append(np.zeros(fault.n, bool))
                ends += str(int(v[-1] > v[0]))
        elif moving and v.max() < FAST / 2:
            moving, last = False, s.t / YR
        if moving:
            broken[-1] |= v > FAST
    full = np.array([q.mean() >= 0.9 for q in broken])
    intervals = np.diff(np.array(onsets)[full])[3:]
    print(" ".join(sys.argv[1:]), "| steps %i evaluations %i partial %i" % (steps, fault.calls, (~full).sum()), end=" ")
    if len(intervals):
        print("| %i intervals, mean %.4f +- %.4f yr, scatter %.4f" %
              (len(intervals), intervals.mean(), intervals.std() / len(intervals) ** 0.5, intervals.std()), end=" ")
    print("| ends", ends, flush=True)


if __name__ == "__main__":
    main()
