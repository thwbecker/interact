#!/usr/bin/env python3
"""
crack_tip.py: stress intensity K at the upper tip of a crack h < z < L below a free surface (z depth, antiplane), and the ruptures of
an all-cell series with the states before and after them; used by ktip.py, tip_budget.py and report_checks.py.
"""
import numpy as np
from scipy.special import ellipk

import antiplane as pa

LOG_V_BEFORE = -6.0                     # log10 of the max slip rate [m/s] below which a rupture has not started yet
LOG_V_AFTER = -2.0                      # and below which it has ended; the series is dense only above 1e-3 m/s


def traction(z, a):
    """traction/mu at depth z from unit slip below a"""
    return -(1 / (z - a) - 1 / (z + a)) / (2 * np.pi)


def tip_functional(h, bottom, cells, k_cell):
    """cell centers c and weights w of the crack h < z < bottom: K/mu = - w.t for tractions t/mu to be cancelled on the crack.
    K is taken from the slip at the cell k_cell behind the tip; the cells are finer toward both ends"""
    th = np.linspace(0, np.pi, cells + 1)
    edges = h + (bottom - h) * (1 - np.cos(th)) / 2
    c = 0.5 * (edges[1:] + edges[:-1])
    m = traction(c[:, None], edges[None, :-1]) - traction(c[:, None], edges[None, 1:])
    unit = np.zeros(cells)
    unit[k_cell] = np.sqrt(2 * np.pi / (c[k_cell] - h)) / 4
    return c, np.linalg.solve(m.T, unit)


def k_uniform_slip(e):
    """closed form of K/(mu S) W^(1/2) for uniform slip S below W and a crack from e W to W (Cattania 2019, SI eq. 12)"""
    return np.sqrt(np.pi) / (2 * ellipk(1 - e * e) * np.sqrt(e * (1 - e * e)))


def k_unit(p, sigma, mu):
    """factor from K/mu with lengths in W to K in units of (2 mu b sigma dc)^(1/2), in which friction alone needs g^(1/2)"""
    return mu / np.sqrt(2 * mu * p["b"] * sigma * p["dc"] * p["W"])


def ruptures(t, vm, log_v_after=LOG_V_AFTER):
    """(first record above 0.1 m/s, last record before it with slip rates below 1e-6 m/s, first record after it with slip rates below
    10^log_v_after m/s) of each rupture, for times t [s] and log10 of the max slip rate vm; without one that the series ends in"""
    for i, j in pa.fast_intervals(t, vm):
        a, b = i, j
        while a > 0 and vm[a] > LOG_V_BEFORE:
            a -= 1
        while b < len(t) - 1 and vm[b] > log_v_after:
            b += 1
        if vm[b] > log_v_after:
            return
        yield i, a, b


def breaks_surface(before, after, p):
    """full rupture, from the slip [m] of all cells before and after it"""
    return (after[0] - before[0]) / p["dc"] > pa.SURF_DC
