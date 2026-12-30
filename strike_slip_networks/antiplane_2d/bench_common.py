#!/usr/bin/env python3
"""
bench_common.py: shared by the bench_*.py scripts, which compare runs with Fig. 2a of Cattania (2019) (cattania_fig2a.txt, digitised).

A case is (a/b, b, W/L_inf as published). The published L_inf is 1.32 times ours for mu 30 GPa, so a run at the published W in m has 4/3
times the published W/L_inf in our units (SAME_W). N: earthquakes per cycle = events / full ruptures after the first quarter of the
run, nan without events or without a full rupture; events above 0.1 m/s (the published threshold), merged within one hour.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import antiplane as pa              # noqa: E402
import plot_phase_diagram as ppd    # noqa: E402

SAME_W = 4.0 / 3.0


def published():
    """{case: N} read from Fig. 2a"""
    return {tuple(float(q) for q in w[:3]): float(w[3]) for w in pa.read_table("cattania_fig2a.txt")}


def run_size(case, factor):
    """W/L_inf of the run in our units, rounded as in the directory names"""
    return float("%.4g" % (case[2] * factor)) if factor != 1.0 else case[2]


def run_dir(rd, case, factor=SAME_W):
    """directory of a case in the set rd"""
    return os.path.join(rd, pa.run_name("aging", case[1], case[0], run_size(case, factor)))


def events_per_cycle(s):
    """N from the statistics of a run (check_runs.load)"""
    return s["n"] / s["nfull"] if s["nfull"] else np.nan


def read_set(rd, cases, factor=SAME_W):
    """{case: statistics} of the finished runs in the set rd, empty if there is no such directory"""
    if not os.path.isdir(rd):
        return {}
    runs = ppd.read(rd)
    found = {case: runs.get(("aging", case[1], case[0], run_size(case, factor))) for case in cases}
    return {case: s for case, s in found.items() if s is not None}


def numbers(rd, cases, factor=SAME_W):
    """{case: N} of the finished runs in the set rd"""
    return {case: events_per_cycle(s) for case, s in read_set(rd, cases, factor).items()}


def text(numbers_of_set, case):
    """N as text, "-" if the case is not finished"""
    return "%.2f" % numbers_of_set[case] if case in numbers_of_set else "-"


class Agreement:
    """published and computed N of the given cases: ok events here; same_class full ruptures only or partial ones in both; both partial
    ruptures in both; ratio N here over the published one where both; other the cases of another class"""

    def __init__(self, reference, computed, cases):
        self.cases = list(cases)
        self.theirs = np.array([reference[k] for k in self.cases])
        self.ours = np.array([computed[k] for k in self.cases])
        self.ok = np.isfinite(self.ours)
        partial_theirs, partial_ours = self.theirs > pa.N_PARTIAL, self.ours > pa.N_PARTIAL
        self.same_class = self.ok & (partial_theirs == partial_ours)
        self.both = self.ok & partial_theirs & partial_ours
        self.either = self.ok & (partial_theirs | partial_ours)
        self.ratio = self.ours[self.both] / self.theirs[self.both]
        self.other = [k + (x, y) for k, x, y, ok, same in zip(self.cases, self.theirs, self.ours, self.ok, self.same_class) if ok and not same]

    def within(self, limit):
        """number of cases with partial ruptures in both whose N differ by at most the fraction limit"""
        return int((np.abs(self.ratio - 1) <= limit).sum())


def full_times(d):
    """onset [yr] of all events of a run and whether they are full ruptures, the first quarter included"""
    r = pa.whole_sequence(d)
    return r["on"], r["full"]
