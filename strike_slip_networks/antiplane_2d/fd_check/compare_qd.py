#!/usr/bin/env python3
"""
compare_qd.py [suffix [a/b ...]]: fully dynamic runs a<a/b>_<W/L_inf>_<suffix> (default suffix c8v1) next to the quasi-dynamic runs with the same
input (<name>qd). For both: number of events and of partial ruptures after the first two events, which depend on the initial state, and
the slip deficit S since the previous full rupture over S_c = 0.876 (2 pi g W/L_b)^(1/2) dc, median for the events that break the fault
and those that stop, with g 405 (measured at a/b 0.5, not at the others). "*": run not finished. Last lines: the threshold of S/S_c that
separates the two kinds best; each run counts once.
"""
import glob
import os
import re
import sys

import numpy as np

import fdev
import antiplane as pa              # found through fdev

HERE = os.path.dirname(os.path.abspath(__file__))
G = 405.0
MODELS = {"FD": lambda d: fdev.events(d)[0][:, :2].T, "QD": lambda d: fdev.quasi_dynamic(d + "qd")}


def after_full(d, model):
    """number of events and of partial ones, S/S_c and kind (True: full) of the events after a full rupture; None if there are too few"""
    try:
        on, length = MODELS[model](d)
    except (OSError, IndexError, ValueError):
        return None
    if len(on) < 4:
        return None
    p = pa.params(d)
    s_c = 0.876 * (2 * np.pi * G * p["W"] / p["Lb"]) ** 0.5
    full = length >= pa.FULL_LENGTH
    s = np.append(np.nan, np.diff(on)) * pa.YR * p["vpl"] / p["dc"] / s_c
    used = [i for i in range(3, len(on)) if full[i - 1]]
    return len(on) - 2, int((~full[2:]).sum()), s[used], full[used]


def text(r):
    if r is None:
        return "too few events"
    n, partial, s, full = r
    return "%3i events %3i partial  S/S_c full %s stop %s" % (
        (n, partial) + tuple("%4.2f" % np.median(s[k]) if k.any() else "   -" for k in (full, ~full)))


def best_threshold(runs):
    """range of the thresholds with the smallest number of events on the wrong side, in runs"""
    cuts = np.arange(0.5, 2.5, 0.01)
    wrong = sum(np.array([np.mean((s > c) != full) for c in cuts]) for _, _, s, full in runs if len(s))
    best = cuts[wrong <= wrong.min() + 1e-9]
    return best[0], best[-1], wrong.min()


def main():
    if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help"):
        sys.exit(__doc__)
    suffix = sys.argv[1] if len(sys.argv) > 1 else "c8v1"
    wanted = [float(v) for v in sys.argv[2:]]
    cases = []
    for d in glob.glob(os.path.join(HERE, "a*_" + suffix)):
        m = re.match(r"a([\d.]+)_([\d.]+)_", os.path.basename(d))
        if m and (not wanted or float(m[1]) in wanted):
            cases.append((float(m[1]), float(m[2]), d))
    results = {model: [] for model in MODELS}
    for ab, x, d in sorted(cases):
        pair = {model: after_full(d, model) for model in MODELS}
        print("%-5g %4g | FD%s %s | QD %s" % (ab, x, " " if pa.run_finished(d) else "*", text(pair["FD"]), text(pair["QD"])))
        for model, r in pair.items():
            if r:
                results[model].append(r)
    for model, runs in results.items():
        if any((~full).any() for _, _, _, full in runs):
            print("%s: best threshold %.2f to %.2f S_c, %.1f of %i runs on the wrong side" % ((model,) + best_threshold(runs) + (len(runs),)))


if __name__ == "__main__":
    main()
