#!/usr/bin/env python3
"""
fd_table.py [out.txt]: fully dynamic aging-law runs near the onset, one line per a/b and W/L_inf, for plot_phase_diagram.py --fd (default
output ../fd_runs.txt). Events of the first quarter of a run are left out, as for the quasi-dynamic runs; the column part2 counts
partial ruptures after the second event instead. For each case the run with the finest cells is used, with equal cells the finished longer
one (*long, long.sh), then the one with the corrected slip-rate record of 2026-12-24 (new_*).
"""
import glob
import os
import re
import sys
import warnings

import fdev
import antiplane as pa              # found through fdev

HERE = os.path.dirname(os.path.abspath(__file__))
NAME = r"(new_)?a([\d.]+)_([\d.]+)_c(8|15)v1(long)?$"
CELLS = {"8": 7.7, "15": 15.4}          # cells per min(L_inf, L_b) by the number in the directory name
FEWEST = 6                              # events needed


def summary(d):
    """(a/b, W/L_inf), rank among the runs of the same case, and the columns of the table; None if the run is not used"""
    m = re.match(NAME, os.path.basename(d))
    if not m:
        return None
    corrected, ab, x, cells, longer = m.groups()
    done = pa.run_finished(d)
    try:
        r = fdev.sequence(d)
    except (OSError, IndexError, ValueError):       # no event yet
        return None
    if len(r["on"]) < FEWEST or (longer and not done):
        return None
    p = pa.params(d)
    full = r["full"][r["on"] > pa.SKIP * (r["stop"] if done else r["on"][-1])]
    rank = (CELLS[cells], bool(longer), bool(corrected))
    return (float(ab), float(x)), rank, (CELLS[cells], p["W"] / p["Lb"], len(full), full.sum(), pa.events_per_full(full),
                                         (~r["full"][2:]).sum(), done, os.path.basename(d))


def main():
    warnings.simplefilter("ignore")
    best = {}
    for d in sorted(glob.glob(os.path.join(HERE, "*a*v1*"))):
        s = summary(d)
        if s and (s[0] not in best or s[1] > best[s[0]][0]):
            best[s[0]] = s[1:]
    out = ["#%5s %7s %6s %8s %7s %5s %7s %6s %5s  %s" % ("a/b", "W/Linf", "cells", "W/Lb", "events", "full", "alpha", "part2", "done", "run")]
    out += ["%6.3f %7g %6.1f %8.1f %7d %5d %7.3f %6d %5d  %s" % (case + row) for case, (_, row) in sorted(best.items())]
    open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "fd_runs.txt"), "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
