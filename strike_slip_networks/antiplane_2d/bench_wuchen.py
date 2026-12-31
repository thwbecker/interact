#!/usr/bin/env python3
"""
bench_wuchen.py [directory]: runs of runs/wuchen.sh (uniform antiplane fault in a whole space, aging law) against Wu & Chen (2014, JGR 119,
4890): kind of sequence against their boundaries W/h* of 33 and 105 in Fig. 9, h* = hc/(1 - a/b), and recurrence time against the values in
their text. Writes bench_wuchen.txt.

The fault has no free surface, so an event is a full rupture if at least 0.9 of the cells were faster than 0.01 m/s at some time during it.
The column "between" gives the smallest length of a full and the largest of a partial rupture over W, which shows how sharp this is.
"""
import glob
import os
import re
import sys

import numpy as np

import antiplane as pa

NAME = r"ab([\d.]+)_X([\d.]+)_c(\d+)_t([\de-]+?)(?:_(deep|seed|amp))?$"
RECURRENCE = {(0.5, 8.6): 0.33, (0.5, 31.5): 0.89, (0.5, 105.0): 2.0}       # [yr], text of the paper, b/a 2; about 2 at 105
PARTIAL, INTERMEDIATE = 33.0, 105.0


def published(x_star):
    return "full" if x_star < PARTIAL else "full + 2 partial" if x_star < INTERMEDIATE else "more"


def row(d):
    """line of the table for the run d, with the key that sorts it"""
    ab, x, cells, tol, change = re.match(NAME, os.path.basename(d)).groups()
    ab, x = float(ab), float(x)
    p, end = pa.params(d), pa.end_time(d)
    r = pa.whole_sequence(d)
    late = r["on"] > pa.SKIP * end
    full, length = r["full"][late], r["ln"][late] / p["W"]
    between = "%5s %5s" % ("%.2f" % length[full].min() if full.any() else "-", "%.2f" % length[~full].max() if (~full).any() else "-")
    period = np.diff(r["on"][late][full]).mean() if full.sum() > 1 else np.nan
    paper = RECURRENCE.get((round(ab, 3), x))
    x_star = x * (1 - ab)
    text = "%5.2f %6g %6.1f  %3s %5s %-5s %4i %4i %6.2f  %s  %6.3f %5s  %-17s %s" % (
        1 / ab, x, x_star, cells, tol, change or "-", len(full), full.sum(), pa.events_per_full(full), between, period,
        paper or "-", published(x_star), pa.letters(r["full"])[:60])
    return (-ab, x, int(cells), -float(tol), change or ""), text


def main():
    top = sys.argv[1] if len(sys.argv) > 1 else "wuchen"
    runs = [d for d in glob.glob(os.path.join(top, "ab*")) if pa.run_finished(d)]
    out = ["# b/a, W/hc, W/h* | cells per hc, tolerance, change (runs/wuchen.sh) | after the first quarter: events, full ruptures, events per full",
           "# one | length/W: smallest full, largest partial | time between full ruptures [yr], paper | kind of sequence in the paper | sequence"]
    out += [text for _, text in sorted(row(d) for d in runs)]
    open("bench_wuchen.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
