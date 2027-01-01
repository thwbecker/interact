#!/usr/bin/env python3
"""
bench_wuchen.py [directory]: runs of runs/wuchen_models.sh (uniform antiplane fault in a whole space, aging law) against Wu & Chen (2014, JGR 119,
4890): kind of sequence against the runs in their Fig. 9 and recurrence time against the values in their text. Writes bench_wuchen.txt.
Kinds are only compared for runs with a and b of their models A to E, as b matters besides b/a (accuracy/README.md).

The fault has no free surface, so an event is a full rupture if at least 0.9 of the cells were faster than 0.01 m/s at some time during it.
The column "between" gives the smallest length of a full and the largest of a partial rupture over W, which shows how sharp this is.
Ends: the end of the fault (0 or 1) that exceeds 0.01 m/s first, for each full rupture of the last three quarters of the run.
"""
import glob
import os
import re
import sys

import numpy as np

import antiplane as pa

NAME = r"(?:b([\d.]+)_)?ab([\d.]+)_X([\d.]+)_c(\d+)_t([\de-]+)_s(\d+)a([\de.-]+)$"
RECURRENCE = {(0.5, 8.6): 0.33, (0.5, 31.5): 0.89, (0.5, 105.0): 2.0}       # [yr], text of the paper, b/a 2; about 2 at 105
# kind in Fig. 9 for b and b/a of the models A to E, read off the figure (2 percent); A has runs at about 21 and 60 instead of 22 and 63, and
# none between 60 and 105. "partial": partial ruptures between full ones, number not read
KIND = {(0.016, 2.0): {8.6: "full", 22.0: "full", 31.5: "full", 42.0: "full", 50.0: "full", 63.0: "full", 105.0: "full + 2 partial"},
        (0.020, 1.67): {63.0: "full", 83.8: "full", 125.7: "partial"},
        (0.019, 1.27): {112.0: "full"},
        (0.004, 4.0): {31.5: "full", 40.0: "full", 50.0: "partial"},
        (0.003, 3.0): {42.7: "full", 60.0: "partial"}}
LOG_V = -2.0                                                # event threshold, log10 m/s


def first_end(d, r):
    """for each event the end that is faster than the threshold first, '-' if neither is"""
    crossing = []
    for name in ("end", "far"):
        c = np.loadtxt(os.path.join(d, "fltst_%s.dat" % name), usecols=(0, 2))
        crossing.append(c[c[:, 1] > LOG_V, 0] / pa.YR)
    out = ""
    for on, en in zip(r["on"], r["en"]):
        margin = 1e-9 * on                                  # onsets in the catalog have ten decimals
        t = []
        for c in crossing:
            i = np.searchsorted(c, on - margin)
            t.append(c[i] if i < len(c) and c[i] <= en + margin else np.inf)
        out += "-" if np.isinf(min(t)) else str(int(t[1] < t[0]))
    return out


def row(d):
    """line of the table for the run d, with the key that sorts it"""
    b, ab, x, cells, tol, seed, amp = re.match(NAME, os.path.basename(d)).groups()
    b, ab, x = float(b or 0.016), float(ab), float(x)            # older runs all have b 0.016 and do not say so
    p, end = pa.params(d), pa.end_time(d)
    r = pa.whole_sequence(d)
    late = r["on"] > pa.SKIP * end
    full, length = r["full"][late], r["ln"][late] / p["W"]
    between = "%5s %5s" % ("%.2f" % length[full].min() if full.any() else "-", "%.2f" % length[~full].max() if (~full).any() else "-")
    intervals = np.diff(r["on"][late][full])
    period, scatter = (intervals.mean(), intervals.std()) if len(intervals) else (np.nan, np.nan)
    ends = "".join(np.array(list(first_end(d, r)))[late & r["full"]])
    paper = RECURRENCE.get((round(ab, 3), x))
    x_star = x * (1 - ab)
    text = "%5.2f %6g %6.1f  %3s %4s %-5s %4i %4i %6.2f  %s  %7.4f %7.4f %5s  %-17s %-32s %s" % (
        1 / ab, x, x_star, cells, seed, amp, len(full), full.sum(), pa.events_per_full(full), between, period, scatter,
        paper or "-", KIND.get((b, round(1 / ab, 2)), {}).get(x, "-"), ends[:32], pa.letters(r["full"])[:60])
    return (-ab, x, int(cells), float(amp), int(seed)), text


def main():
    top = sys.argv[1] if len(sys.argv) > 1 else "wuchen_models"
    runs = [d for d in glob.glob(os.path.join(top, "*ab*")) if pa.run_finished(d)]
    out = ["# b/a, W/hc, W/h* | cells per hc, seed and amplitude of the start (runs/wuchen_models.sh) | after the first quarter: events, full ruptures,",
           "# events per full one | length/W: smallest full, largest partial | time between full ruptures [yr], its standard deviation, paper |",
           "# kind of sequence in the paper | end at which each full rupture starts | sequence, from the start"]
    out += [text for _, text in sorted(row(d) for d in runs)]
    open("bench_wuchen.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
