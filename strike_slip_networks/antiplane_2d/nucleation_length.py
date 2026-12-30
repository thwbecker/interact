#!/usr/bin/env python3
"""
nucleation_length.py: width L_n of the creeping zone above W when an earthquake starts, in L_b, in the runs with all-cell series
(slip_profiles), and how much it depends on the slip rate from which a cell counts as creeping. Measured from W up to the first cell
slower than v_pl/10 or v_pl/100, in the last record with less than 1e-3 m/s everywhere (records are up to 4 days apart then), and at
the first record above 0.1 m/s; median of the last 8 earthquakes. b 0.02, a - b 0.005 in the creeping part. Used by onset_theory.py,
where the predicted onset goes with L_n^2. Writes nucleation_length.txt.
"""
import glob
import os
import sys
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import antiplane as pa              # noqa: E402

LAST = 8                                # number of events used
LOG_V_SLOW = -3.0                       # log10 of the max slip rate [m/s] before an event
LIMITS = (-10.0, -11.0)                 # log10 of the slip rate of a creeping cell: v_pl/10, v_pl/100


def width(f, k, limit, p):
    """width [L_b] of the zone above W in which all cells are faster than 10^limit m/s in record k"""
    v = np.array(f[k, pa.LOG_V, :int(p["nvw"])])
    slow = np.flatnonzero(v <= limit)
    return (len(v) - 1 - (slow[-1] if len(slow) else -1)) * p["ds"] / p["Lb"]


def one(d):
    """run directory and (cell size, number of events, median widths before and at the onset for both limits); None without events"""
    p = pa.params(d)
    t, f = pa.open_series(d)
    vm = pa.max_slip_rate(d)
    rows = []
    for i, _ in pa.fast_intervals(t, vm)[-LAST:]:
        before = np.flatnonzero(vm[:i] <= LOG_V_SLOW)
        if len(before) and before[-1] > 0:
            rows.append([width(f, k, limit, p) for k in (before[-1], i) for limit in LIMITS])
    return d, (p["ds"], len(rows), np.median(np.array(rows), 0)) if rows else None


def read():
    """{(law, a/b): (W/L_inf of the run, L_n/L_b for v_pl/10, for v_pl/100)}: largest run with a series that is not above the largest
    size with full ruptures only (b 0.02)"""
    largest = {(w[0], float(w[2])): float((w[3] if w[3] != "none" else w[6]).rstrip("*"))
               for w in pa.read_table("phase_diagram_onsets.txt", 3) if w[0] in pa.LAWS and float(w[1]) == 0.02}
    out = {}
    for w in pa.read_table("nucleation_length.txt"):
        key, x = (w[0], float(w[1])), float(w[2])
        if x <= largest.get(key, 0.0) and (key not in out or x > out[key][0]):
            out[key] = (x, float(w[5]), float(w[6]))
    return out


def main():
    runs = sorted(glob.glob("slip_profiles/*_si_*_b0.02_*/series.bin"), key=os.path.getsize, reverse=True)
    with Pool(12) as pool:
        res = pool.map(one, [os.path.dirname(fn) for fn in runs], chunksize=1)
    finest = {}
    for d, r in res:
        law, _, ab, x = pa.run_key(d[d.index("si_"):])
        key = (law, ab, x)
        if r and (key not in finest or r[0] < finest[key][0]):
            finest[key] = r
    out = ["# law a/b W/L_inf events | L_n/L_b before: v > v_pl/10, v > v_pl/100 | at 0.1 m/s: the same"]
    out += ["%-5s %5.3f %5g %3i | %5.1f %5.1f | %5.1f %5.1f" % (key + (n,) + tuple(w)) for key, (_, n, w) in sorted(finest.items())]
    open("nucleation_length.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
