#!/usr/bin/env python3
"""
bench_early.py: earthquakes in each cycle, and their mean in early and late cycles, for nine of the cases that differ from Cattania
(2019) Fig. 2a, in bench_len40 and in the sets of bench_test (that study leaves out the first 2 to 3 full ruptures, here the first
quarter of the run is left out). One hex digit per cycle, 15 or more: f. Prints a table.
"""
import os
import sys
import warnings

import numpy as np

warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import antiplane as pa              # noqa: E402
import bench_common as bc           # noqa: E402

SETS = ("bench_len40",) + tuple("bench_test/" + s for s in ("ic2", "ic3", "fine", "rtol6", "ab0.005", "ab0.015"))
# b, a/b, W/L_inf in our units, published earthquakes per cycle
CASES = ((0.02, 0.15, 25.2, 1.00), (0.02, 0.15, 102, 1.99), (0.02, 0.3, 16.67, 1.0), (0.02, 0.3, 134.7, 1.99), (0.01, 0.225, 83.73, 3.91),
         (0.01, 0.525, 15.47, 1.0), (0.01, 0.525, 61.47, 4.04), (0.01, 0.675, 14.27, 1.0), (0.01, 0.675, 55.87, 4.04))


def main():
    for b, ab, x, theirs in CASES:
        print("a/b %g X %g published %.2f" % (ab, x, theirs))
        for rd in SETS:
            d = os.path.join(rd, pa.run_name("aging", b, ab, x))
            if not os.path.exists(os.path.join(d, "rsf_catalog.dat")):
                continue
            n = np.diff(np.flatnonzero(bc.full_times(d)[1]))        # events from one full rupture to the next
            print("  %-19s fr 3-8 %.2f  3-13 %.2f  all after 3 %.2f | %s" %
                  (rd, n[2:7].mean(), n[2:12].mean(), n[2:].mean(), "".join("%x" % min(k, 15) for k in n)))


if __name__ == "__main__":
    main()
