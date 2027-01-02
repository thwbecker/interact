#!/usr/bin/env python3
"""
bench_sizes.py: earthquakes per cycle against W/L_inf (as given by Cattania) in the runs of bench_test_sizes (runs/sets.txt) together with
bench_len40, and the published ones (cattania_fig2a.txt); last column: second half of the run only. Writes bench_sizes.txt.
"""
import os
import sys
import warnings

import numpy as np

warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_common as bc           # noqa: E402
import plot_phase_diagram as ppd    # noqa: E402

NEW = "bench_test_sizes"


def second_half(d):
    """events per full rupture between the first and the last full rupture in the second half of the run, nan with fewer than two"""
    on, full = bc.full_times(d)
    i = np.flatnonzero(full & (on >= on[-1] / 2))
    return (i[-1] - i[0]) / (len(i) - 1) if len(i) > 1 else np.nan


def main():
    # by W/L_inf in our units, as the sizes in between are not in the figure
    pub = {(k[0], k[1], bc.run_size(k, bc.SAME_W)): n for k, n in bc.published().items()}
    num = {}
    for rd in ("bench_len40", NEW):
        for (_, b, ab, x), s in ppd.read(rd).items():
            case = (ab, b, x)
            num[case] = bc.events_per_cycle(s), second_half(bc.run_dir(rd, case, 1.0)) if s["nfull"] else np.nan
    out = ["#  a/b    b  W/L_inf  Cattania  this study  second half"]
    for series in sorted(set(tuple(v) for v in np.loadtxt(NEW + "/list.txt")[:, :2])):
        for k in sorted(k for k in set(num) | set(pub) if k[:2] == series and k[2] > 5):
            ours = tuple("%.2f" % v for v in num[k]) if k in num else ("-", "-")
            out.append("%6g %4g %8.3g %9s %11s %12s" % (k[0], k[1], k[2] / bc.SAME_W, "%.2f" % pub[k] if k in pub else "", *ours))
        out.append("")
    open("bench_sizes.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
