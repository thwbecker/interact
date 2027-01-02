#!/usr/bin/env python3
"""
bench_abshift.py: earthquakes per cycle with a/b 0.015 smaller and larger at the same W in m (bench_test_abshift in runs/sets.txt), next to
bench_len40 and Cattania (2019) Fig. 2a. Writes bench_abshift.txt.
"""
import os
import sys
import warnings

warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import antiplane as pa              # noqa: E402
import bench_common as bc           # noqa: E402

NEW = "bench_test_abshift"


def main():
    rows = {}
    # a/b, b and W/L_inf (our units) of the run, N of the figure, a/b and W/L_inf of the case it belongs to
    for w in pa.read_table(NEW + "/list.txt"):
        ab, b, x, theirs, ab0, x0 = (float(q) for q in w)
        side = "smaller" if ab < ab0 else "larger"
        case, shifted = (ab0, b, x0), (ab, b, x)
        rows.setdefault(case + (theirs,), {"same": bc.text(bc.numbers("bench_len40", [case], 1.0), case)})[side] = \
            bc.text(bc.numbers(NEW, [shifted], 1.0), shifted)
    out = ["# a/b    b  W/L_inf  Cattania  a/b-0.015   a/b  a/b+0.015"]
    out += ["%5.3f %5.2f %8.3g %9.2f %10s %6s %9s" % (ab, b, x / bc.SAME_W, theirs, v["smaller"], v["same"], v["larger"])
            for (ab, b, x, theirs), v in sorted(rows.items())]
    open("bench_abshift.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
