#!/usr/bin/env python3
"""
bench_test.py [set ...]: earthquakes per cycle in the sets of runs/bench_test.sh (bench_test/<set>) and in bench_len40 against
Cattania (2019) Fig. 2a, one to one at the published W in m (bench_common.py). For each set: the agreement on the cases finished in it,
next to that of bench_len40 on the same cases, and the mean of ln(N/N of Cattania) for b 0.02 and 0.01 apart (cases with partial
ruptures in one of the two). Writes bench_test.txt.
"""
import glob
import os
import sys
import warnings

import numpy as np

warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_common as bc           # noqa: E402

# a/b 0.825, W/L_inf 47.7 was run apart from the sets (runs/bench_tenth_h.sh), in bench_test/tenth/<set>
EXTRA = "tenth"


def score(pub, num, cases):
    """agreement over the cases as text"""
    a = bc.Agreement(pub, num, cases)
    b = np.array([k[1] for k in cases])
    d = np.log(a.ours / a.theirs)
    return "class %2d/%2d  N %2d/%2d  rms %.3f  mean b 0.02 %+.3f  b 0.01 %+.3f" % (
        a.same_class.sum(), a.ok.sum(), a.within(0.25), a.both.sum(), np.sqrt(np.mean(d[a.either] ** 2)),
        d[a.either & (b == 0.02)].mean(), d[a.either & (b == 0.01)].mean())


def main():
    sets = sys.argv[1:] or sorted(os.path.basename(d) for d in glob.glob("bench_test/*") if os.path.isdir(d))
    pub = bc.published()
    ref = bc.numbers("bench_len40", pub)
    num = {s: {**bc.numbers("bench_test/" + s, pub), **bc.numbers("bench_test/%s/%s" % (EXTRA, s), pub)} for s in sets if s != EXTRA}
    num = {s: n for s, n in num.items() if n}
    out = ["# a/b    b  W/L_inf  Cattania    len40" + "".join("%9s" % s for s in num)]
    out += ["%5.3f %5.2f %8g %9.2f" % (k + (pub[k],)) + "".join("%9s" % bc.text(n, k) for n in [ref] + list(num.values()))
            for k in sorted(pub) if k[2] > 5 and any(k in n for n in num.values())]
    out.append("\n# on the cases finished in the set: the set, and bench_len40 on the same cases")
    for s, n in num.items():
        cases = [k for k in sorted(pub) if k in n and k in ref]
        out += ["%-9s %s" % (s, score(pub, n, cases)), "%-9s %s" % ("  len40", score(pub, ref, cases))]
    open("bench_test.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
