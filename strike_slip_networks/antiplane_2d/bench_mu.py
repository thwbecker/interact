#!/usr/bin/env python3
"""
bench_mu.py: the sets bench_* of runs/sets.txt (mu40: shear modulus 40 GPa; len40: 30 GPa, the published W/L_inf times 4/3) and bench_mirror
(30 GPa, the published W/L_inf) against Cattania (2019) Fig. 2a, on the cases finished in all of these sets: class of sequence,
earthquakes per cycle, and for a/b 0.75, b 0.02 the median time between full ruptures against the published Fig. S4 (centres of the
symbols, digitised; lowest and highest). Writes bench_mu.txt.
"""
import os
import sys
import warnings

import numpy as np

warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_common as bc           # noqa: E402

# directory: published W/L_inf to ours
SETS = {"bench_mirror": 1.0, "bench_mu40": 1.0, "bench_len40": bc.SAME_W, "bench_len40_cs3000": bc.SAME_W, "bench_len40_cs1732": bc.SAME_W}
# W/L_inf: shortest and longest time between full ruptures [yr] in Fig. S4
S4 = {3.21: (0.75, 0.75), 6.33: (0.75, 1.81), 12.9: (2.29, 2.29), 25.5: (2.55, 3.84), 52.4: (4.66, 5.78), 103: (5.20, 5.20),
      213: (11.27, 13.10)}


def cycle_time(d):
    """median time between full ruptures [yr], events before a quarter of the time of the last one left out"""
    on, full = bc.full_times(d)
    return np.median(np.diff(on[full & (on > on[-1] / 4)]))


def main():
    pub = bc.published()
    num = {rd: bc.numbers(rd, pub, factor) for rd, factor in SETS.items() if os.path.isdir(rd)}
    heads = "".join("%20s" % rd for rd in num)
    out = ["# earthquakes per cycle; nan: no events, -: not finished", "#  a/b    b  W/L_inf  Cattania" + heads]
    out += ["%5.3f %5.2f %7g %8.2f " % (k + (pub[k],)) + "".join("%20s" % bc.text(n, k) for n in num.values())
            for k in sorted(pub) if any(k in n for n in num.values())]
    common = sorted(k for k in pub if all(k in n for n in num.values()))
    out.append("\n# %d cases finished in all sets" % len(common))
    for rd, n in num.items():
        a = bc.Agreement(pub, n, common)
        out.append("%-19s no events %d; same class %d; partial in both %d, N within 25 percent %d, within 10 percent %d, median ratio %.2f, "
                   "rms of ln ratio %.3f" % (rd, (~a.ok).sum(), a.same_class.sum(), a.both.sum(), a.within(0.25), a.within(0.1),
                                             np.median(a.ratio), np.sqrt(np.mean(np.log(a.ratio) ** 2))))
        out += ["   other class: a/b %g b %g W/L_inf %g: %.2f, here %.2f" % k for k in a.other]
    out += ["\n# a/b 0.75, b 0.02: years between full ruptures", "# W/L_inf  Cattania Fig. S4" + heads]
    for x, limits in sorted(S4.items()):
        case = (0.75, 0.02, x)
        out.append("%9g   %6.2f to %6.2f" % ((x,) + limits) +
                   "".join("%20s" % ("%.2f" % cycle_time(bc.run_dir(rd, case, SETS[rd])) if case in n else "-") for rd, n in num.items()))
    open("bench_mu.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
