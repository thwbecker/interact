#!/usr/bin/env python3
"""
bench_variants.py: earthquakes per cycle in the runs of ../runs/bench_variants*.sh (bench_var), bench_fix and bench_mirror against Cattania
(2019) Fig. 2a, at equal W/L_inf, i.e. before the published length was understood (see ../bench_common.py). swapb is listed under the
a/b and W/L_inf of the figure, with b exchanged. Last part: all sizes at the four a/b with b 0.01 (bench_fix and bench_var/sizes).
Run in the parent directory; writes old/bench_variants.txt.
"""
import os
import sys
import warnings

warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import antiplane as pa              # noqa: E402
import bench_common as bc           # noqa: E402
import plot_phase_diagram as ppd    # noqa: E402

SETS = ("bench_fix", "bench_mirror") + tuple("bench_var/" + s for s in (
    "ic2", "ic3", "fine", "vsW2", "vsab15", "swapb", "coarse", "rtol4", "rtol6", "vsab15e4", "vsb20", "vsb02", "vsab30", "vsab50", "vsab150"))


def text(stats, case):
    """N (events, full ruptures)"""
    s = stats.get(case)
    return "-" if s is None else "%.2f (%d, %d)" % (bc.events_per_cycle(s), s["n"], s["nfull"])


def all_sizes(rd):
    """{(a/b, b, W/L_inf): statistics} of the aging-law runs in rd"""
    return {(ab, b, x): s for (law, b, ab, x), s in ppd.read(rd).items() if law == "aging"} if os.path.isdir(rd) else {}


def main():
    pub = bc.published()
    cases = [tuple(float(q) for q in w) for w in pa.read_table("bench_var/list.txt")]
    stats = {rd: all_sizes(rd) for rd in SETS}
    out = ["# earthquakes per cycle (events, full ruptures); -: not finished",
           "# a/b    b  W/L_inf  Cattania" + "".join("%18s" % rd.split("/")[-1] for rd in SETS)]
    for k in cases:
        swapped = (k[0], round(0.03 - k[1], 2), k[2])
        out.append("%5.3f %4.2f %7g %8.2f " % (k + (pub[k],)) +
                   "".join("%18s" % text(stats[rd], swapped if rd.endswith("swapb") else k) for rd in SETS))
    sizes = {**stats["bench_fix"], **all_sizes("bench_var/sizes")}
    out.append("\n# a/b    b  W/L_inf  Cattania  creeping part a - b 0.005")
    for series in sorted(set(k[:2] for k in cases if k[1] == 0.01)):
        for k in sorted(k for k in set(sizes) | set(pub) if k[:2] == series and k[2] > 20):
            out.append("%5.3f %4.2f %7g %9s  %s" % (k + ("%.2f" % pub[k] if k in pub else "", text(sizes, k))))
    open("old/bench_variants.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
