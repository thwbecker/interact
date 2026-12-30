#!/usr/bin/env python3
"""
swap.py source log_v out [back]: the state of a quasi-dynamic run (all-cell series) just before a rupture that follows a full one, as
input of two runs that differ only in the evolution law: <out>_aging and <out>_slip.
log_v: the last record before the rupture with max slip rates below 10^log_v m/s; back: count such ruptures from the end (default 1).
"""
import os
import shutil
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
import antiplane as pa              # noqa: E402
import map_state as ms              # noqa: E402


def main():
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__)
    src, log_v, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    back = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    p, law0 = pa.params(src), ms.law_of(src)
    t, f = pa.open_series(src)
    vm = pa.max_slip_rate(src)
    ev = pa.fast_intervals(t, vm)
    length = [(np.array(f[i:j + 1, pa.LOG_V, :int(p["nvw"])]).max(0) > pa.LOG_V_EVENT).mean() for i, j in ev]
    k = [k for k in range(1, len(ev) - 1) if length[k - 1] >= pa.FULL_LENGTH][-back]
    i = np.flatnonzero(vm[:ev[k][0]] < log_v)[-1]
    interval = t[ev[k][0]] - t[ev[k - 1][1]]
    source = "%s %s L %.3f S %.0f start %.5f yr before, max v 1e%.2f, previous L %.2f" % (
        src, law0, length[k], interval * p["vpl"] / p["dc"], (t[ev[k][0]] - t[i]) / pa.YR, vm[i], length[k - 1])
    options = open(src + "/run.opts").read().replace(" -state_law 2", "").strip()
    for law in ("aging", "slip"):
        d = out + "_" + law
        os.mkdir(d)
        for name in ("geom.in", "rsf.dat", "stations.in"):
            shutil.copy(os.path.join(src, name), d)
        open(d + "/run.opts", "w").write(options + (" -state_law 2" if law == "slip" else "") + "\n")
        open(d + "/params.txt", "w").write(open(src + "/params.txt").read().replace("law " + law0, "law " + law))
        np.savetxt(d + "/ic.in", np.c_[np.array(f[i, pa.TAU], float) * 1e6, 10 ** np.array(f[i, pa.LOG_V], float)], fmt="%.10e %.6e")
        open(d + "/stop_yr", "w").write("%.6f\n" % (0.6 * interval / pa.YR))
        open(d + "/source.txt", "w").write(source + "\n")
    print(out, source)


if __name__ == "__main__":
    main()
