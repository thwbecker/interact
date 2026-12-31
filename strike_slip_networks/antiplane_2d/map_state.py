#!/usr/bin/env python3
"""
map_state.py source W/L_inf|same cells out recurrences [p]: input for a run that starts from the interseismic state of another run
instead of steady state (runs/start_states.sh, runs/mixed_check.sh).

source       run directory with an all-cell series (-rsf_series_file series.bin)
W/L_inf      size of the new fault; same: that of the source (other cells only). The state is shifted with the lower edge W of the
             locked part; the value at the surface is continued upwards on a larger fault
cells        per min(L_inf, L_b)
recurrences  run length, in intervals between the full rupture used and the next event of the source; written to out/stop_yr
p            take the last full rupture of the source that is followed by a partial one (default: the last one)

The state is that at a quarter of the interval after the full rupture: shear stress and slip rate, which give the state variable of
a law with one. Laws with two: refine_checkpoint.py. Law, a, b and the creeping part are those of the source.
"""
import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import antiplane as pa              # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def law_of(d):
    """evolution law of the locked part, as given to rsf_solve"""
    return "slip" if "-state_law 2" in open(os.path.join(d, "run.opts")).read() else "aging"


def interseismic_state(d, frac=0.25, before_partial=False):
    """state at the fraction frac of the interval after a full rupture (length at least 0.9 W): the last one that is followed by
    another event, or with before_partial by a partial rupture. Returns shear stress [Pa] and log10 slip rate of all cells, the interval
    [s] and the lengths [W] of all events"""
    nv = int(pa.params(d)["nvw"])
    t, f = pa.open_series(d)
    ev = pa.fast_intervals(t, pa.max_slip_rate(d))
    length = [(np.array(f[i:j + 1, pa.LOG_V, :nv]).max(0) > pa.LOG_V_EVENT).mean() for i, j in ev]
    k = [k for k in range(len(ev) - 1) if length[k] >= pa.FULL_LENGTH and (not before_partial or length[k + 1] < pa.FULL_LENGTH)][-1]
    end = ev[k][1]
    interval = t[ev[k + 1][0]] - t[end]
    i = end + np.flatnonzero(t[end:] > t[end] + frac * interval)[0]
    return np.array(f[i, pa.TAU], float) * 1e6, np.array(f[i, pa.LOG_V], float), interval, length


def write_state(out, p, tau, log_v):
    """out/ic.in from the state of a run with parameters p; the parts above and below W are interpolated separately, as a jumps there"""
    q = pa.params(out)
    n = int(q["nvw"] + q["nvs"])
    z1 = (np.arange(len(tau)) + 0.5) * p["ds"] - p["W"]
    z2 = (np.arange(n) + 0.5) * q["ds"] - q["W"]
    new = np.empty((n, 2))
    for old_part, new_part in ((z1 < 0, z2 < 0), (z1 >= 0, z2 >= 0)):
        for j, x in enumerate((tau, log_v)):
            new[new_part, j] = np.interp(z2[new_part], z1[old_part], x[old_part])
    np.savetxt(os.path.join(out, "ic.in"), np.c_[new[:, 0], 10 ** new[:, 1]], fmt="%.10e %.6e")
    return q


def main():
    args = [v for v in sys.argv[1:] if v]
    before_partial = args[5:] == ["p"]
    if len(args) != 5 + before_partial:
        sys.exit(__doc__)
    src, x, cells, out, recurrences = args[0], args[1], float(args[2]), args[3], float(args[4])
    p = pa.params(src)
    x = p["W"] / p["lscale"] if x == "same" else float(x)
    creeping = [w for k in ("vs_law", "vs_ab") if k in p for w in ("--" + k, str(p[k]))]
    subprocess.check_call([sys.executable, os.path.join(HERE, "gen_antiplane.py"), "cattania", "%.8g" % x, "--law", law_of(src), "--b", str(p["b"]),
                           "--a_over_b", "%.6g" % (p["a"] / p["b"]), "--cmin", str(cells), "--out", out] + creeping, stdout=subprocess.DEVNULL)
    tau, log_v, interval, length = interseismic_state(src, before_partial=before_partial)
    q = write_state(out, p, tau, log_v)
    open(os.path.join(out, "stop_yr"), "w").write("%.6f\n" % (recurrences * interval / pa.YR))
    print("%s from %s: law %s, %d cells, %.1f per L_b, interval %.3f yr, max slip rate at the start %.1e m/s, last events of the source [W] %s" %
          (out, src, law_of(src), q["nvw"] + q["nvs"], q["Lb"] / q["ds"], interval / pa.YR, 10 ** log_v.max(),
           " ".join("%.2f" % v for v in length[-6:])))


if __name__ == "__main__":
    main()
