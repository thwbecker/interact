#!/usr/bin/env python3
"""
check_runs.py rundir [refdir] [--all]: checks of finished si_* runs.

One directory: lists runs (all with --all) that need attention:
  coarse     fewer than 5.9 cells per min(L_inf, L_b)
  coarse1    two state variables: fewer than 3 cells per L_b1 = G dc1/(b1
             sigma), the length of the first (short dc) state variable
  short      no event reaches 0.9 W: the full ruptures of
             plot_antiplane.stats are then relative to the longest event,
             and events per cycle must not be read as full ruptures of W

Two directories (e.g. slip_conv slip_space): compares runs of the same
name one to one, after checking that W, a, b, the -vel_event threshold and
the run length agree; ratio is the cell size of refdir over that of
rundir. "same" means that both have, or both lack, partial ruptures and
that events per full-rupture cycle agree to 0.1; "few events": too few
full ruptures in one of them (at most 2) for that number. Rupture
lengths count all cells above -vel_event, also creeping ones below W.
"""
import glob
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot_antiplane as pa             # noqa: E402

def option(d, key):
    w = open(os.path.join(d, "run.opts")).read().split()
    return float(w[w.index(key) + 1])


def log_value(d, key):
    """number after key in the log, None if absent"""
    s = open(os.path.join(d, "rsf_solve.log")).read()
    return float(s.split(key)[1].split()[0]) if key in s else None


def load(d):
    if not os.path.isdir(d) or not pa.run_finished(d):
        return None
    p, r = pa.analyze(d)
    s = pa.stats(p, r)
    s.update(W=p["W"], ds=p["ds"], a=p["a"], b=p["b"], cells=min(p["lscale"], p["Lb"]) / p["ds"], cells1=np.nan,
             longest=max(r["ln"]) / p["W"] if len(r["ln"]) else np.nan,
             stop=log_value(d, "stop "), vth=log_value(d, "|v| = "))
    if os.path.basename(d).startswith("si_two"):
        b1 = float(open(os.path.join(d, "rsf.dat")).readline().split()[1])
        s["cells1"] = option(d, "-shear_modulus") * option(d, "-dc") / (b1 * option(d, "-sigma_init")) / p["ds"]
    return s


def runs(rd):
    return [d for d in sorted(glob.glob(os.path.join(rd, "si_*_b*_ab*_X*"))) if os.path.isdir(d)
            and not d.endswith(".lock") and ".failed." not in d]


def flags(s):
    f = []
    if s["cells"] < 5.9:
        f.append("coarse")
    if s["cells1"] < 3.0:
        f.append("coarse1")
    if s["longest"] < 0.9:
        f.append("short")
    return ",".join(f)


def single(rd, everything):
    print("%-36s %6s %6s %7s %6s %6s %6s  %s" % ("run", "cells", "cells1", "longest", "events", "alpha", "period", "flags"))
    n = nf = 0
    for d in runs(rd):
        s = load(d)
        if s is None:
            continue
        n += 1
        f = flags(s)
        nf += f != ""
        if f or everything:
            print("%-36s %6.1f %6.1f %7.2f %6i %6.2f %6i  %s" % (os.path.basename(d), s["cells"], s["cells1"],
                                                               s["longest"], s["n"], s["alpha"], s["period"], f))
    print("%i finished runs, %i flagged" % (n, nf))


def pair(rd, ref):
    print("%-30s %5s %13s %13s %13s %9s %13s  %s" % ("run", "ratio", "events", "alpha", "CV", "period", "longest/W", ""))
    for d in runs(rd):
        name = os.path.basename(d)
        s, t = load(d), load(os.path.join(ref, name))
        if s is None or t is None:
            print("%-30s not finished in %s" % (name, rd if s is None else ref))
            continue
        bad = [k for k in ("W", "a", "b", "stop", "vth") if s[k] is None or t[k] is None or abs(s[k] - t[k]) > 1e-3 * abs(t[k])]
        if bad:
            print("%-30s not comparable: %s differ" % (name, ", ".join(bad)))
            continue
        few = max(s["n"], t["n"]) > 0 and not (np.isfinite(s["alpha"]) and np.isfinite(t["alpha"]))
        same = (s["alpha"] > 1.05) == (t["alpha"] > 1.05) and not abs(s["alpha"] - t["alpha"]) > 0.1
        print("%-30s %5.2f %6i %6i %6.2f %6.2f %6.3f %6.3f %4i %4i %6.2f %6.2f  %s" %
              (name, t["ds"] / s["ds"], s["n"], t["n"], s["alpha"], t["alpha"], s["cv"], t["cv"], s["period"],
               t["period"], s["longest"], t["longest"], "few events" if few else "same" if same else "DIFFERENT"))
    print("each pair: %s, then %s" % (rd, ref))


if __name__ == "__main__":
    args = [v for v in sys.argv[1:] if v != "--all"]
    if len(args) == 1:
        single(args[0], "--all" in sys.argv)
    elif len(args) == 2:
        pair(args[0].rstrip("/"), args[1].rstrip("/"))
    else:
        sys.exit(__doc__)
