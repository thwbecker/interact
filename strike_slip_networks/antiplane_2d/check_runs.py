#!/usr/bin/env python3
"""
check_runs.py rundir [refdir] [--all]: checks of finished si_* runs.

resolution(d) gives the same cell counts from the input files alone, for
runs that are planned or not finished; run_phase_diagram.py uses it to
refuse under-resolved runs.

One directory: lists runs (all with --all) that need attention:
  coarse     fewer than 5.9 cells per min(L_inf, L_b)
  coarse_slip  slip law (one state variable) with fewer than 14: with 7.7 cells
             the onset of partial ruptures at a/b 0.5 and 0.625 was too low
  coarse1    two state variables: fewer than 3 cells per L_b1 = G dc1/(b1
             sigma), the length of the first (short dc) state variable
  short      no event reaches 0.9 W or slips the surface (a full rupture
             where the surface slip is known): the full ruptures of
             antiplane.stats are then relative to the longest event,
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
import antiplane as pa                  # noqa: E402


def resolution(d):
    """cells per min(L_inf, L_b), cells per L_b1 (nan with one state
    variable) and the resolution flags, from params.txt, run.opts and
    rsf.dat"""
    p = pa.params(d)
    ds = p["ds"]
    s = dict(law=p["law"], cells=min(p["lscale"], p["Lb"]) / ds, cells1=np.nan)
    if p["law"] == "two":
        b1 = float(open(os.path.join(d, "rsf.dat")).readline().split()[1])
        s["cells1"] = pa.option(d, "-shear_modulus") * pa.option(d, "-dc") / (b1 * pa.option(d, "-sigma_init")) / ds
    return s["cells"], s["cells1"], coarse_flags(s)


def coarse_flags(s):
    """names of the resolution limits (see above) that a run does not meet"""
    f = []
    if s["cells"] < 5.9:
        f.append("coarse")
    if s["law"] == "slip" and s["cells"] < 14.0:
        f.append("coarse_slip")
    if s["cells1"] < 3.0:
        f.append("coarse1")
    return f


def in_progress(d, fmin):
    """params and events of a run that is not finished, if it has covered at
    least the fraction fmin of its run length; None otherwise. As for a
    finished run, the first quarter of the full run length is discarded. The
    last event is left out, it may still be going on. Not cached."""
    stop = pa.log_value(d, "stop ")
    if stop is None:
        return None
    m = pa.read_monitor(d, (2,))
    if len(m) == 0:                 # just started
        return None
    done = m[-1, 0] / stop
    if done < fmin:
        return None
    p, r = pa.compute_events(d)
    k = r["on"] >= pa.SKIP * stop
    k[-1:] = False
    return p, {q: r[q][k] for q in ("on", "ln", "nuc", "us")}, done


def load(d, progress=None):
    """statistics of a finished run, None if not finished; with progress
    also of runs that have covered that fraction of their length ("done"
    is the fraction covered)"""
    if not os.path.isdir(d):
        return None
    done = 1.0
    if pa.run_finished(d):
        p, r = pa.analyze(d)
    else:
        q = in_progress(d, progress) if progress else None
        if q is None:
            return None
        p, r, done = q
    s = pa.stats(p, r)
    c, c1, _ = resolution(d)
    s.update(done=done, W=p["W"], ds=p["ds"], a=p["a"], b=p["b"], law=os.path.basename(d).split("_")[1].split("-")[0], cells=c, cells1=c1,
             longest=max(r["ln"]) / p["W"] if len(r["ln"]) else np.nan,
             surface=r.get("us") is not None and bool(np.any(np.nan_to_num(r["us"]) > pa.SURF_DC)),
             stop=pa.log_value(d, "stop "), vth=pa.log_value(d, "|v| = "))
    return s


def runs(rd):
    """run directories in rd"""
    return [d for d in sorted(glob.glob(os.path.join(rd, "si_*_b*_ab*_X*"))) if os.path.isdir(d)
            and not d.endswith(".lock") and ".failed." not in d]


def finest(dirs, laws=pa.LAWS, key=pa.run_key):
    """{key(run directory): run directory} of the finished, resolved runs in dirs; of several at one point that with the finest cells"""
    best = {}
    for rd in dirs:
        for d in runs(rd):
            if os.path.basename(d).split("_")[1] not in laws or not pa.run_finished(d) or not os.path.exists(os.path.join(d, "rsf_catalog.dat")):
                continue
            cells, _, coarse = resolution(d)
            k = key(d)
            if not coarse and (k not in best or cells > best[k][0]):
                best[k] = (cells, d)
    return {k: v[1] for k, v in best.items()}


def flags(s):
    """all flags of a run read with load(), comma separated"""
    f = coarse_flags(s)
    if s["longest"] < 0.9 and not s.get("surface"):
        f.append("short")
    return ",".join(f)


def single(rd, everything):
    """table of the runs in rd that need attention"""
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
    """one line per run of rd, next to that of the same name in ref"""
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
        same = (s["alpha"] > pa.N_PARTIAL) == (t["alpha"] > pa.N_PARTIAL) and not abs(s["alpha"] - t["alpha"]) > 0.1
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
