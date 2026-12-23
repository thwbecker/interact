#!/usr/bin/env python3
"""QD against FD for run_thomas2014.sh, in the manner of Thomas et al. (2014, JGR 119, 1986-2004),
Figures 2 to 4: cumulative slip along strike every 50 yr and after each event, the mean shear
stress over 40 to 200 km (velocity weakening plus middle patch) against time, and the events'
peak slip rates; with a table of event onsets, mean slip and stress drop over 40 to 200 km, and
peak slip rate (QD: largest series record; FD: the phase's peak from run.log).

Usage: plot_thomas2014.py fd_checks/thomas2014/thomas2014_dx<dx> [--runs qd fd] [--t0 yr] [--big MPa]
Writes thomas2014.png and thomas2014.txt into that directory.

Comparison with the paper: their Figure 4 (shear stress averaged over 40 to 200 km, equation 16) and
Figure 3a (peak slip rate), traced from the vector graphics of the PDF (thomas2014_ref/), go through
the same event finder as our runs (drops(): from the stress history alone; declines that begin within
3 yr of each other, the line width of the figure, are one event, so ruptures of the two segments
shortly after each other count once, in both). The numbers in their text (stress drop "for the larger
events" about 1.26 MPa FD, 0.99 MPa QD; prestress equivalent to friction 0.54 and 0.55) are not
reproduced by their own Figure 4 with this definition; which events they averaged is not stated:
compare with the traced curves.
"""
import argparse
import os
import re
import sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "subduction2d"))
from plot_cascadia_cycles import read_series, events   # noqa: E402


# percent of the ruptures of at least one whole segment that cross the patch of 15 km with a - b = 0.004: colours of
# their Figure 8a, b (10,000 yr runs), read to about +-5
PCROSS = {"qd": 18, "fd": 41}


def phase_peaks(rundir):
    """(t_yr, peak slip rate) of the dynamic phases in run.log"""
    out = []
    fn = os.path.join(rundir, "run.log")
    if not os.path.exists(fn):
        return out
    for line in open(fn):
        m = re.search(r"rsf_fd: phase \d+: t ([0-9.]+) yr.*peak slip rate ([0-9.]+) m/s", line)
        if m:
            out.append((float(m.group(1)), float(m.group(2))))
    return out


def drops(t, s, w=3.0, dmin=0.05):
    """events of a mean-stress history: a drop starts at a local maximum and takes in every later new low
    that comes within w years of the last one; returns rows (t, stress before, drop) above dmin [MPa]"""
    t = np.maximum.accumulate(np.asarray(t))
    out, i, n = [], 0, len(t)
    while i < n - 1:
        if s[i + 1] >= s[i] - 1e-6:
            i += 1
            continue
        lo, tl, j, k = s[i + 1], t[i + 1], i + 1, i + 1
        while k < n - 1 and t[k + 1] - tl <= w:
            k += 1
            if s[k] < lo - 1e-6:
                lo, tl, j = s[k], t[k], k
        if s[i] - lo >= dmin:
            out.append((t[i], s[i], s[i] - lo))
        i = j
    return np.array(out).reshape(-1, 3)


def drop_line(name, d, t0, t1, big):
    """one line of the comparison table: the drops of at least big MPa between t0 and t1"""
    b = d[(d[:, 0] >= t0) & (d[:, 0] < t1) & (d[:, 2] >= big)]
    if not len(b):
        return f"   {name:10s} none"
    n = len(b)
    e = 1.0/np.sqrt(n)
    return (f"   {name:10s} {n:3d} in {t1 - t0:5.0f} yr, one per {(t1 - t0)/n:4.0f} yr;  stress before {b[:, 1].mean():6.2f} +- {b[:, 1].std()*e:.2f} MPa,"
            f"  drop {b[:, 2].mean():5.2f} +- {b[:, 2].std()*e:.2f} (max {b[:, 2].max():.2f}) MPa;  released {b[:, 2].sum()/(t1 - t0)*1e3:4.1f} kPa/yr")


def crossing(xs, ds, smin=0.5, frac=0.95):
    """(segments ruptured entirely, crossed) for the event slip ds: a weakening segment counts as ruptured entirely
    if ds exceeds smin [m] on the fraction frac of it, the patch as crossed if in addition ds > smin all over the patch"""
    w = [(xs > 40.0) & (xs < 112.5), (xs > 127.5) & (xs < 200.0)]
    n = sum(float(np.mean(ds[m] > smin)) >= frac for m in w)
    p = (xs > 112.5) & (xs < 127.5)
    return n, bool(n and np.all(ds[p] > smin) and all(np.max(ds[m]) > smin for m in w))


def merged_peaks(pk, w=3.0):
    """(t, peak slip rate) with peaks within w years merged, as in the traced figure"""
    out = []
    for t, v in sorted(pk):
        if out and t - out[-1][0] < w:
            out[-1] = max(out[-1], (t, v), key=lambda z: z[1])
        else:
            out.append((t, v))
    return np.array(out).reshape(-1, 2)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("outdir")
    p.add_argument("--runs", nargs="*", default=["qd", "fd"])
    p.add_argument("--t0", type=float, default=100.0, help="start of the statistics [yr] (leaves out the first event)")
    p.add_argument("--big", type=float, nargs="*", default=[0.4, 1.0], help="smallest drops counted [MPa]")
    a = p.parse_args()
    ref = os.path.join(os.path.dirname(os.path.abspath(__file__)), "thomas2014_ref")
    paper = {k: (np.loadtxt(os.path.join(ref, f"fig4_{k}.txt")), np.loadtxt(os.path.join(ref, f"fig3a_{k}.txt"))) for k in ("qd", "fd")}
    cmpd, tends = {}, {}
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    g = np.loadtxt(os.path.join(a.outdir, "geom.in"))
    xs = (-g[:, 1] - 10e3)/1e3 if np.ptp(g[:, 1]) > 0 else g[:, 0]/1e3      # along strike [km], antiplane or in-plane
    seis = (xs >= 40.0) & (xs <= 200.0)
    runs = [r for r in a.runs if os.path.exists(os.path.join(a.outdir, r, "rsf_series.bin"))]
    fig, ax = plt.subplots(len(runs) + 2, 1, figsize=(11, 4.0*(len(runs) + 2)))
    txt = []
    cols = {"qd": "C0", "fd": "C3"}
    for i, r in enumerate(runs):
        t, f = read_series(os.path.join(a.outdir, r, "rsf_series.bin"))
        logv, tau, slip = f[0], f[1], f[3]
        ev = events(os.path.join(a.outdir, r), t)
        # cumulative slip along strike
        aa = ax[i]
        for tt in np.arange(t[0], t[-1], 50.0):
            k = min(np.searchsorted(t, tt), len(t) - 1)
            aa.plot(xs, slip[k], color="C0", lw=0.5, alpha=0.6)
        for (k0, k1, te) in ev:
            aa.plot(xs, slip[k1], color="k", lw=0.8)
        aa.set_xlabel("distance along strike [km]")
        aa.set_ylabel("accumulated slip [m]")
        aa.set_title(f"{r.upper()}: blue every 50 yr, black after each event")
        # mean stress over the seismogenic part
        tav = tau[:, seis].mean(axis=1)
        ax[len(runs)].plot(t, tav, color=cols.get(r, "k"), lw=0.8, label=r.upper())
        cmpd[r], tends[r] = drops(t, tav), t[-1]
        # the events
        pk = phase_peaks(os.path.join(a.outdir, r))
        txt.append(f"{r.upper()}: {len(ev)} events")
        txt.append("   onset [yr]  mean slip 40-200 km [m]  prestress [MPa] (friction)  stress drop [MPa]  peak V [m/s]")
        sdrops = []
        cross = []
        pkall = []
        slips = []
        for e, (k0, k1, te) in enumerate(ev):
            ds = float(np.mean(slip[k1, seis] - slip[k0, seis]))
            pre = float(tav[k0])
            drop = float(tav[k0] - tav[k1])
            if r == "fd" and pk:
                j = int(np.argmin([abs(q[0] - te) for q in pk]))
                vmax = pk[j][1]
            else:
                vmax = float(10**logv[k0:k1 + 1].max())
            pkall.append((te, vmax))
            ax[len(runs) + 1].plot([te], [vmax], "o" if r == "qd" else "s", color=cols.get(r, "k"),
                                   mfc=cols.get(r, "k") if r == "qd" else "none")
            txt.append(f"   {te:9.2f}   {ds:8.3f}   {pre:8.3f} ({pre/50.0:.3f})   {drop:7.3f}   {vmax:8.3f}")
            if ds > 1.0:
                sdrops.append(drop)
                slips.append(ds)
        # crossing the patch: every rupture by itself, as the black lines of their Figure 2 (events() above joins those within a day)
        for (k0, k1, te) in events(os.path.join(a.outdir, r), t, merge_s=60.0):
            if te >= a.t0:
                cross.append(crossing(xs, slip[k1] - slip[k0]))
        if sdrops:
            txt.append(f"   events with mean slip above 1 m: {len(sdrops)}, mean slip {np.mean(slips):.3f} m, "
                       f"mean stress drop {np.mean(sdrops):.3f} MPa")
        cmpd[r + "_cr"] = [c for c in cross if c[0]]
        cmpd[r + "_pk"] = merged_peaks(pkall)
    txt.append("")
    txt.append(f"COMPARISON with Thomas et al. (2014), one event finder for all; from {a.t0:g} yr to the end of each run")
    for r in runs:
        if r not in paper:
            continue
        f4, f3 = paper[r]
        dp = drops(f4[:, 0], f4[:, 1])
        txt.append(f"{r.upper()}: first event  paper {dp[0, 0]:.1f} yr, {dp[0, 1]:.2f} MPa, drop {dp[0, 2]:.2f};  here {cmpd[r][0, 0]:.1f} yr, {cmpd[r][0, 1]:.2f} MPa, drop {cmpd[r][0, 2]:.2f}")
        for big in a.big:
            txt.append(f"  drops of at least {big:g} MPa")
            txt.append(drop_line("paper", dp, a.t0, f4[-1, 0], big))
            txt.append(drop_line("here", cmpd[r], a.t0, tends[r], big))
        cr = cmpd[r + "_cr"]
        if cr:
            P = np.mean([c[1] for c in cr])
            txt.append(f"  ruptures that cross the middle patch, of those that break a whole segment: paper (Figure 8) about {PCROSS[r]} %;  "
                       f"here {100*P:.0f} +- {100*np.sqrt(max(P*(1 - P), 0.25/len(cr))/len(cr)):.0f} % ({sum(c[1] for c in cr)} of {len(cr)})")
        for nm, q, te in (("paper", f3, f4[-1, 0]), ("here", cmpd[r + "_pk"], tends[r])):
            v = q[(q[:, 0] >= a.t0) & (q[:, 0] < te), 1]
            lim = 10.0 if r == "fd" else 1.5
            txt.append(f"  peak slip rate, {nm:5s}: {np.sum(v > lim):3d} events above {lim:g} m/s, one per {(te - a.t0)/max(1, np.sum(v > lim)):4.0f} yr, mean {v[v > lim].mean() if np.any(v > lim) else 0:.1f}, largest {v.max():.1f} m/s")
        ax[len(runs)].plot(f4[:, 0], f4[:, 1] - 4.0, color=cols[r], lw=0.6, alpha=0.8)
    ax[len(runs)].text(0.01, 0.03, "lower pair: Thomas et al. Figure 4, shifted by -4 MPa", transform=ax[len(runs)].transAxes)
    aa = ax[len(runs)]
    aa.axhline(30.0, color="0.6", lw=0.8)
    aa.set_xlabel("time [yr]")
    aa.set_ylabel("mean shear stress 40-200 km [MPa]")
    aa.set_title("Thomas et al. Figure 4 analogue (grey: sigma f0 = 30 MPa)")
    aa.legend()
    aa = ax[len(runs) + 1]
    aa.set_xlabel("event onset [yr]")
    aa.set_ylabel("peak slip rate [m/s]")
    aa.set_title("peak slip rate per event: QD filled (largest series record), FD open (phase peak)")
    fig.tight_layout()
    fig.savefig(os.path.join(a.outdir, "thomas2014.png"), dpi=120)
    open(os.path.join(a.outdir, "thomas2014.txt"), "w").write("\n".join(txt) + "\n")
    print("\n".join(txt))
    print("wrote", os.path.join(a.outdir, "thomas2014.png"))


if __name__ == "__main__":
    main()
