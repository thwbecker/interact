#!/usr/bin/env python3
"""QD against FD for run_thomas2014.sh, in the manner of Thomas et al. (2014, JGR 119, 1986-2004),
Figures 2 to 4: cumulative slip along strike every 50 yr and after each event, the mean shear
stress over 40 to 200 km (velocity weakening plus middle patch) against time, and the events'
peak slip rates; with a table of event onsets, mean slip and stress drop over 40 to 200 km, and
peak slip rate (QD: largest series record; FD: the phase's peak from run.log).

Usage: plot_thomas2014.py fd_checks/thomas2014/thomas2014_dx<dx> [--runs qd fd]
Writes thomas2014.png and thomas2014.txt into that directory. Thomas et al. report, for their
standard rate-and-state case: FD events with fractionally larger slip, mean stress drops of about
1.26 MPa (FD) against 0.99 MPa (QD), peak prestress equivalent to friction 0.54 (FD) and 0.55 (QD),
rupture speeds 3.56 against 0.98 km/s and peak slip rates about ten times higher in FD.
"""
import argparse
import os
import re
import sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "subduction2d"))
from plot_cascadia_cycles import read_series, events   # noqa: E402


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


def main():
    p = argparse.ArgumentParser()
    p.add_argument("outdir")
    p.add_argument("--runs", nargs="*", default=["qd", "fd"])
    a = p.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    g = np.loadtxt(os.path.join(a.outdir, "geom.in"))
    xs = (-g[:, 1] - 10e3)/1e3                      # along strike [km]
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
        # the events
        pk = phase_peaks(os.path.join(a.outdir, r))
        txt.append(f"{r.upper()}: {len(ev)} events")
        txt.append("   onset [yr]  mean slip 40-200 km [m]  prestress [MPa] (friction)  stress drop [MPa]  peak V [m/s]")
        drops = []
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
            ax[len(runs) + 1].plot([te], [vmax], "o" if r == "qd" else "s", color=cols.get(r, "k"),
                                   mfc=cols.get(r, "k") if r == "qd" else "none")
            txt.append(f"   {te:9.2f}   {ds:8.3f}   {pre:8.3f} ({pre/50.0:.3f})   {drop:7.3f}   {vmax:8.3f}")
            if ds > 1.0:
                drops.append(drop)
                slips.append(ds)
        if drops:
            txt.append(f"   events with mean slip above 1 m: {len(drops)}, mean slip {np.mean(slips):.3f} m, "
                       f"mean stress drop {np.mean(drops):.3f} MPa")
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
