#!/usr/bin/env python3
"""Movie of one megathrust event, quasi-dynamic (QD) next to fully dynamic (FD): slip rate and change of shear stress along the
megathrust against time and, if wanted, the waves in the rock around it.

What the runs have to save (both are off or thinned in regular runs, see run_case.sh):
  QD   every step of the event:     run_case.sh .. qd <years> -rsf_series_stride 1
  FD   snapshots inside the phase:  run_case.sh .. fd_mpi <years> -fd_mode 1 -fd_snapshot_dt 0.25
  waves (optional), from the FD snapshots:  wavefield_2d.py casedir/fd_mpi 1 waves.npz
Both runs should start from the same state shortly before the event (start_state.py).

usage: movie_event.py out.mp4 casedir [--qd qd] [--fd fd_mpi] [--phase 1] [--waves waves.npz] [--tmin -20] [--tmax 200] [--dt 1]
                      [--fps 12] [--title text] [--still t (writes out.png at that time instead)]
Time zero is when the slip rate of the megathrust first reaches 0.1 m/s, in each run by itself."""
import argparse
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                    # noqa: E402
from matplotlib.animation import FFMpegWriter                      # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm     # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_cascadia_cycles import read_series, events               # noqa: E402
from wavefield_2d import read_faults, read_snapshots               # noqa: E402

YR = 3.15576e7
QD, FD, INK, INK2, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e4e4e4"
VMIN, VMAX = 1e-3, 10.0                                            # slip-rate range shown [m/s]
RATE = LinearSegmentedColormap.from_list("rate", ["#ffffff", "#9ecbf5", "#257de0", "#0b2f63"])


def megathrust_first(cdir, n):
    """elements of the megathrust (group 0), from the trench down dip, and their distance along it [km]"""
    geom = np.loadtxt(os.path.join(cdir, "geom", [f for f in os.listdir(cdir + "/geom") if f.startswith("geom_") and f.endswith(".in")][0]))
    el = np.where(geom[:, 7] == 0)[0]
    el = el[np.argsort(geom[el, 0])]
    s = np.cumsum(2*geom[el, 5]) - geom[el, 5]
    return el, s/1e3


def load_qd(cdir, run, el):
    """time [s], slip rate [m/s], shear stress [MPa] on the megathrust around the first event of the run"""
    d = os.path.join(cdir, run)
    t, f = read_series(d + "/rsf_series.bin")
    i, j, _ = events(d, t)[0]
    a, b = max(i - 200, 0), min(j + 50, len(t))
    return (t[a:b] - t[i])*YR, 10.0**f[0][a:b][:, el], f[1][a:b][:, el]


def load_fd(cdir, run, phase, el):
    t, v, tau, _, _ = read_snapshots(os.path.join(cdir, run, "fd_phase_%d_snap.bin" % phase))
    return t, abs(v[:, el]), tau[:, el]


def at_times(t, v, tau, times):
    """the run at the wanted times after the slip rate first reaches 0.1 m/s: log10 rate and stress linear in time;
    NaN before and after the record. The stress is relative to the first wanted time in the record"""
    t = t - t[np.argmax(v.max(1) >= 0.1)]
    k = np.clip(np.searchsorted(t, times), 1, len(t) - 1)
    w = ((times - t[k-1])/(t[k] - t[k-1]))[:, None]
    lv = np.log10(np.maximum(v, 1e-12))
    V = 10.0**((1 - w)*lv[k-1] + w*lv[k])
    S = (1 - w)*tau[k-1] + w*tau[k]
    out = (times < t[0]) | (times > t[-1])
    V[out] = S[out] = np.nan
    return V, S - S[np.argmax(~out)], t


p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("out")
p.add_argument("case")
p.add_argument("--qd", default="qd")
p.add_argument("--fd", default="fd_mpi")
p.add_argument("--phase", type=int, default=1)
p.add_argument("--waves")
p.add_argument("--tmin", type=float, default=-20.0)
p.add_argument("--tmax", type=float, default=200.0)
p.add_argument("--dt", type=float, default=1.0)
p.add_argument("--fps", type=int, default=12)
p.add_argument("--title", default="")
p.add_argument("--still", type=float)
o = p.parse_args()

el, s = megathrust_first(o.case, None)
times = np.arange(o.tmin, o.tmax + 0.5*o.dt, o.dt)
fd_raw = load_fd(o.case, o.fd, o.phase, el)
runs = [("QD", QD) + at_times(*load_qd(o.case, o.qd, el), times), ("FD", FD) + at_times(*fd_raw, times)]
t0_fd = fd_raw[0][np.argmax(fd_raw[1].max(1) >= 0.1)]              # time zero of the FD panels, in the time of the snapshots

waves = np.load(o.waves) if o.waves else None
nrow = 4 if waves is not None else 3
fig = plt.figure(figsize=(12.8, 11.6 if waves is not None else 8.6))
grid = fig.add_gridspec(nrow, 2, height_ratios=([1.5] if waves is not None else []) + [1, 1, 1.35],
                        hspace=0.42, wspace=0.16, left=0.07, right=0.92, top=0.93, bottom=0.06)
plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2})
title = fig.text(0.07, 0.965, "", fontsize=14, fontweight="bold", color=INK)

# the waves in the rock, FD only
if waves is not None:
    ax = fig.add_subplot(grid[0, :])
    vz = waves["vz"]
    lim = np.percentile(abs(vz).max((1, 2)), 90)*0.25
    im = ax.imshow(vz[0].T, origin="upper", extent=(waves["x"][0], waves["x"][-1], waves["z"][-1], waves["z"][0]), cmap="RdBu_r", vmin=-lim, vmax=lim,
                   interpolation="bilinear", aspect="equal")
    x, z, half, tx, tz, _ = read_faults(os.path.join(o.case, "geom"))
    ax.plot(np.array([x - half*tx, x + half*tx])/1e3, np.array([z - half*tz, z + half*tz])/1e3, "-", color=INK, lw=1.0)
    ax.set_xlim(waves["x"][0], waves["x"][-1])
    ax.set_title("FD: vertical velocity of the rock [m/s], up positive, and the faults", loc="left", fontsize=10.5, color=INK)
    ax.set_xlabel("distance [km]")
    ax.set_ylabel("depth [km]")
    cb = fig.colorbar(im, cax=ax.inset_axes([1.015, 0, 0.014, 1]))
    cb.outline.set_visible(False)

# the megathrust: slip rate, stress change, slip rate against distance and time
lines, marks = [], []
smax = np.nanpercentile(abs(np.concatenate([r[3] for r in runs])), 99.9)*1.15
for c, (name, color, V, S, _) in enumerate(runs):
    a = fig.add_subplot(grid[nrow-3, c])
    a.set_yscale("log")
    a.set_ylim(1e-4, 20)
    a.set_title(name + ": slip rate on the megathrust [m/s]", loc="left", fontsize=10.5, color=INK)
    b = fig.add_subplot(grid[nrow-2, c])
    b.set_ylim(-smax, smax)
    b.axhline(0, color=INK2, lw=0.8)
    b.set_title(name + ": change of shear stress [MPa]", loc="left", fontsize=10.5, color=INK)
    for q in (a, b):
        q.grid(color=GRID, lw=0.8)
        q.set_axisbelow(True)
        q.set_xlim(0, s[-1])
        for side in ("top", "right"):
            q.spines[side].set_visible(False)
    lines.append((a.plot(s, V[0], color=color, lw=2)[0], b.plot(s, S[0], color=color, lw=2)[0]))
    m = fig.add_subplot(grid[nrow-1, c])
    pc = m.pcolormesh(s, times, np.clip(np.where(np.isnan(V), VMIN, V), VMIN, VMAX), norm=LogNorm(VMIN, VMAX), cmap=RATE, shading="nearest", rasterized=True)
    m.set_title(name + ": slip rate against distance and time [m/s]", loc="left", fontsize=10.5, color=INK)
    m.set_xlabel("distance along the megathrust from its upper end [km]")
    if c == 0:
        m.set_ylabel("time [s]")
    marks.append(m.axhline(times[0], color=FD, lw=1.5))
cb = fig.colorbar(pc, cax=m.inset_axes([1.03, 0, 0.03, 1]))
cb.outline.set_visible(False)


def draw(k):
    title.set_text("%s   %4.0f s" % (o.title, times[k]))
    for (a, b), m, r in zip(lines, marks, runs):
        a.set_ydata(r[2][k])
        b.set_ydata(r[3][k])
        m.set_ydata([times[k], times[k]])
    if waves is not None:
        im.set_data(vz[np.argmin(abs(waves["t"] - (times[k] + t0_fd)))].T if times[k] + t0_fd >= waves["t"][0] else 0*vz[0].T)


if o.still is not None:
    draw(int(np.argmin(abs(times - o.still))))
    fig.savefig(os.path.splitext(o.out)[0] + ".png", dpi=110)
else:
    w = FFMpegWriter(fps=o.fps, codec="libx264", extra_args=["-pix_fmt", "yuv420p", "-crf", "20"])
    with w.saving(fig, o.out, dpi=110):
        for k in range(len(times)):
            draw(k)
            w.grab_frame()
