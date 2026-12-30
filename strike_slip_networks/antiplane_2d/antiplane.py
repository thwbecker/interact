#!/usr/bin/env python3
"""
antiplane.py: functions shared by the analysis scripts of the 2-D antiplane runs (gen_antiplane.py, run_phase_diagram.py).

Definitions used everywhere:
  event            max slip rate above -vel_event (0.1 m/s) in rsf_catalog.dat; events that start within MERGE_S (1 h) of the end of
                   the previous one belong to it (slip-rate bursts at the fault ends, brief crossings of the threshold)
  full rupture     slips the surface cell by more than SURF_DC dc
  start of a run   the first quarter (SKIP) of each run is left out, as it depends on the initial state
  N                events per full rupture; a sequence has partial ruptures if N > N_PARTIAL
Times are in yr in the catalogs and in s in the series; lengths in m unless stated.

  input and state  params, option, log_value, run_key, run_name, run_finished
  output files     read_monitor, end_time, read_catalog, open_series, max_slip_rate
  events           merge_events, fast_intervals, surface_slip, full_ruptures, whole_sequence, analyze, letters
  statistics       events_per_full, has_partial, stats, n_lengths, repeat_period
  tables           read_table, read_s_c
"""
import os
import warnings

import numpy as np

YR = 365.25 * 86400.0
MERGE_S = 3600.0
SKIP = 0.25
N_PARTIAL = 1.05
# of 27941 events 5350 slip the surface by up to 1 dc, none by 1 to 10 dc
SURF_DC = 5.0
FULL_LENGTH = 0.9                       # length [W] of a full rupture where the surface slip is not known
LOG_V_EVENT = -1.0                      # log10 of the slip rate [m/s] of an event, for the all-cell series
# order of the fields in series.bin
LOG_V, TAU, SLIP = 0, 1, 3
LAWS = ("aging", "slip", "two")


# ---------------------------------------------------------------- input and state of a run

def params(d):
    """params.txt of gen_antiplane.py as a dictionary"""
    w = open(os.path.join(d, "params.txt")).read().split()
    return {w[i]: (w[i + 1] if w[i] in ("model", "law", "vs_law") else float(w[i + 1])) for i in range(0, len(w) - 1, 2)}


def option(d, key):
    """value of a numerical option in run.opts"""
    w = open(os.path.join(d, "run.opts")).read().split()
    return float(w[w.index(key) + 1])


def log_value(d, key):
    """number after key in rsf_solve.log, None if absent"""
    s = open(os.path.join(d, "rsf_solve.log"), errors="replace").read()
    return float(s.split(key)[1].split()[0]) if key in s else None


def run_name(law, b, ab, x):
    """directory name of a run"""
    return "si_%s_b%g_ab%g_X%g" % (law, b, ab, x)


def run_key(d):
    """(law, b, a/b, W/L_inf) from the directory name si_<law>_b<b>_ab<a/b>_X<W/L_inf>"""
    n = os.path.basename(d.rstrip("/"))
    law, rest = n[3:].split("_b", 1)
    b, rest = rest.split("_ab")
    ab, x = rest.split("_X")
    return law, float(b), float(ab), float(x)


def run_finished(d):
    """True if rsf_solve.log ends with the /usr/bin/time line of a run that exited normally (a failed or killed run also gets
    a "wall" line, after "Command exited with non-zero status" or "Command terminated by signal")"""
    try:
        tail = open(os.path.join(d, "rsf_solve.log"), errors="replace").read().splitlines()[-3:]
    except OSError:
        return False
    if not tail or not tail[-1].startswith("wall"):
        return False
    return not any("non-zero status" in t or "terminated by signal" in t for t in tail)


# ---------------------------------------------------------------- output files

def read_monitor(d, cols=(2, 4)):
    """columns of rsf_monitor.dat (default time [yr], log10 max slip rate), without comment lines and lines cut off when a run
    was interrupted (on restart the marker is appended to the cut line)"""
    fn = os.path.join(d, "rsf_monitor.dat")
    with open(fn) as f:
        nf = next((len(line.split()) for line in f if not line.startswith("#")), None)

    def whole_lines(f):
        for line in f:
            if len(line.split()) == nf and "#" not in line:
                yield line
    with open(fn) as f:
        return np.loadtxt(whole_lines(f), usecols=cols, ndmin=2)


def end_time(d):
    """time [yr] up to which the run has been computed"""
    return read_monitor(d, (2,))[-1, 0]


def read_catalog(d):
    """rsf_catalog.dat; an empty array for a run without events"""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        return np.loadtxt(os.path.join(d, "rsf_catalog.dat"), ndmin=2)


def open_series(d):
    """all-cell series series.bin: times [s] and the fields [record, field (LOG_V, TAU [MPa], SLIP), cell]; mapped, as the files
    of large runs do not fit in memory; an incomplete last record is left out"""
    fn = os.path.join(d, "series.bin")
    h = np.fromfile(fn, "<i4", 3)
    rec = np.dtype([("t", "<f8"), ("f", "<f4", (int(h[2]), int(h[1])))])
    n = (os.path.getsize(fn) - 12) // rec.itemsize
    s = np.memmap(fn, dtype=rec, mode="r", offset=12, shape=(n,))
    return per_record(d, "times.npz", "t", lambda: np.array(s["t"])), s["f"]


def max_slip_rate(d):
    """log10 of the max slip rate of each record of the all-cell series"""
    f = open_series(d)[1]
    return per_record(d, "vmax.npz", "vm", lambda: np.array([f[i, LOG_V].max() for i in range(len(f))]))


def per_record(d, name, key, compute):
    """values for each record of the all-cell series, kept in the file name in the run directory, as reading them from series.bin
    goes through the whole file (tens of GB for large runs)"""
    cache = os.path.join(d, name)
    if os.path.exists(cache) and os.path.getmtime(cache) >= os.path.getmtime(os.path.join(d, "series.bin")):
        return np.load(cache)[key]
    values = compute()
    save(cache, **{key: values})
    return values


def save(fn, **values):
    """npz file written under another name first, as several scripts may read it"""
    tmp = "%s.%i.tmp.npz" % (fn[:-4], os.getpid())
    np.savez(tmp, **values)
    os.replace(tmp, fn)


# ---------------------------------------------------------------- events

def merge_events(c, gap=MERGE_S):
    """events of the catalog c, those that start less than gap [s] after the end of the previous one merged:
    onset [yr], end [yr], largest number of cells above the threshold"""
    on, en, nc = [], [], []
    for r in c:
        if on and (r[1] - en[-1]) * YR < gap:
            en[-1] = max(en[-1], r[2])
            nc[-1] = max(nc[-1], r[4])
        else:
            on.append(r[1])
            en.append(r[2])
            nc.append(r[4])
    return np.array(on), np.array(en), np.array(nc)


def fast_intervals(t, vm, limit=LOG_V_EVENT, gap=MERGE_S):
    """[first, last] records with a max slip rate above 10^limit m/s in a series with times t [s], merged as in merge_events"""
    ev = []
    for i in np.flatnonzero(vm > limit):
        if ev and t[i] - t[ev[-1][1]] < gap:
            ev[-1][1] = i
        else:
            ev.append([i, i])
    return ev


def surface_slip(d, p, on, c=None):
    """slip [dc] of the surface cell in each of the merged events that start at on [yr], from one hour before the onset to one
    hour after the last arrest; nan without a surface station or if the setup has no free surface"""
    us = np.full(len(on), np.nan)
    fn = os.path.join(d, "fltst_top.dat")
    if len(on) == 0 or p["model"] != "cattania" or not os.path.exists(fn):
        return us
    if c is None:
        c = read_catalog(d)
    t, u = np.loadtxt(fn, usecols=(0, 1), unpack=True, ndmin=2)
    following = np.append(on[1:], np.inf)
    for i in range(len(on)):
        end = c[(c[:, 1] >= on[i]) & (c[:, 1] < following[i]), 2].max()
        us[i] = np.interp(end * YR + 3600.0, t, u) - np.interp(on[i] * YR - 3600.0, t, u)
    return us / p["dc"]


def full_ruptures(p, r):
    """True for each event that breaks the whole fault: it slips the surface cell by more than SURF_DC dc. Where that is not known,
    its length is at least 0.9 W, or 0.9 times the longest event if none reaches W (with a high catalog threshold such as 0.1 m/s
    the length above the threshold can be shorter than the slipping region). r: us surface slip [dc], ln length [m]"""
    ln, us = r["ln"], r.get("us")
    if len(ln) == 0:
        return np.zeros(0, bool)
    if us is not None and np.all(np.isfinite(us)):
        return us > SURF_DC
    return ln >= FULL_LENGTH * min(p["W"], ln.max())


def whole_sequence(d, gap=MERGE_S):
    """all events of a run, finished or not, the first quarter included: onset and end [yr], length [m], surface slip [dc], full"""
    p, c = params(d), read_catalog(d)
    on, en, nc = merge_events(c, gap)
    r = dict(on=on, en=en, ln=nc * p["ds"], us=surface_slip(d, p, on, c))
    r["full"] = full_ruptures(p, r)
    return r


def letters(full):
    """sequence as text, F: full rupture, p: partial rupture"""
    return "".join("F" if x else "p" for x in full)


def analyze(d):
    """parameters and events after the first quarter of the run: onset [yr], length [m], surface slip [dc], nucleation point (only
    with an all-cell series: cell of the largest slip rate in the first record above 1e-3 m/s, 0: surface, 1: W). Kept in events.npz
    in the run directory, so that series.bin can be removed afterwards"""
    cache = os.path.join(d, "events.npz")
    newest = max(os.path.getmtime(os.path.join(d, f)) for f in ("series.bin", "rsf_catalog.dat") if os.path.exists(os.path.join(d, f)))
    if os.path.exists(cache) and os.path.getmtime(cache) >= newest:
        z = np.load(cache)
        p, r = params(d), {k: z[k] for k in ("on", "ln", "nuc", "us") if k in z}
        if "us" in r:
            return p, r
        r["us"] = surface_slip(d, p, r["on"])           # cache of an older version
    else:
        p, r = compute_events(d)
    save(cache, **r)
    return p, r


def compute_events(d):
    """analyze() without the cache"""
    p = params(d)
    has_series = os.path.exists(os.path.join(d, "series.bin"))
    t, f = open_series(d) if has_series else (read_monitor(d, (2,))[:, 0] * YR, None)
    c = read_catalog(d)
    if c.size == 0:
        return p, dict(on=np.zeros(0), ln=np.zeros(0), nuc=np.zeros(0), us=np.zeros(0))
    on, _, nc = merge_events(c)
    keep = on >= SKIP * t[-1] / YR
    on, ln = on[keep], nc[keep] * p["ds"]
    nuc = np.full(len(on), np.nan)
    if has_series:
        nvw = int(p["nvw"])
        for k, t0 in enumerate(on):
            i = np.searchsorted(t / YR, t0 - 1e-12)
            while i < len(t) and np.max(f[i, LOG_V]) < -3:
                i += 1
            if i < len(t):
                nuc[k] = (np.argmax(f[i, LOG_V][:nvw]) + 0.5) / nvw
    return p, dict(on=on, ln=ln, nuc=nuc, us=surface_slip(d, p, on, c))


# ---------------------------------------------------------------- statistics of a sequence

def events_per_full(full):
    """N, nan without a full rupture"""
    return len(full) / full.sum() if len(full) and full.sum() else np.nan


def has_partial(full):
    """sequence with partial ruptures by the rule of the maps, N > 1.05"""
    return events_per_full(full) > N_PARTIAL


def n_lengths(ln, scale, gap=0.05):
    """number of distinct rupture lengths: sorted lengths / scale split where neighbours differ by more than gap"""
    if len(ln) == 0:
        return 0
    v = np.sort(np.asarray(ln) / scale)
    return 1 + int(np.sum(np.diff(v) > gap))


def repeat_period(on, ln, scale, tol=0.01, pmax=16):
    """smallest p such that, over the second half of the sequence (at least 3 p values), interevent times repeat after p events to
    tol times their mean and rupture lengths to tol times scale; 0 if there is none up to pmax"""
    dt = np.diff(on)
    ln = np.asarray(ln)[:-1]
    for per in range(1, pmax + 1):
        m = max(3 * per, len(dt) // 2)
        if len(dt) < m + per:
            return 0
        if np.max(np.abs(dt[-m:] - dt[-m - per:-per])) <= tol * dt.mean() and np.max(np.abs(ln[-m:] - ln[-m - per:-per])) <= tol * scale:
            return per
    return 0


def stats(p, r):
    """number of events and full ruptures, alpha: N, coefficients of variation of the interevent times (cv: all events, cvfull: full
    ruptures), nlen and period as above. alpha needs three full ruptures"""
    on, ln = r["on"], r["ln"]
    full = full_ruptures(p, r)
    s = dict(n=len(on), nfull=int(full.sum()), alpha=np.nan, cv=np.nan, cvfull=np.nan,
             ffull=full.mean() if len(on) else np.nan,
             fcenter=np.mean(np.abs(r["nuc"] - 0.5) < 0.25) if len(on) else np.nan)
    if len(on) > 2:
        dt = np.diff(on)
        s["cv"] = dt.std(ddof=1) / dt.mean()
    if full.sum() > 2:
        dt = np.diff(on[full])
        s["cvfull"] = dt.std(ddof=1) / dt.mean()
        s["alpha"] = events_per_full(full)
    # lengths relative to W, or to the longest event if none reaches W
    scale = min(p["W"], ln.max()) if len(ln) else p["W"]
    s["nlen"] = n_lengths(ln, scale)
    s["period"] = repeat_period(on, ln, scale) if len(on) > 3 else 0
    return s


# ---------------------------------------------------------------- tables written by other scripts

def read_table(fn, columns=0):
    """fields of the lines of a text table that are not comments and have at least the given number of columns"""
    return [w for w in (line.split() for line in open(fn) if line[0] != "#") if len(w) > columns]


def read_s_c(column=9):
    """S_c/dc (or with column 10 the breakdown work g) by (law, b, a/b, W/L_inf) from energy_balance.txt"""
    return {(w[0], float(w[1]), float(w[2]), float(w[3])): float(w[column]) for w in read_table("energy_balance.txt", 12)}
