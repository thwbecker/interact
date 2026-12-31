#!/usr/bin/env python3
"""
first_events.py: every first event after a full rupture, for the runs of the onset maps (run_sets.py: a - b 0.005 in the creeping
part, b 0.02 and 0.01, and 0.0015 and 0.015), and the onset with two rules for a partial sequence.

Plate motion S runs from the end of the full rupture (slip rate below 0.1 m/s everywhere) to the onset of the next event, over
S_c (energy_balance.py). Runs and events as in the maps (check_runs.finest, antiplane.py).

Two rules: (N) more than 1.05 events per full rupture, as in the maps and the benchmark; (any) at least one partial rupture.

For a - b 0.0015 and 0.015 S_c is interpolated in W from the runs with 0.005 (g of the creeping part not varied).

S_top: slip of the first creeping cell in the same interval. S_n: Cattania (2019) eq. 2 with L_n of nucleation_length.txt, only at the
a/b where L_n was measured.

Writes first_events.txt, first_events.png and first_events.npz (all events, read by load_slip.py).
"""
import os
import sys
import warnings
from multiprocessing import Pool

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.simplefilter("ignore")
import antiplane as pa              # noqa: E402
import check_runs as cr             # noqa: E402
import nucleation_length as nl      # noqa: E402
import run_sets                     # noqa: E402

# columns of the event table
COLUMNS = ("creep", "law", "b", "ab", "x", "w_lb", "s_c", "s", "s_onset", "s_top", "full", "length")
CREEP, LAW, B, AB, X, W_LB, S_C, S, S_ONSET, S_TOP, FULL, LENGTH = range(len(COLUMNS))
W_MIN = 9.0                             # W/L_b above which nucleation does not fill the fault
X_FIT = 5.6                             # smallest W/L_inf in the fits of S_top
MEDIAN_CUT = {"aging": 0.97, "slip": 1.45, "two": 1.89}     # cuts of S/S_c in README.md, from medians per run (load_slip.py)


def events(d):
    """one run after the first quarter: number of events, full ruptures by surface slip and by length, and the first events after
    full ruptures; None without events"""
    p, r = pa.params(d), pa.whole_sequence(d)
    on, en, ln, full = r["on"], r["en"], r["ln"], r["full"]
    if len(on) == 0:
        return None
    keep = on >= pa.SKIP * pa.end_time(d)
    i = np.arange(1, len(on))
    i = i[keep[i] & full[i - 1]]
    dc_per_yr = pa.YR * p["vpl"] / p["dc"]
    top = np.full(len(i), np.nan)
    fn = os.path.join(d, "fltst_load.dat")
    if os.path.exists(fn):
        t, u = np.loadtxt(fn, usecols=(0, 1), unpack=True, comments="#")
        top = (np.interp(on[i] * pa.YR, t, u) - np.interp(en[i - 1] * pa.YR, t, u)) / p["dc"]
    return dict(n=int(keep.sum()), nf=int(full[keep].sum()), nl=int((ln[keep] >= pa.FULL_LENGTH * p["W"]).sum()),
                S=(on[i] - en[i - 1]) * dc_per_yr, S0=(on[i] - on[i - 1]) * dc_per_yr, top=top, full=full[i], ln=ln[i] / p["W"])


def cached_events(job):
    """(key, events()) for job (key, run directory); kept in first_events.npz in the run directory"""
    key, d = job
    fn, cat = os.path.join(d, "first_events.npz"), os.path.join(d, "rsf_catalog.dat")
    if os.path.exists(fn) and os.path.getmtime(fn) >= os.path.getmtime(cat):
        r = dict(np.load(fn).items())
        return key, dict(r, n=int(r["n"]), nf=int(r["nf"]), nl=int(r["nl"])) if "n" in r else None
    r = events(d)
    pa.save(fn, **(r or {}))
    return key, r


def ratio(r):
    """N of one run"""
    return r["n"] / r["nf"] if r["nf"] else np.nan


def bracket(runs, series, rule):
    """largest size with full ruptures only below the smallest with partial ones, and that one, by rule N or any; None if there is none"""
    sizes = sorted((k[4], r) for k, r in runs.items() if k[:4] == series and r is not None and r["nf"])
    is_partial = (lambda r: ratio(r) > pa.N_PARTIAL) if rule == "N" else (lambda r: r["n"] > r["nf"])
    partial = [x for x, r in sizes if is_partial(r)]
    full = [x for x, r in sizes if not is_partial(r) and (not partial or x < partial[0])]
    return full[-1] if full else None, partial[0] if partial else None


def onset_lines(runs):
    """onsets with both rules, and the runs in which definitions differ"""
    out = ["# onsets [W/L_inf] with two rules: N, more than 1.05 events per full rupture; any, at least one partial rupture",
           "# vs a-b  law      b    a/b   rule N              rule any            differ"]
    for series in sorted(set(k[:4] for k in runs)):
        a, b = bracket(runs, series, "N"), bracket(runs, series, "any")
        out.append("%7s  %-5s %5.2f %6.3f   %6s to %-6s    %6s to %-6s    %s" % (series + a + b + ("DIFFERENT" if a != b else "",)))
    out.append("# runs where the rules differ, or where a rupture is longer than 0.9 W without surface slip or the reverse: events, full by "
               "surface slip, by length")
    for k in sorted(k for k in runs if runs[k]):
        r = runs[k]
        differ = (ratio(r) > pa.N_PARTIAL) != (r["n"] > r["nf"])
        if differ or r["nf"] != r["nl"]:
            out.append("%7s  %-5s %5.2f %6.3f %6g  %4i %4i %4i%s" % (k + (r["n"], r["nf"], r["nl"], "  rules differ" if differ else "")))
    without = ["%s %s b %g a/b %g W/L_inf %g" % k for k in sorted(runs) if runs[k] and runs[k]["n"] and not runs[k]["nf"]]
    return out + ["# runs with events but without a full rupture: " + (", ".join(without) or "none")]


def s_c_at(s_c, key):
    """S_c of a run; for another a - b of the creeping part interpolated in W, as S_c goes with W^(1/2)"""
    if key[0] == "0.005":
        return s_c.get(key[1:], np.nan)
    z = sorted((q[3], v / q[3] ** 0.5) for q, v in s_c.items() if q[:3] == key[1:4] and np.isfinite(v))
    if not z:
        return np.nan
    return np.interp(np.log(key[4]), np.log([v[0] for v in z]), [v[1] for v in z]) * key[4] ** 0.5


def event_table(runs, s_c):
    """one row per first event, columns COLUMNS"""
    rows = []
    for k in sorted(k for k in runs if runs[k]):
        r = runs[k]
        w_lb, sc = k[4] / (np.pi * (1 - k[3]) ** 2), s_c_at(s_c, k)
        for j in range(len(r["S"])):
            rows.append((float(k[0]), pa.LAWS.index(k[1])) + k[2:] + (w_lb, sc, r["S"][j], r["S0"][j], r["top"][j], r["full"][j], r["ln"][j]))
    return np.array(rows, float)


def best_cut(x, full):
    """value that separates full (x at least the value) from other events best: mean of the fractions of both classes that are right"""
    c = np.unique(x)
    return c[int(np.argmax([0.5 * ((x[full] >= v).mean() + (x[~full] < v).mean()) for v in c]))]


def class_medians(x, full, groups):
    """median of x per run and class of event, and the class"""
    m = [(np.median(x[g & c]), is_full) for g in groups for c, is_full in ((full, True), (~full, False)) if (g & c).any()]
    return np.array([v[0] for v in m]), np.array([v[1] for v in m])


def cuts_of_medians(x, full):
    """values of x that separate the medians best, and the number right"""
    c = np.unique(x)
    n = [((x >= v) == full).sum() for v in c]
    return [v for v, k in zip(c, n) if k == max(n)], max(n)


def points(q):
    """[(a/b, W/L_inf, rows)] of the runs in the event table q"""
    return [(ab, x, (q[:, AB] == ab) & (q[:, X] == x)) for ab, x in sorted(set(map(tuple, q[:, [AB, X]])))]


def right(x, full, v):
    """percent of the full ruptures with x of at least v, and of the events that stop with x below v"""
    return 100 * (x[full] >= v).mean(), 100 * (x[~full] < v).mean()


def spread(x):
    """number, range and median"""
    return len(x), x.min(), x.max(), np.median(x)


def threshold_of_set(name, q, old_cut):
    """lines for the events q of one law, b and creeping part: every event counted, then one median per run and class"""
    x, full = q[:, S] / q[:, S_C], q[:, FULL] > 0
    if full.all() or not full.any():
        return ["%s: %i events, all %s" % (name, len(x), "full" if full.all() else "stop")]
    runs = points(q)
    both = [(ab, size, x[g & ~full], x[g & full]) for ab, size, g in runs if (g & full).any() and (g & ~full).any()]
    reverse = ["    a/b %g W/L_inf %g: stops up to %.2f (%i), full from %.2f (%i)" % (ab, size, stop.max(), len(stop), broke.min(), len(broke))
               for ab, size, stop, broke in both if stop.max() > broke.min()]
    cut = best_cut(x, full)                                                     # both classes have the same weight
    cut_events = max(np.unique(x), key=lambda v: ((x >= v) == full).sum())      # all events have the same weight
    mx, mfull = class_medians(x, full, [g for _, _, g in runs])
    best, n_right = cuts_of_medians(mx, mfull)
    out = ["%s: full %i, S/S_c %.2f to %.2f (median %.2f); stop %i, %.2f to %.2f (median %.2f); " % ((name,) + spread(x[full]) + spread(x[~full])) +
           "cut %.2f: full right %.0f, stop right %.0f percent; both %i, reversed %i" % ((cut,) + right(x, full, cut) + (len(both), len(reverse)))]
    out += reverse
    out.append("    cut with the most events right %.3f: full right %.0f, stop right %.0f percent" % ((cut_events,) + right(x, full, cut_events)))
    out.append("    medians per run and class: full %i, stop %i; best cut %.2f to %.2f, right %i of %i; " %
               (mfull.sum(), (~mfull).sum(), min(best), max(best), n_right, len(mfull)) +
               "cut %.2f: full %i, stop %i right; full from %.2f, stop up to %.2f" %
               (old_cut, (mx[mfull] >= old_cut).sum(), (mx[~mfull] < old_cut).sum(), mx[mfull].min(), mx[~mfull].max()))
    return out


def threshold_lines(table):
    """does one value of S/S_c separate the events that break the fault from those that stop?"""
    out = ["# first events after a full rupture, W above 9 L_b. Every event counts, large catalogues more than small ones.",
           "# cut: best single value of S/S_c; both: runs with full and stopping first events, reversed: those in which one that stops has a "
           "larger S than one that is full"]
    for creep, law, b in sorted(set(map(tuple, table[:, [CREEP, LAW, B]]))):
        q = table[(table[:, CREEP] == creep) & (table[:, LAW] == law) & (table[:, B] == b)]
        name = pa.LAWS[int(law)]
        out += threshold_of_set("%6.4f %-5s b %.2f" % (creep, name, b), q, MEDIAN_CUT[name])
    return out


def creep_slip_lines(table):
    """exponent of W in S_top, from the medians of the runs with full ruptures only and W/L_inf of at least X_FIT, aging law"""
    out = ["# aging law, S_top against W: a - b of the creeping part, a/b, runs with full ruptures only and W/L_inf >= %g, exponent" % X_FIT]
    aging = table[(table[:, LAW] == pa.LAWS.index("aging")) & (table[:, X] >= X_FIT)]
    for creep in np.unique(aging[:, CREEP]):
        q = aging[aging[:, CREEP] == creep]
        medians = [(ab, x, np.nanmedian(q[g, S_TOP])) for ab, x, g in points(q) if q[g, FULL].all()]
        for ab in np.unique(q[:, AB]):
            v = np.log([m[1:] for m in medians if m[0] == ab])
            if len(v) > 2:
                out.append("%7.4f %6.3f %3i %6.2f" % (creep, ab, len(v), np.polyfit(v[:, 0], v[:, 1], 1)[0]))
    return out


def onset_event_lines(runs, table):
    """medians of the slip measures next to each onset (a - b 0.005, b 0.02)"""
    out = ["# the same event by event, medians per point next to the onset (largest size with full ruptures only, smallest with partial ones), "
           "in dc:",
           "# law a/b W/L_inf class n   S(end to onset)  S(onset to onset)  S_top   S_n(eq. 2, L_n for v_pl/10, v_pl/100)   S_c"]
    width = nl.read()
    for series in sorted(set(k[:4] for k in runs if k[0] == "0.005" and k[2] == 0.02)):
        _, law, b, ab = series
        s_n = np.pi * (1 - ab) * np.log(1e9) * np.array(width.get((law, ab), (0, np.nan, np.nan))[1:])
        for x in bracket(runs, series, "N"):
            m = np.all(table[:, [CREEP, LAW, B, AB, X]] == (0.005, pa.LAWS.index(law), b, ab, x or -1), axis=1)
            for is_full in (1, 0):
                q = table[m & (table[:, FULL] == is_full)]
                if len(q):
                    out.append("%-5s %5.3f %5g %-4s %4i  %7.1f %7.1f %7.1f %7.1f %7.1f %7.1f" %
                               ((law, ab, x, "full" if is_full else "stop", len(q)) +
                               tuple(np.median(q[:, j]) for j in (S, S_ONSET, S_TOP)) + tuple(s_n) + (q[0, S_C],)))
    return out


def plot(table):
    """S/S_c of all first events by a/b, one panel per law"""
    ink, grid = "#52514e", "#e4e3df"
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#b5b4ae", "xtick.color": ink, "ytick.color": ink,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(1, 3, figsize=(10.2, 3.9), sharey=True)
    rng = np.random.default_rng(1)
    for a, law, title in zip(ax, (0, 1, 2), ("aging law", "slip law", "two state variables")):
        q = table[(table[:, CREEP] == 0.005) & (table[:, LAW] == law) & (table[:, B] == 0.02)]
        full = q[:, FULL] > 0
        ab = sorted(set(q[:, AB]))
        pos = np.array([ab.index(v) for v in q[:, AB]], float)
        for m, dx, col, mk, lab in ((full, -0.17, "#2a78d6", "o", "breaks the fault"), (~full, 0.17, "#eb6834", "v", "stops")):
            a.plot(pos[m] + dx + rng.uniform(-0.12, 0.12, m.sum()), q[m, S] / q[m, S_C], mk, ms=3.4, color=col, mec="w", mew=0.25, label=lab)
        a.axhline(1.0, color=ink, lw=1)
        a.set(yscale="log", xticks=range(len(ab)), xlabel="a/b", ylim=(0.008, 12))
        a.set_xticklabels(["%g" % v for v in ab])
        a.set_title(title, loc="left")
        a.grid(axis="y", color=grid, lw=0.7)
        a.set_axisbelow(True)
    ax[0].set_ylabel(r"plate motion since the full rupture / S$_c$")
    ax[0].yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
    h, lb = ax[0].get_legend_handles_labels()
    fig.legend(h, lb, loc="lower center", ncol=2, frameon=False, markerscale=1.8)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig("first_events.png", dpi=200)


def main():
    jobs = [((creep,) + k, d) for creep, dirs in run_sets.by_creep() for k, d in cr.finest(dirs).items()]
    jobs.sort(key=lambda j: -os.path.getsize(os.path.join(j[1], "rsf_catalog.dat")))
    with Pool(32) as pool:
        runs = dict(pool.imap_unordered(cached_events, jobs))
    out = onset_lines(runs)
    table = event_table(runs, pa.read_s_c())
    np.savez("first_events.npz", E=table, columns=" ".join(COLUMNS))
    creep_slip = creep_slip_lines(table)
    table = table[(table[:, W_LB] >= W_MIN) & np.isfinite(table[:, S_C])]
    out += threshold_lines(table) + onset_event_lines(runs, table) + creep_slip
    open("first_events.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))
    plot(table)


if __name__ == "__main__":
    main()
