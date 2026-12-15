#!/usr/bin/env python3
"""bp3ve_compare.py: coarse-state comparison of two case directories
(e.g. the same case at two resolutions, or continuous vs extended).

usage: bp3ve_compare.py dirA dirB [tol] [maxper] [member_tol] [dT_tol]
       tol         interval tolerance for the periodic tail, yr   (0.5)
       maxper      longest period searched                       (40)
       member_tol  members must agree to this, yr                (3.0)
       dT_tol      recurrence change must agree to this, points  (2.0)

For every tag present in both directories (el, tm<tM>) the settled
state is found as in bp3ve_analyze.py (longest periodic tail, whole
periods) and compared: same period or both aperiodic, members within
member_tol, dT (percent vs the directory's own el) within dT_tol and of
the same sign.  The comparison is COARSE on purpose: near a bifurcation
the exact long cycle selected is not reproducible, the short-cycle
state, the collapsed state and the sign of the effect are what a
resolution test can confirm.  Exit 0 if all tags agree.
"""
import sys, os, re, glob
import numpy as np

A, B = sys.argv[1], sys.argv[2]
tol = float(sys.argv[3]) if len(sys.argv) > 3 else 0.5
maxper = int(sys.argv[4]) if len(sys.argv) > 4 else 40
mtol = float(sys.argv[5]) if len(sys.argv) > 5 else 3.0
dtol = float(sys.argv[6]) if len(sys.argv) > 6 else 2.0
ONSET = 1


def settled_tail(dt, tol, maxper):
    n = len(dt)
    best_p, best_n = 0, 0
    for p in range(1, maxper + 1):
        if n < 2 * p:
            break
        k = 0
        while k < n - p and abs(dt[n - 1 - k] - dt[n - 1 - k - p]) < tol:
            k += 1
        nint = k + p
        if nint < 2 * p:
            continue
        if nint > best_n + p:
            best_p, best_n = p, nint
    return best_p, best_n


def state(fn):
    d = np.loadtxt(fn, comments='#', ndmin=2)
    on = np.sort(d[:, ONSET])
    dt = np.diff(on)
    p, nint = settled_tail(dt, tol, maxper)
    if not p:
        return dict(per=0, T=np.nan, mem=None, t_settle=np.nan, ncyc=0, t_last=on[-1])
    nfull = (nint // p) * p
    return dict(per=p, T=dt[-nfull:].mean(), mem=np.sort(dt[-p:]),
                t_settle=on[len(on) - 1 - nint], ncyc=nint // p, t_last=on[-1])


def tags(d):
    return {re.sub(r'.*cat_(.*)\.dat$', r'\1', f): f for f in glob.glob(os.path.join(d, 'cat_*.dat'))}


ta, tb = tags(A), tags(B)
common = sorted(set(ta) & set(tb), key=lambda t: 0 if t == 'el' else float(t[2:]))
if 'el' not in common:
    sys.exit('both directories need cat_el.dat')
sa = {t: state(ta[t]) for t in common}
sb = {t: state(tb[t]) for t in common}
ok = True
print(f'{"tag":>7} {"A: p":>5} {"T":>7} {"dT%":>6} {"ncyc":>4} | {"B: p":>5} {"T":>7} {"dT%":>6} {"ncyc":>4} | verdict')
for t in common:
    a, b = sa[t], sb[t]
    dTa = 100 * (a['T'] / sa['el']['T'] - 1) if t != 'el' else 0.0
    dTb = 100 * (b['T'] / sb['el']['T'] - 1) if t != 'el' else 0.0
    why = []
    if (a['per'] == 0) != (b['per'] == 0):
        why.append('one aperiodic')
    elif a['per'] and a['per'] != b['per']:
        why.append(f'period {a["per"]} vs {b["per"]}')
    if a['mem'] is not None and b['mem'] is not None and a['per'] == b['per']:
        dm = np.abs(a['mem'] - b['mem']).max()
        if dm > mtol:
            why.append(f'members differ by {dm:.1f} yr')
    if t != 'el' and np.isfinite(dTa) and np.isfinite(dTb):
        if abs(dTa - dTb) > dtol:
            why.append(f'dT differs by {abs(dTa - dTb):.1f} points')
        elif np.sign(dTa) != np.sign(dTb) and max(abs(dTa), abs(dTb)) > 1.0:
            why.append('dT sign differs')
    if a['t_last'] < 0.8 * b['t_last'] or b['t_last'] < 0.8 * a['t_last']:
        why.append(f'run lengths differ ({a["t_last"]:.0f} vs {b["t_last"]:.0f} yr)')
    verdict = 'agree' if not why else 'DIFFER: ' + '; '.join(why)
    ok &= not why
    f = lambda x: f'{x:7.2f}' if np.isfinite(x) else '      -'
    print(f'{t:>7} {a["per"]:5d} {f(a["T"])} {f(dTa)[1:]} {a["ncyc"]:4d} | '
          f'{b["per"]:5d} {f(b["T"])} {f(dTb)[1:]} {b["ncyc"]:4d} | {verdict}')
    if a['mem'] is not None or b['mem'] is not None:
        ma = ' '.join(f'{x:.1f}' for x in a['mem']) if a['mem'] is not None else 'aperiodic'
        mb = ' '.join(f'{x:.1f}' for x in b['mem']) if b['mem'] is not None else 'aperiodic'
        print(f'        A: {ma}\n        B: {mb}')
print('coarse states', 'AGREE' if ok else 'DIFFER', f'({A} vs {B})')
sys.exit(0 if ok else 1)
