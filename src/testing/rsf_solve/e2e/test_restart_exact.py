#!/usr/bin/env python3
"""rsf_solve: a stopped and restarted run must give the same output, byte by byte, as one without the stop (rsf_checkpoint.c).

Each case is run once without stop or checkpoints, and once up to a stop time with checkpoints every few steps. That second run is
continued (a) from its last checkpoint and (b) from the one before (<file>.prev), as after a crash: then the output files hold rows
later than the checkpoint, which the restart has to remove. All output files are compared, without comment lines.

The H-matrix case is left out on several ranks: there hmmvp does not give the same result twice, also without a stop.

usage: test_restart_exact.py path/to/rsf_solve [MPI launch command, e.g. "mpirun -np 3"] [-k part of a case name]"""
import glob
import os
import shutil
import subprocess
import sys
import numpy as np

YR = 3.15576e7
args = sys.argv[1:]
only = ''
if '-k' in args:
    i = args.index('-k')
    only = args[i+1]
    del args[i:i+2]
exe = os.path.abspath(args[0])
mpi = args[1].split() if len(args) > 1 else []
top = 'fd_checks/tests/restart_exact'
os.makedirs(top, exist_ok=True)
os.chdir(top)
nbad = 0


def fault(name, n, dx, dip, top_depth, sig, dc=0.016):
    """input files of a planar 2-D fault, velocity weakening in the middle; returns the options that read them"""
    f0, v0, vpl, b = 0.6, 1e-6, 1e-9, 0.015
    s = (np.arange(n) + 0.5)*dx
    xi = s - s.mean()
    half = 0.27*n*dx
    a = np.where(abs(xi) < half, 0.010, 0.020)
    v = vpl*np.where(abs(xi) < half/4, 1.5, 1.0)
    psi = f0 + b*np.log(v0/vpl)
    tau = a*sig*np.arcsinh(v/(2*v0)*np.exp(psi/a))
    with open(name + '.geom', 'w') as f:
        for q in s:
            if dip == 90:
                f.write('%.6e 0 0 90 90 %.6e 0 0\n' % (q - s.mean(), dx/2))
            else:
                c, d = np.cos(np.radians(dip)), np.sin(np.radians(dip))
                f.write('%.6e %.6e 0 %g 90 %.6e 0 0\n' % (-q*c, -top_depth - q*d, 90 - dip, dx/2))
    np.savetxt(name + '.ab', np.c_[a, np.full(n, b)], fmt='%.6f')
    np.savetxt(name + '.ic', np.c_[tau, v], fmt='%.8e')
    with open(name + '.stations', 'w') as f:
        f.write('mid %d\nlow %d\n' % (n//2, n - 3))
    return ('-geom_file ../%s.geom -rsf_file ../%s.ab -rsf_ic_file ../%s.ic -rsf_stations ../%s.stations -dc %g -sigma_init %g '
            '-v0 1e-6 -f0 0.6 -vpl 1e-9 -shear_modulus 3.24e10 -s_wave_speed 3464 -vel_event 1e-3 -track_events 1 -dt_monitor_yr 5 '
            '-rsf_catalog 1 -slip_budget 1 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1' % (name, name, name, name, dc, sig)).split()


def run(d, opt, new=True):
    if new:
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
    q = subprocess.run(mpi + [exe] + opt, cwd=d, capture_output=True, text=True)
    with open(d + '/run.log', 'a') as f:
        f.write(q.stdout + q.stderr)
    return q.returncode


def content(f):
    """file content without comment lines"""
    b = open(f, 'rb').read()
    if f.endswith('.bin'):
        return b
    return b'\n'.join(x for x in b.split(b'\n') if not x.startswith(b'#'))


def largest_difference(a, b):
    """of the slip in the last record of the series"""
    h = np.fromfile(a + '/rsf_series.bin', np.int32, 3)
    n = h[1]
    s = [np.frombuffer(open(d + '/rsf_series.bin', 'rb').read()[-4*n*h[2]:], np.float32).reshape(h[2], n)[3] for d in (a, b)]
    return abs(s[0] - s[1]).max()


def compare(name, a, b):
    global nbad
    files = sorted(os.path.basename(f) for p in ('rsf_*.dat', 'rsf_series.bin', 'fd_phase_*', 'fltst_*') for f in glob.glob(a + '/' + p))
    diff = [f for f in files if (not os.path.exists(b + '/' + f)) or content(a + '/' + f) != content(b + '/' + f)]
    nbad += bool(diff)
    txt = '%d files identical' % len(files)
    if diff:
        txt = 'different: ' + ' '.join(diff)
        try:
            txt += ', slip at the end by %.1e m' % largest_difference(a, b)
        except (OSError, ValueError, IndexError):
            pass
    print('%-6s%-34s %s' % ('WRONG' if diff else 'ok', name, txt))


flat = fault('flat', 150, 200., 90, 0, 50e6)
dip = fault('dip', 120, 250., 30, 0, 50e6)
whole = '-full_space 1 -rtol 1e-6'.split()
half = '-full_space 0 -calc_sigma_dot 1 -sigma_floor 1e6 -rtol 1e-6 -slip_mode 1'.split()
#        name          options                                                       end   stops [yr]           steps between checkpoints
cases = [('qd_5dp',    flat + whole,                                                   120, (30., 60.), 150),
         ('qd_3bs',    flat + whole + '-ts_rk_type 3bs -rtol 1e-5'.split(),            120, (30., 60.), 150),
         ('qd_series1', flat + whole + '-rsf_series_mode 1'.split(),                   120, (60.,), 150),
         ('qd_hmatrix', flat + whole + '-use_hmatrix 4'.split(),                       120, (60.,), 150),
         ('qd_dip',    dip + half,                                                     120, (20., 45., 60., 75.), 150),
         ('fd',        flat + whole + '-fd_mode 1'.split(),                            90,  (20., 40., 50., 60., 75.), 40),
         ('fd_dip',    dip + half + '-fd_mode 1 -ts_rk_type 3bs -rtol 1e-5'.split(),   90,  (40.,), 40)]
for name, opt, tend, stops, every in cases:
    if (only not in name) or (mpi and name == 'qd_hmatrix'):
        continue
    ref = name + '_ref'
    rc = run(ref, opt + ['-stop_time_yr', str(tend)])
    nev = sum(1 for x in open(ref + '/rsf_events.dat') if x[0] != '#') if rc == 0 else 0
    print('      %s: %d threshold crossings' % (name, nev) if rc == 0 else 'WRONG %s: return code %d' % (name, rc))
    if rc or nev < 2:
        nbad += 1
        continue
    for ts in stops:
        for label, ck in (('last', 'rsf_checkpoint.bin'), ('crash', 'rsf_checkpoint.bin.prev')):
            d = '%s_%g_%s' % (name, ts, label)
            rc = run(d, opt + ['-stop_time_yr', str(ts), '-rsf_checkpoint', str(every)])
            rc = rc or run(d, opt + ['-stop_time_yr', str(tend), '-rsf_restart', ck], new=False)
            if rc:
                nbad += 1
                print('WRONG %s: return code %d' % (d, rc))
            else:
                compare(d, ref, d)
print('test_restart_exact: ' + ('PASS' if not nbad else 'FAIL (%d)' % nbad))
sys.exit(nbad > 0)
