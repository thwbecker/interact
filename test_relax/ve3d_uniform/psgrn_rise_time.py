#!/usr/bin/env python3
"""
psgrn_rise_time.py: the effective source duration of a PSGRN 2020 run.

PSGRN computes its time series by FFT over nfg frequencies.  When the
spectrum has not decayed below its tolerance by the largest allowed
frequency count nfmax (psgprocess.f), it multiplies the spectrum by a
low-pass wavelet, a normalized square half-sine of duration
tau = 4 dtg with dtg = nt dt / nfg and dt = twindow/(nt - 1)
(psgspec.f, swavelet.f).  The Green's functions are then the response
to a smooth slip history of that duration instead of a step.  For a
uniform Maxwell half-space the surface response rate jumps at t = 0,
its spectrum decays slowly, and the low-pass is active.

This script reads nfg from the PSGRN log ("N frequencies will be
used"), recomputes nfmax from nt, twindow and the shortest relaxation
time as psgprocess.f does, and prints tau in years if nfg = nfmax
(low-pass assumed active; PSGRN does not print the flag) and 0
otherwise.  The case nfg = nfmax with a converged spectrum would be
misread as active; the comparison misfit shows it if that happens.

usage: psgrn_rise_time.py psgrn_log nt twindow_yr taumin_yr
"""
import sys
import re

log, nt, twin, taumin = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
nfg = sorted(set(int(m.group(1)) for m in
                 re.finditer(r"^\s*(\d+) frequencies will be used", open(log).read(), re.M)))
if not nfg:
    sys.exit(f"psgrn_rise_time: no frequency count in {log}")
if len(nfg) > 1:
    print(f"psgrn_rise_time: WARNING: frequency count differs between source depths {nfg}; "
          "using the largest", file=sys.stderr)
nfg = nfg[-1]
nfmin, nfmax2min = 128, 8                 # psgalloc.f
nfmax = nfmin
while True:                               # psgprocess.f, label 150
    nfmax *= 2
    if not ((2*nfmax - 1)*0.1*taumin < twin and nfmax < max(nfmax2min*nfmin, nt//2)):
        break
dt = twin/(nt - 1) if nt > 1 else twin
dtg = nt*dt/nfg
tau = 4.0*dtg if nfg >= nfmax else 0.0
print(f"{tau:.10g}")
print(f"psgrn_rise_time: nfg {nfg}, nfmax {nfmax}, dtg {dtg:.6g} yr, "
      f"low-pass {'assumed active' if tau > 0 else 'inactive'}, source duration {tau:.6g} yr",
      file=sys.stderr)
