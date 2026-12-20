#!/bin/sh
# SEAS BP3 (Erickson et al., BSSA 2023; problem description SEAS_BP3 of the SEAS platform,
# strike.scec.org/cvws/seas): a planar fault dipping at psi from the free surface, plane strain,
# rate and state (aging law) down to a down-dip distance Wf = 40 km, creeping at Vp below (here the
# equivalent back-slip loading -vpl of the fault 0 .. Wf, exact for a fault that reaches the
# surface), initial effective normal stress 50 MPa that then changes with slip (-calc_sigma_dot 1, as
# BP3 specifies: its eq. 15 includes the normal stress change; a version of this script of
# 2026-12-08 held it constant by mistake). Add "-calc_sigma_dot 0" as extra and a tag (e.g.
# constsig) for a constant normal stress variant. QD (BP3-QD, radiation damping) and with dynamic
# phases (BP3-FD) with all-cell series (rsf_series.bin, for moments), into
# fd_checks/bp3/bp3_<sense>_<dip>_dz<dz>[_<tag>]/qd and /fd (fd_checks/ holds all FD check runs).
#
# usage: fully_dynamic/benchmarks/run_bp3.sh [dip_deg] [thrust|normal] [dz_m] [tend_yr] [parts] [extra] [tag]
#   dip 30, 60 or 90 (default 60); sense thrust (default) or normal; dz 100 (the benchmark suggests
#   25 m; the dynamic phases cost more with smaller dz); tend 1500 (the benchmark's); parts "q f"
#   (QD, FD; default both); extra: further rsf_solve options for both runs (e.g. "-calc_sigma_dot 0");
#   tag: appended to the output directory name (e.g. constsig, to keep such runs apart).
# Then: python3 fully_dynamic/benchmarks/bp3_summary.py fd_checks/bp3/bp3_<sense>_<dip>_dz<dz> (events against
# Erickson et al. 2023) and bp3_to_seas.py (SEAS on-fault station files).
# Run from the repository root after make bin/rsf_solve. Sign convention as the Cascadia sections:
# the fault dips towards +x, positive shear stress and loading give thrust motion; normal faulting
# uses negative ones (signed slip, rsf_solve). The 12 on-fault stations of the benchmark (0 to 35 km
# down dip) are written as rsf_solve stations (QD) and fd_stations (FD phases).
dip=${1-60}
sense=${2-thrust}
dz=${3-100}
tend=${4-1500}
parts=${5-q f}
extra=${6-}
tag=${7-}
bin=`pwd`/bin/rsf_solve
[ -x $bin ] || { echo "run from the repository root (bin/rsf_solve not found)"; exit 1; }
case $sense in
  thrust) sgn=1 ;;
  normal) sgn=-1 ;;
  *) echo "sense must be thrust or normal"; exit 1 ;;
esac
out=fd_checks/bp3/bp3_${sense}_${dip}_dz$dz${tag:+_$tag}
mkdir -p $out
cd $out
python3 - $dip $sgn $dz << 'PY'
import sys, numpy as np
dip, sgn, dz = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
Wf, H, h = 40e3, 15e3, 3e3
a0, amax, b = 0.010, 0.025, 0.015
sig, f0, V0, Vi, L = 50e6, 0.6, 1e-6, 1e-9, 0.008
rho, cs = 2670.0, 3464.0
mu = rho*cs*cs
eta = mu/(2.0*cs)
n = int(round(Wf/dz))
psi = np.radians(dip)
s = np.array([np.cos(psi), -np.sin(psi)])            # down dip, towards +x
strike = float((90.0 - np.degrees(np.arctan2(s[1], s[0]))) % 360.0)
# BP3-QD eq. (24): the steady-state stress at Vinit with amax, plus eta Vinit
tau0 = sig*amax*np.arcsinh(Vi/(2.0*V0)*np.exp((f0 + b*np.log(V0/Vi))/amax)) + eta*Vi
with open("geom.in", "w") as g, open("rsf_ab.in", "w") as r, open("rsf_ic.in", "w") as ic, open("rsf_vpl.in", "w") as vp:
    for i in range(n):
        xd = (i + 0.5)*dz
        a = a0 if xd < H else (a0 + (amax - a0)*(xd - H)/h if xd < H + h else amax)
        c = [float(xd*s[0]), float(xd*s[1])]
        g.write(f"{c[0]!r} {c[1]!r} 0 {strike!r} 90 {dz/2!r} 0 0\n")   # full precision: see seas_bp_tests/bp3/README_bp3.md (collinear centres)
        r.write(f"{a:.6f} {b:.6f}\n")
        ic.write(f"{sgn*tau0:.8e} {sgn*Vi:.6e}\n")
        vp.write(f"{sgn*Vi:.6e}\n")
names = ["dp000", "dp025", "dp050", "dp075", "dp100", "dp125", "dp150", "dp175", "dp200", "dp250", "dp300", "dp350"]
xds = [0, 2.5e3, 5e3, 7.5e3, 10e3, 12.5e3, 15e3, 17.5e3, 20e3, 25e3, 30e3, 35e3]
idx = [min(n - 1, int(x/dz)) for x in xds]               # the element containing the station (dp000: the top one)
open("stations.in", "w").write("".join(f"{nm} {i}\n" for nm, i in zip(names, idx)))
open("stations.idx", "w").write(",".join(str(i) for i in idx) + "\n")
print(f"BP3 dip {dip:g}, {'thrust' if sgn > 0 else 'normal'}, {n} elements of {dz:g} m, tau0 {sgn*tau0/1e6:.4f} MPa")
PY
st=`cat stations.idx`
case "$extra" in
  *-calc_sigma_dot*) sig="" ;;
  *) sig="-calc_sigma_dot 1" ;;
esac
common="-geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -rsf_vpl_file ../rsf_vpl.in \
  -rsf_stations ../stations.in -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 -shear_modulus 3.2038e10 \
  -s_wave_speed 3464 -rtol 1e-6 -stop_time_yr $tend -track_events 1 -vel_event 1e-3 \
  -dt_monitor_yr 50 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 $sig $extra"
for p in $parts; do
  case $p in
    q) mkdir -p qd; ( cd qd && $bin $common > run.log 2>&1 ); echo "qd: rc $?" ;;
    f) mkdir -p fd; ( cd fd && $bin $common -fd_mode 1 -fd_stations $st > run.log 2>&1 ); echo "fd: rc $?" ;;
  esac
done
for p in qd fd; do
  [ -f $p/rsf_events.dat ] || continue
  echo "$p events (onset yr; crossings of the threshold within 0.1 yr of the previous one merged):"
  awk '$3==1 { if(n == 0 || $2 - last > 0.1) {printf "%.3f ", $2; n++} last = $2 } END {print ""}' $p/rsf_events.dat
  grep 'rsf_fd: phase' $p/run.log 2>/dev/null | sed 's/^/  /' | cut -c1-170
done
