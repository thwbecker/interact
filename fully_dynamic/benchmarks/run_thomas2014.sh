#!/bin/sh
# The standard rate-and-state case of Thomas, Lapusta, Noda and Avouac (2014, JGR 119, 1986-2004;
# after Kaneko et al., 2010): a 240 km antiplane (mode III) fault in a whole space, two velocity
# weakening segments of 72.5 km (a - b = -0.005) between velocity-strengthening ends of 40 km
# (a - b = 0.020) and a 15 km velocity-strengthening patch in the middle, sigma 50 MPa, L 8 mm,
# loading at 50 mm/yr from beyond the ends, run QD and with dynamic phases (FD) to compare event
# slip, stress drop, rupture speed and peak slip rate (their Figures 2 to 4).
#
# Differences from their set-up: they replicate the fault periodically (spectral boundary integral
# method) and load it from the sides; here the fault is finite in a whole space with back-slip
# loading at Vpl (equivalent to steady slip beyond the ends). Their Table 1 gives the ends as 40 km
# of velocity strengthening each (95 km in all with the 15 km patch), the text 80 km; the table
# is used. The middle patch: a - b = 0.004 as in their Figures 2 and 5 (0.002 in Figure 1c and Table
# 1); set with the fourth argument. Initial shear stress as theirs (26.1 MPa at the ends, 28.2 MPa
# in the middle patch, 28.5 and 28.8 MPa in the left and right weakening segments); initial slip
# rate Vpl (not stated in the paper).
#
# usage: fully_dynamic/benchmarks/run_thomas2014.sh [dx_m] [tend_yr] [parts] [ab_mid] [mpi] [extra]
#   dx 50 (they used 29 m; the quasi-static cohesive zone is about 280 m), tend 1500, parts "q f",
#   ab_mid 0.004, mpi "" (e.g. "mpirun -np 16" for the FD run), extra rsf_solve options.
# Output: fd_checks/thomas2014/thomas2014_dx<dx>/qd, /fd (rsf_series.bin, events, phases); then
#   python3 fully_dynamic/benchmarks/plot_thomas2014.py fd_checks/thomas2014/thomas2014_dx<dx>
dx=${1-50}
tend=${2-1500}
parts=${3-q f}
abmid=${4-0.004}
mpi=${5-}
extra=${6-}
bin=`pwd`/bin/rsf_solve
[ -x $bin ] || { echo "run from the repository root (bin/rsf_solve not found)"; exit 1; }
out=fd_checks/thomas2014/thomas2014_dx$dx
mkdir -p $out
cd $out
python3 - $dx $abmid << 'PY'
import sys
dx, abmid = float(sys.argv[1]), float(sys.argv[2])
W = 240e3
n = int(round(W/dx))
a = 0.010
vpl = 0.05/3.15576e7
with open("geom.in", "w") as g, open("rsf_ab.in", "w") as r, open("rsf_ic.in", "w") as ic:
    for i in range(n):
        x = (i + 0.5)*dx                         # along strike, km 0 .. 240
        if x < 40e3 or x > 200e3:
            b, tau = a - 0.020, 26.1e6           # velocity-strengthening ends
        elif 112.5e3 <= x <= 127.5e3:
            b, tau = a - abmid, 28.2e6           # middle patch
        elif x < 112.5e3:
            b, tau = 0.015, 28.5e6               # left weakening segment
        else:
            b, tau = 0.015, 28.8e6               # right weakening segment
        # a vertical antiplane segment (dip -90 as the BP1 set-up), at depth x + 10 km in a whole space
        g.write(f"0.000000e+00 {-(x + 10e3):.6e} 0 0 -90 {dx/2:.6e} 0 0\n")
        r.write(f"{a:.6f} {b:.6f}\n")
        ic.write(f"{tau:.8e} {vpl:.6e}\n")
names = ["x060", "x090", "x120", "x150", "x180"]
idx = [int(round(xx*1e3/dx - 0.5)) for xx in (60, 90, 120, 150, 180)]
open("stations.in", "w").write("".join(f"{nm} {i}\n" for nm, i in zip(names, idx)))
open("stations.idx", "w").write(",".join(str(i) for i in idx) + "\n")
print(f"Thomas et al. (2014) standard rate and state: {n} elements of {dx:g} m, middle a - b {abmid:g}")
PY
st=`cat stations.idx`
common="-geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -rsf_stations ../stations.in \
  -full_space 1 -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 -vpl 1.584e-9 -shear_modulus 3.0e10 \
  -s_wave_speed 3300 -rtol 1e-6 -stop_time_yr $tend -track_events 1 -vel_event 1e-3 -dt_monitor_yr 10 \
  -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 $extra"
for p in $parts; do
  case $p in
    q) mkdir -p qd; ( cd qd && $bin $common > run.log 2>&1 ); echo "qd: rc $?" ;;
    f) mkdir -p fd; ( cd fd && $mpi $bin $common -fd_mode 1 -fd_stations $st > run.log 2>&1 ); echo "fd: rc $?" ;;
  esac
done
for p in qd fd; do
  [ -f $p/rsf_events.dat ] || continue
  echo "$p events (onset yr, merged within 0.1 yr):"
  awk '$3==1 { if(n == 0 || $2 - last > 0.1) {printf "%.2f ", $2; n++} last = $2 } END {print ""}' $p/rsf_events.dat
  grep 'rsf_fd: phase' $p/run.log 2>/dev/null | sed 's/^/  /' | cut -c1-170
done
