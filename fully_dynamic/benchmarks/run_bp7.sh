#!/bin/bash
# SEAS BP7-QD-A and BP7-FD-A (description of May 24, 2023; papers/): a plane of 800 m by 800 m with rate and state friction (aging law) in a
# 3-D whole space, velocity weakening within 200 m of its centre, creeping at 1e-9 m/s outside; 10 yr. The events in 3-D cycles.
#
# usage, repository root: fully_dynamic/benchmarks/run_bp7.sh qd|fd [cell_m] [ranks] [years] [outdir] [binary] [rsf_solve options]
#   defaults 10 m, 16 ranks, 10 yr, fd_checks/bp7, bin/rsf_solve. The runs differ by -fd_mode 1 alone.
# Then: python3 fully_dynamic/benchmarks/cmp_bp7.py run_directory ... (events against the series uploaded to strike.scec.org/cvws/seas)
#
# Different from the benchmark: (1) slip has one component (along strike), the benchmark two; (2) the stress perturbation of the first event (1.75 MPa within
# 150 m of (-50 m, -50 m)) is there at once, the benchmark raises it within the first second. (2) can matter for event 1 only.
mode=$1
dx=${2-10}
np=${3-16}
years=${4-10}
out=${5-fd_checks/bp7}
bin=${6-bin/rsf_solve}
shift 6 2> /dev/null || shift $#
root=`pwd`
case "$mode" in
  qd) flag="" ;;
  fd) flag="-fd_mode 1" ;;
  *) echo "usage: $0 qd|fd [cell_m] [ranks] [years] [outdir] [binary] [options]" 1>&2; exit 1 ;;
esac
case $bin in
  /*) ;;
  *) bin=$root/$bin ;;
esac
[ -x $bin ] || { echo "$0: no program $bin" 1>&2; exit 1; }
g=$out/in_$dx
run=$out/${mode}_$dx
[ -e $run ] && { echo "$0: $run exists, move it first" 1>&2; exit 1; }
mkdir -p $g $run
python3 - $g $dx << 'PY'
import sys
import numpy as np
from scipy.optimize import brentq
out, dx = sys.argv[1], float(sys.argv[2])
W, Rvw, a0, amax, b, sig, V0, Vi, f0 = 800.0, 200.0, 0.004, 0.016, 0.010, 25e6, 1e-6, 1e-9, 0.6
mu, cs = 2670.0*3464.0**2, 3464.0
eta = mu/(2.0*cs)
n = int(round(W/dx))
psi = f0 + b*np.log(V0/Vi)                                  # steady state at Vi
with open(out + "/geom.in", "w") as g, open(out + "/rsf_ab.in", "w") as r, open(out + "/rsf_ic.in", "w") as ic:
    for j in range(n):                                      # x3, down
        for i in range(n):                                  # x2, along strike
            x2, x3 = (i + 0.5)*dx - 0.5*W, (j + 0.5)*dx - 0.5*W
            a = a0 if np.hypot(x2, x3) <= Rvw else amax
            q = np.hypot(x2 + 50.0, x3 + 50.0)
            dt = 1.75e6*np.exp(q*q/(q*q - 150.0**2)) if q < 150.0 else 0.0
            F = lambda v: a*sig*np.arcsinh(v/(2.0*V0)*np.exp(psi/a))
            t0 = F(Vi) + dt                                 # traction before radiation damping, less eta Vi
            v = Vi if dt == 0.0 else np.exp(brentq(lambda lv: F(np.exp(lv)) + eta*(np.exp(lv) - Vi) - t0, np.log(1e-12), np.log(10.0), xtol=1e-14))
            g.write(f"{x2:.10g} 0 {-1000.0 - x3:.10g} 90 90 {0.5*dx:.10g} {0.5*dx:.10g} 0\n")
            r.write(f"{a:.6f} {b:.6f}\n")
            ic.write(f"{F(v):.12e} {v:.12e}\n")
print(f"BP7: {n} x {n} cells of {dx:g} m")
PY
c=`python3 -c "n=round(800/$dx); print(n*(n//2) + n//2)"`
q=`python3 -c "n=round(800/$dx); k=round(100/$dx); print(n*(n//2 + k) + n//2 + k)"`
cd $run
cmd="mpirun -np $np $bin -geom_file ../in_$dx/geom.in -rsf_file ../in_$dx/rsf_ab.in -rsf_ic_file ../in_$dx/rsf_ic.in -dc 0.53e-3 -sigma_init 25e6 -v0 1e-6 -f0 0.6 \
 -vpl 1e-9 -shear_modulus 3.2038e10 -s_wave_speed 3464 -full_space 1 -state_law 1 -rtol 1e-6 -track_events 1 -vel_event 1e-3 -stop_time_yr $years \
 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 0.02 $flag $*"
[ $mode = fd ] && cmd="$cmd -fd_stations $c,$q"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
echo "$cmd" > run.log
s0=`date +%s`
nice -n 5 $cmd >> run.log 2>&1
rc=$?
echo "$mode $dx m: rc $rc, wall $(( `date +%s` - s0 )) s, $np ranks, `hostname`, `md5sum < $bin | cut -c1-8`, `date '+%F %H:%M'`" >> ../summary.txt
exit $rc
