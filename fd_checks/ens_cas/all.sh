#!/bin/bash
# Cascadia sections at 500 m over the step ratio -fd_cfl: are recurrence, slip and FD/QD ratio of the settled cycle robust? usage: all.sh (on theo3; 4 runs of 11 ranks at a time)
cd /home/twb/progs/src/interact; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
R(){ s=$1; m=$2; f=$3; T=$4; o="-fd_cfl $f"; [ $m = sigma ] && o="$o -calc_sigma_dot 1"; d=fd_checks/ens_cas/${s}_${m}_500_cfl$f
nice -n 5 fd_checks/cascadia/.run_2d_v3.sh "m" 500 11 "mpirun -bind-to none" $T fd_checks/cascadia/inputs/$s $d "$o -rsf_series_file rsf_series.bin -rsf_series_dt_yr 2" auto > $d.log 2>&1
echo "$s $m cfl $f: $(grep 'phase [0-9]*: t' $d/summary.txt | sed -E 's/.*: t ([0-9.]+) yr.*mean slip ([0-9.]+).*/\1 \2;/' | tr '\n' ' ') $(date '+%F %H:%M')" >> fd_checks/ens_cas/log; }
export -f R
for f in 0.5 0.46 0.48 0.52 0.54 0.44 0.49 0.51; do echo PD13 sigma $f 8000; done > fd_checks/ens_cas/jobs
for f in 0.48 0.52 0.46 0.54; do echo PD13 nosigma $f 8000; done >> fd_checks/ens_cas/jobs
for f in 0.48 0.52 0.46 0.54; do echo PD07 sigma $f 5000; echo PD06 sigma $f 5000; done >> fd_checks/ens_cas/jobs
xargs -P 4 -L 1 bash -c 'R "$0" "$1" "$2" "$3"' < fd_checks/ens_cas/jobs
echo all done >> fd_checks/ens_cas/log
