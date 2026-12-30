#!/bin/bash
# run1.sh dir stop_yr rsf_solve_binary ranks threads [further options]: one run in a directory made by gen_antiplane.py
d=$1; stop=$2; bin=$3; np=$4; nt=$5; shift 5
cd $d || exit 1
t=$(sed 's/.*t_est_yr //; s/ .*//' params.txt)
export OMP_NUM_THREADS=$nt
/usr/bin/time -f "wall %e s" mpirun -np $np $bin $(cat run.opts) -stop_time_yr $stop -rtol 1e-5 -ts_rk_type 3bs \
  -dt_monitor_yr $(python3 -c "print($t/20)") -rdx_monitor 0.1 -rsf_catalog -vel_event 0.1 -rsf_stations stations.in \
  -rsf_station_dt_yr $(python3 -c "print($t/500)") -rsf_station_vdense 1e-3 -rsf_checkpoint_wall 600 "$@" > rsf_solve.log 2>&1
