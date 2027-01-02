#!/bin/bash
# usage: run.sh threads tend case ... (one after the other)
cd /home/twb/progs/src/interact/fd_checks/ev2_30n_ens; export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1; T=$2; shift 2
for k in "$@"; do f=0.50; case $k in *_cfl*) f=${k##*_cfl};; esac; ( cd $k/fd; nice -n 5 ../../rsf_solve.ens -geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -rsf_sigma_file ../rsf_sigma.in -rsf_vpl_file ../rsf_vpl.in -rsf_stations ../stations.in -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 \
 -shear_modulus 3.2038e10 -s_wave_speed 3464 -rtol 1e-6 -stop_time_yr $T -track_events 1 -vel_event 1e-3 -dt_monitor_yr 50 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 -calc_sigma_dot 1 -fd_mode 1 -fd_cfl $f -fd_stations $(cat ../stations.idx) > run.log 2>&1 )
echo "$k: $(awk -v t=$(cat $k/t0) '/phase [0-9]*: t/{match($0,/: t [0-9.]+/); a=substr($0,RSTART+4,RLENGTH-4); match($0,/peak slip rate [0-9.]+/); v=substr($0,RSTART+15,RLENGTH-15); match($0,/mean slip [0-9.]+/); printf "%.2f yr, mean slip %s m, %s m/s; ",t+a,substr($0,RSTART+10,RLENGTH-10),v}' $k/fd/run.log) $(hostname) $(date +%H:%M)" >> log; done
