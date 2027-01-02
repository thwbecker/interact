#!/bin/bash
# BP3 60 degrees thrust, 100 m, default step 0.52, initial shear stress of all cells times 1 + eps: how much does event 2 move by itself? usage: pert60.sh threads eps ...
cd /home/twb/progs/src/interact/fd_checks/bp3_60; export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1; shift; S=../bp3_v3/fd_checks/bp3/bp3_thrust_60_dz100_all
for e in "$@"; do o=pert/eps$e; mkdir -p $o/fd; cp $S/{geom.in,rsf_ab.in,rsf_vpl.in,stations.in,stations.idx} $o/; awk -v e=$e '{printf "%.12e %s\n",$1*(1+e),$2}' $S/rsf_ic.in > $o/rsf_ic.in; ( cd $o/fd
nice -n 6 ../../../bin/rsf_solve -geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -rsf_vpl_file ../rsf_vpl.in -rsf_stations ../stations.in -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 -shear_modulus 3.2038e10 -s_wave_speed 3464 -rtol 1e-6 \
 -stop_time_yr 530 -track_events 1 -vel_event 1e-3 -dt_monitor_yr 50 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 -calc_sigma_dot 1 -fd_mode 1 -fd_stations $(cat ../stations.idx) > run.log 2>&1 )
echo "eps $e: $(grep 'phase [0-9]*: t' $o/fd/run.log | sed -E 's/.*: t ([0-9.]+) yr.*mean slip ([0-9.]+).*/\1 \2;/' | tr '\n' ' ')" >> pert.log; done
