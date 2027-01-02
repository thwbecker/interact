#!/bin/bash
# event 2 from our own state 24 yr after event 1 with rtol 1e-8 instead of 1e-6: does the QD tolerance decide it? usage: tol.sh threads tend ensdir case cfl rtol
cd /home/twb/progs/src/interact/fd_checks/$3; export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1; o=${4}_rtol$6; mkdir -p $o/fd; cp $4/{geom.in,rsf_ab.in,rsf_vpl.in,stations.in,stations.idx,rsf_ic.in,rsf_sigma.in,t0} $o/; cd $o/fd
nice -n 6 ../../rsf_solve.ens -geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -rsf_sigma_file ../rsf_sigma.in -rsf_vpl_file ../rsf_vpl.in -rsf_stations ../stations.in -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 -shear_modulus 3.2038e10 -s_wave_speed 3464 -rtol $6 \
 -stop_time_yr $2 -track_events 1 -vel_event 1e-3 -dt_monitor_yr 50 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 -calc_sigma_dot 1 -fd_mode 1 -fd_cfl $5 -fd_stations $(cat ../stations.idx) > run.log 2>&1
