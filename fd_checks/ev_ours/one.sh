#!/bin/bash
# usage: one.sh case_ds threads ranks [tag options of rsf_solve ...]
cd /home/twb/progs/src/interact/fd_checks/ev_ours; d=run_$1_t$2_r$3${4:+_$4}; mkdir -p $d; cd $d; export OMP_NUM_THREADS=$2 OPENBLAS_NUM_THREADS=1; I=../in_$1; M=; [ $3 -gt 1 ] && M="/home/twb/progs/src/petsc/build/bin/mpirun -np $3"
/usr/bin/time -v nice -n 6 $M ../../perf60/bin/rsf_solve -geom_file $I/geom.in -rsf_file $I/rsf_ab.in -rsf_ic_file $I/rsf_ic.in -rsf_sigma_file $I/rsf_sigma.in -rsf_vpl_file $I/rsf_vpl.in -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 -shear_modulus 3.2038e10 -s_wave_speed 3464 -rtol 1e-6 -stop_time_yr 1.01 -track_events 1 -vel_event 1e-3 -dt_monitor_yr 50 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 0.1 -calc_sigma_dot 1 -fd_mode 1 ${@:5} > run.log 2> time.log
echo "$d rc $? $(hostname) load $(cut -d' ' -f1 /proc/loadavg) wall $(grep Elapsed time.log | awk '{print $NF}') $(date '+%F %H:%M')" >> ../log
