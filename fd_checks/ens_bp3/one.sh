#!/bin/bash
# one long BP3 30 degree thrust cycle run (FD) with step ratio cfl. usage: one.sh threads dz cfl tend [extra tag]
cd /home/twb/progs/src/interact/fd_checks/ens_bp3; export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1; dz=$2; f=$3; T=$4; o=dz${dz}_cfl$f; mkdir -p $o/fd
cp ../bp3_v4/fd_checks/bp3/bp3_thrust_30_dz${dz}_long/{geom.in,rsf_ab.in,rsf_ic.in,rsf_vpl.in,stations.in,stations.idx} $o/; cd $o/fd
nice -n 5 ../../../build_floor/bin/rsf_solve -geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -rsf_vpl_file ../rsf_vpl.in -rsf_stations ../stations.in -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 -shear_modulus 3.2038e10 -s_wave_speed 3464 -rtol 1e-6 \
 -stop_time_yr $T -track_events 1 -vel_event 1e-3 -dt_monitor_yr 50 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 -calc_sigma_dot 1 -fd_mode 1 -fd_cfl $f -fd_stations $(cat ../stations.idx) > run.log 2>&1
echo "dz $dz cfl $f: $(grep 'phase [0-9]*: t' run.log | sed -E 's/.*: t ([0-9.]+) yr.*mean slip ([0-9.]+).*/\1 \2;/' | tr '\n' ' ') $(date '+%F %H:%M')" >> ../../log
