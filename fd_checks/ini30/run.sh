#!/bin/bash
# BP3 30 degrees, 50 m, from the start, initial shear stress of all cells times 1 + eps, as the sem2dpack runs run_C_30[n]_s0.3_e*. usage: run.sh threads sense(thrust|normal) tend cfl eps ...
cd /home/twb/progs/src/interact/fd_checks/ini30; export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1; w=$2; T=$3; f=$4; shift 4
[ $w = thrust ] && S=../ens_bp3/dz50_cfl0.52 || S=../bp3_v4/fd_checks/bp3/bp3_normal_30_dz50_long
for e in "$@"; do o=${w}_cfl${f}_eps$e; mkdir -p $o/fd; cp $S/{geom.in,rsf_ab.in,rsf_vpl.in,stations.in,stations.idx} $o/; awk -v e=$e '{printf "%.12e %s\n",$1*(1+e),$2}' $S/rsf_ic.in > $o/rsf_ic.in; ( cd $o/fd
nice -n 6 ../../rsf_solve.ens -geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -rsf_vpl_file ../rsf_vpl.in -rsf_stations ../stations.in -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 -shear_modulus 3.2038e10 -s_wave_speed 3464 -rtol 1e-6 \
 -stop_time_yr $T -track_events 1 -vel_event 1e-3 -dt_monitor_yr 50 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 -calc_sigma_dot 1 -fd_mode 1 -fd_cfl $f -fd_stations $(cat ../stations.idx) > run.log 2>&1 )
echo "$o: $(grep 'phase [0-9]*: t' $o/fd/run.log | sed -E 's/.*: t ([0-9.]+) yr.*mean slip (-?[0-9.]+).*/\1 \2;/' | tr '\n' ' ') $(hostname) $(date +%H:%M)" >> log; done
