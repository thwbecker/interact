#!/bin/bash
# half plane, 40 km deep, dips 0, 10, 25, 60 and 180 + 25 degrees, 40 m, defaults (-fd_tol 1e-3, -fd_hp_keep 1); romanet2021_deep.py
cd /home/twb/progs/src/interact; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; D=fd_checks/romanet2021
while pgrep -f 'romanet2021/sweep2.s[h]' > /dev/null; do sleep 10; done
for dip in 0 10 25 60 205; do o=$D/A300_deep_dip$dip; python3 fully_dynamic/benchmarks/romanet2021_deep.py $D/A300_dx40_t4 $dip 40 $o; ( cd $o/fd; mpirun -np 8 $OLDPWD/fd_checks/romanet2021/rsf_solve.dense -geom_file ../geom.in -rsf_file ../rsf_ab.in \
  -rsf_ic_file ../rsf_ic.in -calc_sigma_dot 1 -dc 0.01 -sigma_init 100e6 -v0 1e-9 -f0 0.6 -vpl 0 -shear_modulus 4.0e10 -s_wave_speed 3464 -rtol 1e-6 -stop_time_yr 3.9e-7 -track_events 1 -vel_event 1e-3 \
  -fd_mode 1 -fd_stations `cat ../stations.idx` > run.log 2>&1 ); echo "deep dip $dip: $(grep 'rsf_fd: phase' $o/fd/run.log | cut -c1-150)"; done
