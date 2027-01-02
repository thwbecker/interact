#!/bin/bash
# A plain Cascadia rsf_solve command, run once as QD and once with only -fd_mode 1 added
# (no other FD option), to check that the defaults give a working FD run. Run from the
# repository root. usage: plain_fd_test.sh section h_m years ranks
s=${1-PD13}; h=${2-500}; yrs=${3-1500}; np=${4-16}
R=`pwd`
out=$R/fd_checks/cascadia/plain_${s}_${h}m
mkdir -p $out/qd $out/fd
[ -s $out/geom/rsf_ab.in ] || python3 $R/fully_dynamic/subduction2d/coarsen_2d.py $R/test_twod/cascadia/${s}_nosigma $out/geom $h > $out/coarsen.txt
geom=`cd $out/geom && ls geom_*.in | head -1`
cmd="-geom_file ../geom/$geom -rsf_file ../geom/rsf_ab.in -rsf_dc_file ../geom/rsf_dc.in -rsf_sigma_file ../geom/rsf_sigma.in \
 -rsf_vpl_file ../geom/rsf_vpl.in -rsf_ic_file ../geom/rsf_ic.in -shear_modulus 3.0e10 -s_wave_speed 3464 \
 -vpl 1.2e-9 -calc_sigma_dot 1 -track_events 1 -vel_event 1e-3 -stop_time_yr $yrs -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1"
for r in qd fd; do
  o=""; [ $r = fd ] && o="-fd_mode 1"
  t0=`date +%s`
  ( cd $out/$r && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 mpirun -np $np $R/bin/rsf_solve $cmd $o > run.log 2>&1 )
  echo "$r: rc $?, wall $(( `date +%s` - t0 )) s" >> $out/summary.txt
done
