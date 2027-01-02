#!/bin/bash
# BP3 30 degrees 200 m: the states near 230 yr (between events 1 and 2) of the runs with Cagniard-de Hoop, DWN q 8 and DWN q 16 tables, continued with the Cagniard-de Hoop tables: do events 2, 3 follow the state? usage: restart.sh threads
cd /home/twb/progs/src/interact/fd_checks/dwn_vs_cdh; export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1
for v in cdh dwn_q8 dwn_q16 dwn; do python3 - $v <<'P'
import sys,os,shutil,numpy as np
sys.path.insert(0,'/home/twb/progs/src/interact/fully_dynamic/subduction2d')
from plot_cascadia_cycles import read_series
v=sys.argv[1]; r='../bp3_v3/fd_checks/bp3/bp3_thrust_30_dz200_'+v; o='from_'+v; os.makedirs(o+'/fd',exist_ok=True)
t,f=read_series(r+'/fd/rsf_series.bin'); t=np.asarray(t); j=np.searchsorted(t,230.)
for n in ('geom.in','rsf_ab.in','rsf_vpl.in','stations.in','stations.idx'): shutil.copy(r+'/'+n,o)
np.savetxt(o+'/rsf_ic.in',np.c_[1e6*np.array(f[1][j],float),10.0**np.array(f[0][j],float)],fmt='%.10e'); np.savetxt(o+'/rsf_sigma.in',1e6*np.abs(np.array(f[4][j],float)),fmt='%.10e'); open(o+'/t0','w').write('%.6f\n'%t[j])
P
cd from_$v/fd; nice -n 6 ../../../cascadia/rsf_solve.v3 -geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -rsf_sigma_file ../rsf_sigma.in -rsf_vpl_file ../rsf_vpl.in -rsf_stations ../stations.in -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 \
 -shear_modulus 3.2038e10 -s_wave_speed 3464 -rtol 1e-6 -stop_time_yr 155 -track_events 1 -vel_event 1e-3 -dt_monitor_yr 50 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 -calc_sigma_dot 1 -fd_mode 1 -fd_stations $(cat ../stations.idx) $(cat ../../extra 2>/dev/null) > run.log 2>&1
cd ../..; echo "$v t0 $(cat from_$v/t0): $(grep 'phase [0-9]*: t ' from_$v/fd/run.log | sed -E 's/.*: t ([0-9.]+) yr.*rate ([0-9.]+) .*mean slip ([0-9.]+).*/\1 \2 \3;/' | tr '\n' ' ')"; done
