#!/bin/bash
# reruns with the normal-stress floor also in the friction solve (rsf_solve.floorfix, private copy fd_checks/build_floor); usage: run_floorfix.sh section h years ranks tag [stations]
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d=fd_checks/cascadia/2d_$1_sigma_$2m_$5
nice -n 5 fd_checks/cascadia/.run_2d_floorfix.sh "m" $2 $4 mpirun $3 fd_checks/cascadia/inputs/$1 $d "-calc_sigma_dot 1 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 2" ${6-auto} > $d.log 2>&1
echo "cascadia $1 sigma $2 m $3 yr floorfix ($5) ended $(date '+%F %H:%M')" >> fd_checks/validation/runs.txt
