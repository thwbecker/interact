#!/bin/bash
# longer FD runs with fixed normal stress. usage: fixed.sh section h ranks years tag [options]
cd /home/twb/progs/src/interact; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; s=$1; h=$2; n=$3; y=$4; t=$5; shift 5; d=fd_checks/close2d/fix_${s}_${h}_$t
nice -n 6 fully_dynamic/subduction2d/run_2d_cascadia.sh "q m" $h $n mpirun $y test_twod/cascadia/${s}_nosigma $d "-rsf_series_file rsf_series.bin -rsf_series_dt_yr 2 $*" auto fd_checks/close2d/rsf_solve > $d.log 2>&1
echo "$d $(grep 'fd_mpi: rc' $d/summary.txt | tail -1) $(hostname) $(date '+%F %H:%M')" >> fd_checks/close2d/log
