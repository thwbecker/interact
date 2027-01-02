#!/bin/bash
# one FD run on a section already resampled by run_2d_cascadia.sh. usage: one.sh dir binary ranks section(PD13|..) sigma|nosigma h years [options]
cd /home/twb/progs/src/interact; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d=$1; b=$2; n=$3; s=$4; v=$5; h=$6; y=$7; shift 7; o=""; [ $v = sigma ] && o="-calc_sigma_dot 1"
nice -n 5 fully_dynamic/subduction2d/run_2d_cascadia.sh "m" $h $n mpirun $y test_twod/cascadia/${s}_nosigma fd_checks/cascadia_prep/$d "$o -rsf_series_file rsf_series.bin -rsf_series_dt_yr 2 $*" auto fd_checks/cascadia_prep/$b > /dev/null 2>&1
echo "$d $(grep 'fd_mpi: rc' fd_checks/cascadia_prep/$d/summary.txt | tail -1) $(hostname) $(date '+%F %H:%M')" >> fd_checks/cascadia_prep/log
