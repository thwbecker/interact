#!/bin/bash
# in-plane FD cycles, rsf_solve against the spectral code with the mode II kernel, Thomas et al. set-up, mu 30 GPa, to 120 yr: spectral 58.6 m at period 480 and 960 km, then rsf_solve 50 m. from the repository root
R=$PWD; S=$R/fd_checks/thomas2014/sbi
( cd $S; OMP_NUM_THREADS=3 nice -n 10 ./sbi_v4 inpl_8k 8192 3.0e10 3300 1 -400 0.25 0.004 5.0505e6 120 5715.77 > inpl_8k.log 2>&1; OMP_NUM_THREADS=3 nice -n 10 ./sbi_v4_per960 inpl_16k_per960 16384 3.0e10 3300 1 -400 0.25 0.004 5.0505e6 60 5715.77 > inpl_16k_per960.log 2>&1 ) &
mkdir -p fd_checks/thomas2014/inpl_run/bin; ln -sf $R/fd_checks/cascadia/rsf_solve.floorfix fd_checks/thomas2014/inpl_run/bin/rsf_solve; cd fd_checks/thomas2014/inpl_run
OMP_NUM_THREADS=5 OPENBLAS_NUM_THREADS=1 nice -n 5 $R/fully_dynamic/benchmarks/run_thomas2014.sh 50 120 f 0.004 "" " " _inpl 1 inplane > dx50.log 2>&1
OMP_NUM_THREADS=5 OPENBLAS_NUM_THREADS=1 nice -n 5 $R/fully_dynamic/benchmarks/run_thomas2014.sh 100 120 f 0.004 "" "-fd_tol 1e-4" _inpl_tol1e-4 1 inplane > dx100_tol4.log 2>&1
wait
echo "in-plane pair (sbi inpl_8k, inpl_16k_per960; rsf inpl_run dx50, dx100 tol 1e-4) done $(date '+%F %H:%M')" >> $R/fd_checks/validation/runs.txt
