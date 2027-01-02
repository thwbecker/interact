#!/bin/bash
# our runs on theo3: 90 degrees 25 m without a break to 440 yr (event 3), 60 degrees normal 50 m, 60 degrees thrust ensemble at 100 m
cd /home/twb/progs/src/interact/fd_checks/bp3_60; export OPENBLAS_NUM_THREADS=1; R=../../fully_dynamic/benchmarks/run_bp3.sh
( OMP_NUM_THREADS=20 nice -n 6 $R 90 thrust 25 440 f > log_90_25 2>&1 ) &
( OMP_NUM_THREADS=10 nice -n 6 $R 60 normal 50 420 f > log_60n_50 2>&1 ) &
./pert60.sh 2 0 1e-4 1e-3 & ./pert60.sh 2 1e-6 -1e-4 -1e-3 & ./pert60.sh 2 -1e-6 3e-4 5e-3 & ./pert60.sh 2 1e-5 -3e-4 -5e-3 & wait
