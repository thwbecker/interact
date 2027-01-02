#!/bin/bash
# BP3 60 degrees thrust in FD from the start, for event 2 (287 yr at 100 m, not converged; sem2dpack 265 yr): 50 m to 320 yr (12 threads) when s60/run_rsf.sh is done, 25 m to 185 yr (event 1, 24 threads) when the 30 degree 25 m run (process $1) is done. Private binary (in-plane default step 0.52).
cd /home/twb/progs/src/interact/fd_checks/bp3_60; export OPENBLAS_NUM_THREADS=1
( while pgrep -f "run_rsf.s[h] 10" > /dev/null; do sleep 30; done; OMP_NUM_THREADS=12 nice -n 6 ../../fully_dynamic/benchmarks/run_bp3.sh 60 thrust 50 320 f > log_50 2>&1 ) &
( while [ -d /proc/$1 ]; do sleep 60; done; OMP_NUM_THREADS=24 nice -n 6 ../../fully_dynamic/benchmarks/run_bp3.sh 60 thrust 25 185 f > log_25 2>&1 ) & wait
