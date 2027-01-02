#!/bin/bash
# 30 degrees normal, 25 m, to 330 yr (events 1 and 2: 100 m 318.3, 50 m 310.7, sem2dpack 300.0 yr)
cd /home/twb/progs/src/interact/fd_checks/bp3_60; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=18 nice -n 6 ../../fully_dynamic/benchmarks/run_bp3.sh 30 normal 25 330 f > log_30n_25 2>&1
