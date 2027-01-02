#!/bin/bash
# BP3 30 degrees thrust at 25 m to 460 yr, FD only: are events 3 and 4 of the 50 m run (345.3 yr 1.06 m, 442.1 yr 1.19 m) converged? usage: long25.sh threads
export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1
nice -n 6 ../../fully_dynamic/benchmarks/run_bp3.sh 30 thrust 25 460 "f" " " long > log_long_25 2>&1; echo "bp3_v4 30 thrust 25 m to 460 yr done rc $? $(date '+%F %H:%M')" >> ../validation/runs.txt
