#!/bin/bash
# BP3 30 degrees thrust with all fixes (rsf_solve.v4), long sequences at 200, 100 and 50 m: are recurrence and slip per event converged where the single event is not? usage: long.sh threads
export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1
for h in 200 100 50; do t=1500; [ $h = 50 ] && t=1000
nice -n 6 ../../fully_dynamic/benchmarks/run_bp3.sh 30 thrust $h $t "q f" " " long > log_long_$h 2>&1; echo "bp3_v4 30 thrust $h m to $t yr done $(date '+%F %H:%M')" >> ../validation/runs.txt; done
