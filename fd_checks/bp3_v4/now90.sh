#!/bin/bash
# BP3 90 degrees thrust at 50 m to 600 yr with -fd_cfl 0.52 and 0.48, together: is the full event 4 of the default step (0.94 m, 479 yr) robust? Starts when event 2 of the 25 m run at 0.52 (s25_0.52) is done. usage: now90.sh threads(each)
export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1
while pgrep -f "run.s[h] 18 25_0.52:0.52" > /dev/null; do sleep 20; done
for f in 0.52 0.48; do ( nice -n 7 ../../fully_dynamic/benchmarks/run_bp3.sh 90 thrust 50 600 "f" "-fd_cfl $f" long_cfl$f > log_thrust_90_50_cfl$f 2>&1; echo "bp3_v4 90 thrust 50 m cfl $f to 600 yr done $(date '+%F %H:%M')" >> ../validation/runs.txt ) & done; wait
