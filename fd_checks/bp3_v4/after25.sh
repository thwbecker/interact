#!/bin/bash
# after long25.sh: BP3 90 degrees at 50 m to 600 yr: does event 4 (492 yr, stops early at 100 m, 0.30 m) stop at 50 m too? then 30 degrees normal at 50 m to 600 yr. usage: after25.sh threads
while pgrep -f "bp3_v4.*long25.s[h]|\./long25.s[h]" >/dev/null; do sleep 60; done
export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1
for c in "90 thrust" "30 normal"; do set -- $c; nice -n 6 ../../fully_dynamic/benchmarks/run_bp3.sh $1 $2 50 600 "f" " " long > log_$2_$1_50 2>&1; echo "bp3_v4 $1 $2 50 m to 600 yr done $(date '+%F %H:%M')" >> ../validation/runs.txt; done
