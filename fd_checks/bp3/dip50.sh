#!/bin/bash
# BP3 at 60 and 30 degrees with 50 m elements to 300 yr (two events): our own convergence of event 2, where sem2dpack differs
cd /home/twb/progs/src/interact
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=8
for d in 60 30; do
  ( nice -n 5 sh fully_dynamic/benchmarks/run_bp3.sh $d thrust 50 300 f "" c300; echo "bp3 $d thrust 50 m 300 yr done $(date '+%F %H:%M') $(hostname)" >> fd_checks/validation/runs.txt ) > fd_checks/bp3/dip50_$d.log 2>&1 &
done
wait
