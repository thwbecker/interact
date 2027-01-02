#!/bin/bash
# BP3 at 60 and 30 degrees, 100 m, 600 yr with the fixed code (-fd_hp_keep 1, cdh_entry_split; the _fix1221 runs predate both): reference for sem2dpack
cd /home/twb/progs/src/interact
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=8
for d in 60 30; do
  nice -n 5 sh fully_dynamic/benchmarks/run_bp3.sh $d thrust 100 600 f "" fixed
  echo "bp3 $d thrust 100 m 600 yr fixed code done $(date '+%F %H:%M') $(hostname)" >> fd_checks/validation/runs.txt
done
