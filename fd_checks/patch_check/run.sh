#!/bin/bash
# after applying fd_fixes_20261224.patch: QD of the old and new binary (must be identical), FD of the new one against rsf_solve.v4 (bp3_v4/.../bp3_thrust_30_dz200_cdh)
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1; cd /home/twb/progs/src/interact/fd_checks/patch_check
for b in old new; do (cd $b; for c in "30 thrust" "60 normal"; do set -- $c; ../../../fully_dynamic/benchmarks/run_bp3.sh $1 $2 200 600 q "" chk; done; [ $b = new ] && OMP_NUM_THREADS=4 ../../../fully_dynamic/benchmarks/run_bp3.sh 30 thrust 200 400 f "" chk) > log_$b 2>&1; done; echo done >> log_new
