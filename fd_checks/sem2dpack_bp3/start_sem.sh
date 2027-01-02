#!/bin/bash
# start sem2dpack detached in the directory given, one core: start_sem.sh rundir
cd "$1" || exit 1
export OMP_NUM_THREADS=1
setsid nice -n 5 /home/twb/progs/src/sem2dpack/SRC/sem2dpack Par.inp -ksp_type preonly -pc_type lu -pc_factor_mat_ordering_type nd > run.log 2>&1 < /dev/null &
