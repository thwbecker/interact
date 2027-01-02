#!/bin/bash
# usage: sem.sh dir ...  one after the other, one core
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PETSC_DIR=/home/twb/progs/src/petsc/ PETSC_ARCH=arch-linux-c-opt
for d in "$@"; do cd /home/twb/progs/src/interact/fd_checks/ev_all/$d; /usr/bin/time -v -o time.log nice -n 6 ../../sem2dpack_fix/C/SRC/sem2dpack Par.inp -ksp_type preonly -pc_type lu -pc_factor_mat_ordering_type nd > run.log 2>&1
echo "$d rc $? $(hostname) load $(cut -d' ' -f1 /proc/loadavg) wall $(grep Elapsed time.log | awk '{print $NF}') $(date '+%F %H:%M')" >> ../../perf60/log; done
