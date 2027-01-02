#!/bin/bash
# sem2dpack (copy with a normal-stress floor, sem_src) in the given directories, one core each
D=/home/twb/progs/src/interact/fd_checks/paths; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PETSC_DIR=/home/twb/progs/src/petsc/ PETSC_ARCH=arch-linux-c-opt
for d in "$@"; do ( cd $D/$d; nice -n 6 $D/sem_src/sem2dpack Par.inp -ksp_type preonly -pc_type lu -pc_factor_mat_ordering_type nd > run.log 2>&1; echo "$d rc $? $(hostname) $(date '+%F %H:%M')" >> $D/log ) & done; wait
