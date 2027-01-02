#!/bin/bash
# runs the given directories, one core each. usage: run.sh dir ...
cd /home/twb/progs/src/interact/fd_checks/ev_thomas; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PETSC_DIR=/home/twb/progs/src/petsc/ PETSC_ARCH=arch-linux-c-opt
for d in "$@"; do ( cd $d; nice -n 6 ../../sem2dpack_fix/C/SRC/sem2dpack Par.inp -ksp_type preonly -pc_type lu -pc_factor_mat_ordering_type nd > run.log 2>&1; echo "$d rc $? $(hostname) $(date '+%F %H:%M')" >> ../log ) & done; wait
