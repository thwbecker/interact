#!/bin/bash
# BP3 30 degrees thrust, event 1 and the year after it from our 50 m state just before it (mk_state_event.py), sem2dpack build C, one numerical setting changed at a time: what makes the
# stress left by event 1 differ from ours (0.08 MPa at 8 to 14 km, -0.2 to -0.5 MPa above 1 km)? one core per run. usage: run_sem.sh dir ...
cd /home/twb/progs/src/interact/fd_checks/ev1_30; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PETSC_DIR=/home/twb/progs/src/petsc/ PETSC_ARCH=arch-linux-c-opt
for d in "$@"; do ( cd $d; nice -n 6 ../../../sem2dpack_fix/C/SRC/sem2dpack Par.inp -ksp_type preonly -pc_type lu -pc_factor_mat_ordering_type nd > run.log 2>&1; echo "$d rc $? $(hostname) $(date '+%F %H:%M')" >> ../../log ) & done; wait
