#!/bin/bash
# our.sh threads dir ...: rsf_solve (build_audit) one after the other
D=/home/twb/progs/src/interact/fd_checks/paths; export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1; shift
for d in "$@"; do cd $D/$d; nice -n 6 $D/bin/rsf_solve $(cat cmd) > run.log 2>&1; echo "$d rc $? $(hostname) $(date '+%F %H:%M')" >> $D/log; done
