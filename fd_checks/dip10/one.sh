#!/bin/bash
# our BP3 thrust cycles at shallow dips. usage: one.sh dip dz years threads
cd /home/twb/progs/src/interact/fd_checks/dip10; export OMP_NUM_THREADS=$4 OPENBLAS_NUM_THREADS=1
s=$(date +%s); nice -n 6 bash /home/twb/progs/src/interact/fully_dynamic/benchmarks/run_bp3.sh $1 thrust $2 $3 "q f" "" "" > log_$1_$2 2>&1; echo "dip $1 dz $2 rc $? $(hostname) $(( $(date +%s) - s )) s $(date '+%F %H:%M')" >> log
