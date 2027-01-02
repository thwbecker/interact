#!/bin/bash
# our BP3 15 degree thrust at 50 m with another lower limit of the normal stress. usage: one.sh floor_Pa tag threads
cd /home/twb/progs/src/interact/fd_checks/floor15; export OMP_NUM_THREADS=$3 OPENBLAS_NUM_THREADS=1
s=$(date +%s); nice -n 6 bash /home/twb/progs/src/interact/fully_dynamic/benchmarks/run_bp3.sh 15 thrust 50 300 f "-sigma_floor $1" $2 > log_$2 2>&1; echo "$2 rc $? $(hostname) $(( $(date +%s) - s )) s $(date '+%F %H:%M')" >> log
