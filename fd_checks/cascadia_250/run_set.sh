#!/bin/bash
# The Cascadia set of 2026-12-28 (cascadia_2d_qd_fd.md, section 8): PD13, PD06, PD07, normal stress fixed and evolving, QD and FD, 250 m, 5000 yr.
# Three queues of 12 ranks each. usage (repository root): run_set.sh [program, a private copy]
cd /home/twb/progs/src/interact; b=${1-fd_checks/cascadia_250/rsf_solve}; o=fd_checks/cascadia_250; [ -x $b ] || { echo "no program $b"; exit 1; }
r(){ nice -n 5 fully_dynamic/subduction2d/run_cascadia_cycles.sh 250 12 5000 "$1" "$2" mpirun $o $b > $o/log_$1_$2 2>&1; echo "$1 $2 done $(date '+%F %H:%M')" >> $o/log; }
( r PD13 "nosigma"; r PD13 "sigma"; r PD06 "nosigma"; r PD07 "nosigma" ) &
( r PD06 "sigma" ) &
( r PD07 "sigma" ) &
wait
