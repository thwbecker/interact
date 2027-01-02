#!/bin/bash
# QD and FD, 125 m, 110 yr from a state of a QD run (start_state.py), one directory after the other. usage: state_fd.sh ranks dir ..
D=/home/twb/progs/src/interact/fd_checks/cascadia_active; n=$1; shift
for d in $*; do o="-rsf_stress_rate_file ../geom/rsf_stress_rate.in -stop_time_yr 110 -sigma_floor 1e6"; bash $D/run.sh $n $d qd $o; bash $D/run.sh $n $d fd_mpi $o -fd_mode 1 -fd_hp_mem 2e9; done
