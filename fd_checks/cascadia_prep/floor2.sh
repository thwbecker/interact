#!/bin/bash
# FD, evolving normal stress, 500 m, 5000 yr: does the value of the normal-stress floor (MPa) change the cycle? usage: floor2.sh section ranks floor ..   (one after the other)
cd /home/twb/progs/src/interact/fd_checks/cascadia_prep; s=$1; n=$2; shift 2
for f in $*; do ./one.sh ${s}_floor$f ../floor15/bin/rsf_solve $n $s sigma 500 5000 -sigma_floor $f; done
