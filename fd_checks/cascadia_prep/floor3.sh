#!/bin/bash
# FD, evolving normal stress, 500 m, 5000 yr: does the value of the normal-stress floor change the cycle? floor in Pa (-sigma_floor takes Pa). usage: floor3.sh section ranks floor_Pa   (output section_f<Pa>)
cd /home/twb/progs/src/interact/fd_checks/cascadia_prep; ./one.sh ${1}_f$3 ../floor15/bin/rsf_solve $2 $1 sigma 500 5000 -sigma_floor $3
