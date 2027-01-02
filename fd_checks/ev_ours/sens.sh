#!/bin/bash
# settings of ours at 100 m, 90 degrees event 2, 3 threads each
cd /home/twb/progs/src/interact/fd_checks/ev_ours
./one.sh 90_e2_100 3 1 cfl0.48 -fd_cfl 0.48 & ./one.sh 90_e2_100 3 1 xi0.0625 -fd_xi 0.0625 & ./one.sh 90_e2_100 3 1 vsw1e-4 -fd_vsw 1e-4 -fd_vback 1e-5 &
./one.sh 90_e2_100 3 1 tol1e-5 -fd_tol 1e-5 & ./one.sh 90_e2_100 3 1 rtol1e-8 -rtol 1e-8 & wait
