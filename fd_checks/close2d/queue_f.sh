#!/bin/bash
# fixed normal stress, once this host's three floor runs (floor3.sh) are done. usage: queue_f.sh section(of the floor runs) h years ranks
cd /home/twb/progs/src/interact/fd_checks/close2d; until [ $(grep -c "^$1_f[0-9e+]*00000 .*rc" ../cascadia_prep/log) -ge 3 ]; do sleep 120; done
./fixed.sh PD06 $2 $4 $3 a & ./fixed.sh PD07 $2 $4 $3 a & wait
