#!/bin/bash
# fixed normal stress, once this host's floor runs are done. usage: queue_floor.sh section(of the floor runs) count h years ranks
cd /home/twb/progs/src/interact/fd_checks/close2d; until [ $(grep -c "^$1_floor.*rc" ../cascadia_prep/log) -ge $2 ]; do sleep 120; done
./fixed.sh PD06 $3 $5 $4 a & ./fixed.sh PD07 $3 $5 $4 a & wait
