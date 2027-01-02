#!/bin/bash
# slip-law cycles once the 25 m run of state15 is done
cd /home/twb/progs/src/interact/fd_checks/close2d; until grep -q "^dz25 rc" ../state15/log; do sleep 60; done
./slipcyc.sh 100 5 480 a & ./slipcyc.sh 50 12 480 a & wait
