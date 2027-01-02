#!/bin/bash
cd /home/twb/progs/src/interact/fd_checks/ens_bp3
for f in 0.44 0.46 0.48 0.49 0.51 0.52 0.54 0.56; do ./one.sh 5 200 $f 1500 & done; wait
for f in 0.46 0.48 0.52 0.54; do ./one.sh 10 100 $f 1500 & done; wait
for f in 0.48 0.52; do ./one.sh 20 50 $f 1000 & done; wait
echo all done >> log
