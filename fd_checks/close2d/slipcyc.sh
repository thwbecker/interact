#!/bin/bash
# whole cycles with the slip law, 60 degrees thrust (BP3 else), ours. usage: slipcyc.sh dz threads tend_yr tag [options]
cd /home/twb/progs/src/interact/fd_checks/close2d; mkdir -p bin; [ -e bin/rsf_solve ] || cp rsf_solve bin/rsf_solve; z=$1; n=$2; T=$3; t=$4; shift 4
OMP_NUM_THREADS=$n OPENBLAS_NUM_THREADS=1 nice -n 6 ../../fully_dynamic/benchmarks/run_bp3.sh 60 thrust $z $T f "-state_law 2 $*" $t > log_slip_${z}_$t 2>&1; echo "slip cycle $z $t rc $? $(hostname) $(date '+%F %H:%M')" >> log
