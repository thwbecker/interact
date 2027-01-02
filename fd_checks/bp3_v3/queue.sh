#!/bin/bash
# effect of each fix of 2026-12-23 on BP3 cycles, 100 m, 600 yr (private binary rsf_solve.v3: floor, head wave, consistent normal stress, hand-over record); from fd_checks/bp3_v3. usage: queue.sh threads
export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1
r(){ nice -n 5 ../../fully_dynamic/benchmarks/run_bp3.sh $1 $2 100 600 f "$4" $3 > log_$1_$2_$3 2>&1; echo "bp3_v3 $1 $2 100 m $3 ($4) done $(date '+%F %H:%M')" >> ../validation/runs.txt; }
r 30 thrust all " "
r 30 thrust sig1 "-fd_sig_maxit 1"
r 30 thrust nohead "-fd_hpcdh_nohead 1"
r 60 thrust all " "
r 30 normal all " "
r 30 normal sig1nohead "-fd_sig_maxit 1 -fd_hpcdh_nohead 1"
r 60 normal all " "
r 90 thrust all " "
