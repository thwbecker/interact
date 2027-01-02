#!/bin/bash
# BP3 30 degrees thrust, 200 m: the same marcher with three sets of reflected waves: CdH with head wave, CdH without, DWN (independent method). usage: q200.sh threads
export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1
r(){ nice -n 8 ../../fully_dynamic/benchmarks/run_bp3.sh 30 thrust 200 400 f "$2" $1 > log200_$1 2>&1; echo "bp3_v3 30 thrust 200 m $1 done $(date '+%F %H:%M')" >> ../validation/runs.txt; }
r cdh " "
r cdhnohead "-fd_hpcdh_nohead 1"
r dwn "-fd_hp_method dwn"
