#!/bin/bash
# BP3 30 degrees thrust, 200 m, 400 yr: how far event 3 moves with the marcher's own tolerances (CdH tables), and with refined DWN tables. usage: sens200.sh threads cdh|dwn
export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1
r(){ nice -n 8 ../../fully_dynamic/benchmarks/run_bp3.sh 30 thrust 200 400 f "$2" $1 > log200_$1 2>&1; echo "bp3_v3 30 thrust 200 m $1 ($2) done $(date '+%F %H:%M')" >> ../validation/runs.txt; }
if [ $2 = cdh ]; then
r cdh_every "-fd_hpcdh_every 1"
r cdh_ctol9 "-fd_ctol 1e-9"
r cdh_tol4 "-fd_tol 1e-4"
r cdh_tol3x "-fd_tol 3e-4"
r cdh_rtol7 "-fd_vback 3e-5"
r cdh_vsw "-fd_vsw 3e-3"
else
r dwn_q8 "-fd_hp_method dwn -fd_hpdwn_q 8"
r dwn_w3 "-fd_hp_method dwn -fd_hpdwn_win 3"
r dwn_q16 "-fd_hp_method dwn -fd_hpdwn_q 16"
fi
