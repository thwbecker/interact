#!/bin/bash
# Thomas et al. (2014) set-up, QD only: element size, neighbours (copies), initial slip rate. From the root. 
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; R=fd_checks/thomas2014/.run_frozen.sh; O=fd_checks/thomas2014
q(){ s=$(date +%s); nice -n 5 $R $1 $2 q 0.004 "mpirun -np $3" "$4" "$5" $6 > /dev/null 2>&1; echo "dx $1 $5: $(( $(date +%s)-s )) s; onsets $(awk '$3==1{printf "%.2f ",$2}' $O/thomas2014_dx$1$5/qd/rsf_events.dat | cut -c1-60)"; }
q 100 2600 10 "" _qd; q 100 2600 20 "" _qd_3c 3; q 25 1500 20 "" _qd
