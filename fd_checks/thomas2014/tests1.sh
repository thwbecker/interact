#!/bin/bash
# first events (to 40 yr) of the Thomas et al. (2014) case: FD window tolerance, element size, initial slip rate, neighbours. From the root.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; R=fd_checks/thomas2014/.run_frozen.sh; O=fd_checks/thomas2014
t(){ s=$(date +%s); nice -n 5 $R $1 $2 "$6" 0.004 "mpirun -np $3" "$4" "$5" $7 > /dev/null 2>&1; d=$O/thomas2014_dx$1$5
 echo "dx $1 $5: $(( $(date +%s)-s )) s"; for p in $6; do n=qd; [ $p = f ] && n=fd; echo " $n onsets: $(awk '$3==1{printf "%.2f ",$2}' $d/$n/rsf_events.dat | cut -c1-150)"; done; [ "$6" = q ] || grep 'rsf_fd: phase' $d/fd/run.log | cut -c1-170; }
( t 100 31.5 10 "" _e1 "q f"; t 50 31.5 10 "" _e1 "q f" ) & ( t 100 31.5 10 "-fd_tol 1e-3" _e1_tol3 f; t 100 31.5 10 "-fd_tol 1e-4" _e1_tol4 f; t 50 31.5 10 "-fd_tol 1e-3" _e1_tol3 f ) & wait
