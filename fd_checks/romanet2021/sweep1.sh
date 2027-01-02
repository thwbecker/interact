#!/bin/bash
# Romanet and Ozawa seamount: tolerance, time step, element size; theo3, 8 ranks. frozen binary by a copy of the script
cd /home/twb/progs/src/interact; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; R=fd_checks/romanet2021/.run.sh; M="mpirun -np 8"
r(){ $R "$@"; }
r 40 300 "f q" "$M" "" ""; r 40 300 f "$M" "-fd_tol 1e-3" _t3; r 40 300 f "$M" "-fd_tol 1e-4" _t4; r 40 300 f "$M" "-fd_tol 1e-5" _t5
r 40 300 f "$M" "-fd_tol 1e-4 -fd_xi 0.05" _t4xi; r 40 300 f "$M" "-fd_tol 1e-4 -fd_nl 0" _t4nl0; r 40 300 f "$M" "-fd_tol 1e-4 -fd_tail 0" _t4tail0; r 40 300 f "$M" "-fd_tail 0" _tail0
r 20 300 "f q" "$M" "-fd_tol 1e-4" _t4; r 20 30 "f q" "$M" "-fd_tol 1e-4" _t4; r 20 100 "f q" "$M" "-fd_tol 1e-4" _t4
r 10 300 "f q" "$M" "-fd_tol 1e-4" _t4
