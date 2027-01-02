#!/bin/bash
# does -fd_tol 1e-2 also fail for straight in-plane faults in the whole plane? flat fault (A 0) and a stepover (second parallel fault, 1 km to the side, x 9 to 19 km), 40 m;
# and the seamount at 1e-4 with -fd_ctol 1e-7 (what a changed default would give); friction and start as run_romanet2021.sh
cd /home/twb/progs/src/interact; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; R=fd_checks/romanet2021/.run.sh; M="mpirun -np 4"; D=fd_checks/romanet2021
for t in 1e-2 1e-3 1e-4 1e-5; do $R 40 0 f "$M" "-fd_tol $t" _t$t; done
$R 40 300 f "$M" "-fd_tol 1e-4 -fd_ctol 1e-7" _t4c7
for side in 1 -1; do for t in 1e-2 1e-3 1e-4 1e-5; do o=$D/step${side}_t$t; mkdir -p $o/fd; python3 - $D/A0_dx40_t1e-2 $o $side <<'P'
import sys, numpy as np
s, o, side = sys.argv[1], sys.argv[2], float(sys.argv[3]); g = np.loadtxt(s + "/geom.in"); ic = np.loadtxt(s + "/rsf_ic.in"); ab = np.loadtxt(s + "/rsf_ab.in"); n = 250
g2 = g[:n].copy(); g2[:, 0] = 9000 + 20 + 40*np.arange(n); g2[:, 1] = side*1000; g2[:, 7] = 1
np.savetxt(o + "/geom.in", np.r_[g, g2], fmt="%.10e %.10e %.0f %.6f %.0f %.10e %.0f %.0f"); np.savetxt(o + "/rsf_ab.in", np.r_[ab, ab[:n]])
np.savetxt(o + "/rsf_ic.in", np.r_[ic, np.tile(ic[-1], (n, 1))], fmt="%.10e")
P
( cd $o/fd; $M /home/twb/progs/src/interact/fd_checks/cascadia/rsf_solve.a7096ee5 -geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -full_space 1 -calc_sigma_dot 1 -dc 0.01 -sigma_init 100e6 -v0 1e-9 -f0 0.6 \
  -vpl 0 -shear_modulus 4.0e10 -s_wave_speed 3464 -rtol 1e-6 -stop_time_yr 3.9e-7 -track_events 1 -vel_event 1e-3 -fd_mode 1 -fd_stations 8,56,104,152,200,248,264,304,352,400,448,496 -fd_tol $t > run.log 2>&1 ); echo "step $side tol $t: $(grep 'rsf_fd: phase' $o/fd/run.log | cut -c1-150)"; done; done
