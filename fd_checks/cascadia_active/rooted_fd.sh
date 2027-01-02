#!/bin/bash
# FD of the rooted splays (gap 0.25 km, 125 m), 6000 yr, floor 1 MPa, once the 1 cm run with the PD13 splays (fd_mpi, second try) is done and its cores are free. usage: rooted_fd.sh ranks
cd /home/twb/progs/src/interact/fd_checks/cascadia_active; until [ $(grep -c "^m_dc01_h125 fd_mpi rc" log) -ge 2 ]; do sleep 60; done
bash run.sh $1 r_g250_h125 fd_mpi -rsf_stress_rate_file ../geom/rsf_stress_rate.in -fd_mode 1 -stop_time_yr 6000 -sigma_floor 1e6
