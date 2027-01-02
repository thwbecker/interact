#!/bin/bash
# FD of the 9290 yr sequence at 125 m with other floors of the normal stress (Pa): 0.1 and 5 MPa, 3 yr after the event. usage: event_floor.sh ranks
D=/home/twb/progs/src/interact/fd_checks/cascadia_active
for f in 1e5 5e6; do bash $D/run.sh $1 e_g250_h125 fd_f$f -rsf_stress_rate_file ../geom/rsf_stress_rate.in -fd_mode 1 -stop_time_yr 30 -sigma_floor $f; done
