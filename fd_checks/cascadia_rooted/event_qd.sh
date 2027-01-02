#!/bin/bash
# QD of the 9290 yr sequence from the state at 9283 yr (start_state.py), both element sizes. usage: event_qd.sh ranks
D=/home/twb/progs/src/interact/fd_checks/cascadia_active
for d in e_g250_h125 e_g250_h62; do bash $D/run.sh $1 $d qd -rsf_stress_rate_file ../geom/rsf_stress_rate.in -stop_time_yr 200 -sigma_floor 1e6; done
