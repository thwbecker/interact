#!/bin/bash
# rooted splays (make_rooted_splays.py): QD, 20000 yr, gaps 0.25, 0.5, 0.125 km at 125 m, then gap 0.25 km at 62.5 m. usage: rooted_qd.sh ranks
D=/home/twb/progs/src/interact/fd_checks/cascadia_active
for d in r_g250_h125 r_g500_h125 r_g125_h125 r_g250_h62; do bash $D/run.sh $1 $d qd -rsf_stress_rate_file ../geom/rsf_stress_rate.in -stop_time_yr 20000; done
