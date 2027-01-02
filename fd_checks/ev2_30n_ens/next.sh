#!/bin/bash
# starts its two streams when the running run.sh streams on this host are done, one stream per finished one
cd /home/twb/progs/src/interact/fd_checks/ev2_30n_ens; p=($(pgrep -f "ev2_30n_ens/run.sh"))
w(){ while kill -0 $1 2>/dev/null; do sleep 20; done; }
( w ${p[0]}; bash run.sh 8 105 sem_eps1e-4 sem_eps3e-4 eps0_eps1e-4 ) & ( w ${p[1]}; bash run.sh 8 105 sem_eps-1e-4 sem_eps-3e-4 eps0_eps-1e-4 ) & wait
