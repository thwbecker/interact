cd /home/twb/progs/src/interact/fd_checks/cascadia_prep; cp -L new rsf_solve.p1
r(){ n=$1; shift; ./one.sh hb_$n rsf_solve.p1 12 PD13 sigma 500 100 $*; }
r base; r win3 -fd_hpdwn_win 3; r vback5 -fd_vback 1e-5; r ctol9 -fd_ctol 1e-9; r tail0 -fd_tail 0
