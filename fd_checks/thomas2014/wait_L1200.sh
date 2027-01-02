cd /home/twb/progs/src/interact/fd_checks/thomas2014
until awk '$3/3.15576e7>175{f=1} END{exit !f}' sem_G36_L26_h0.5_L1200/Flt05_time_sem2d.tab; do sleep 120; done
date; for d in sem_G36_L26_h0.5 sem_G36_L26_h0.25 sem_G36_L26_h0.5_L1200; do echo $d; awk '$5!=p{if(p!="")print NR,$3/3.15576e7,$0;p=$5}' $d/Flt05_time_sem2d.tab | head -2; done; exit 0
