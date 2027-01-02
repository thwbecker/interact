# waits until all five full cycles are 2 yr past their event 2 (or 330 yr)
cd /home/twb/progs/src/interact/fd_checks/sem2dpack_fix
for c in 30 30n 60 60n 90; do until awk '$4+0>=2&&!t{t=$3} {l=$3} END{exit !((t&&l>t+6.3e7)||l/3.15576e7>330)}' run_C_${c}_s0.3_L1200_W15/Flt05_time_sem2d.tab; do sleep 300; done; done
date; for c in 30 30n 60 60n 90; do echo $c $(awk '$4!=p{if(p!="")printf "%.3f ",$3/3.15576e7;p=$4}' run_C_${c}_s0.3_L1200_W15/Flt05_time_sem2d.tab); done; exit 0
