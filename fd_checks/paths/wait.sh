cd /home/twb/progs/src/interact/fd_checks/paths
for r in slip60/sem_f_0.2 aging60/sem_f_0.2 floor30/sem_0.2 free30/sem_0.2 clamp30/sem_0.2 open30/sem_0.2 slip60/our_50 aging60/our_50 floor30/our_50 clamp30/our_50 open30/our_50; do until grep -q "^$r rc" log; do sleep 60; done; done
date; cat log; python3 cmp.py slip60 aging60 floor30 free30 clamp30 open30 | grep -v " nan "; exit 0
