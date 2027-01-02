cd /home/twb/progs/src/interact/fd_checks/ev_thomas
until [ $(grep -c "_kv0.* rc" log) -ge 3 ]; do sleep 60; done
date; tail -3 log; python3 cmp.py | grep -E "ours|L1200"; python3 split.py 1 h0.5_W0_L1200 h0.5_W0_L1200_kv0.2 h0.25_W0 h0.125_W0 h0.25_W0_L1200 h0.25_W0_L1200_kv0.05 h0.25_W0_L1200_kv0.2; exit 0
