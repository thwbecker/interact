cd /home/twb/progs/src/interact/fd_checks/ev_all; until [ $(grep -cE "90_e2_h0.2_W15_(kv|c).* rc " log) -ge 3 ]; do sleep 60; done; date; tail -4 log; python3 cmp.py 1 90_e2; exit 0
