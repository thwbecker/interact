cd /home/twb/progs/src/interact/fd_checks/ev_thomas
until [ $(grep -cE "^h0.25_W0_L1200 |^h0.5_W0_L300 |^h0.5_W0_L1200 " log) -ge 3 ]; do sleep 60; done
date; cat log; python3 cmp.py; python3 statics.py h0.25_W0 h0.25_W0_L1200 h0.5_W0_L300 h0.5_W0_L1200; exit 0
