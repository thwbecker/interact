cd /home/twb/progs/src/interact/fd_checks/ev_thomas; until [ $(grep -c " rc" log 2>/dev/null || echo 0) -ge 4 ]; do sleep 60; done; date; cat log; python3 cmp.py
