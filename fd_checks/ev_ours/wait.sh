cd /home/twb/progs/src/interact/fd_checks/ev_ours; until grep -q "^$1.* rc " log; do sleep 60; done; date; cat log; python3 cmp.py; exit 0
