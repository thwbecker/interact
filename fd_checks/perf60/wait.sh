#!/bin/bash
# wait until the named line is in log. usage: wait.sh pattern
cd /home/twb/progs/src/interact/fd_checks/perf60; until grep -q "$1" log; do sleep 60; done; date; cat log
