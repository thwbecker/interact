#!/bin/bash
cd /home/twb/progs/src/interact/fd_checks; f(){ cat ens_cas/log ens_bp3/log cfl_test/a.log cfl_test/c.log thomas2014/ev5_state/c.log | grep -c .; }; n0=$(f); until [ $(f) -ge $((n0+$1)) ]; do sleep 60; done; date
