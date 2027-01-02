cd /home/twb/progs/src/interact/fd_checks/build_audit; until ! ssh -o BatchMode=yes donny 'pgrep -f "[r]un_tests.sh unit" > /dev/null'; do sleep 60; done; date; grep -vE "^PASS" tests_all.log; exit 0
