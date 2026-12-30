#!/bin/bash
# fine_onsets.sh one | two | next | long [binary_directory] [cores]: both sides of every onset with the aging law in the locked part again with
# 30.8 cells per min(L_inf, L_b) in place of 15.4, standard start and length
#   one   aging law in both parts, a - b 0.005, 0.015 and 0.0015 in the creeping part (fine_aging_*)
#   two   slip law in the creeping part, a - b 0.015 and 0.005 (fine_mixed_*; 0.0015: mixed_check.sh), and a/b 0.75, W/L_inf 23 for 0.0015
#         with 61.6 cells (mixed_finer_0.0015); needs an rsf_solve with -state_law_file
#   next  a/b 0.75, a - b 0.015, aging law in both parts, where 16 has partial ruptures with 30.8 cells and none with 15.4: smaller faults,
#         and 61.6 cells (fine_aging_0.015_next, finer_aging_0.015)
#   long  the same case three times as long (fine_aging_long_0.015)
mode=${1-}
bin=${2-/tmp/rsf_solve_law}
cores=${3-88}
export PATH=$bin:$PATH
source "$(dirname "$0")/common.sh"
case $mode in
    one)
        scheduled_set fine_aging_0.005 30.8 30 $cores "--vs_ab 0.005" 0.1_X32 0.1_X38 0.2_X27 0.2_X32 0.3_X19 0.3_X23 0.4_X13.5 0.4_X16 0.5_X11 0.5_X13.5 \
            0.625_X8 0.625_X9.5 0.75_X5.7 0.75_X6.7 0.875_X8 0.875_X9.5
        scheduled_set fine_aging_0.015 30.8 30 $cores "--vs_ab 0.015" 0.1_X19 0.1_X23 0.2_X16 0.2_X19 0.3_X16 0.3_X19 0.4_X13.5 0.4_X16 0.5_X13.5 0.5_X16 \
            0.625_X11 0.625_X13.5 0.75_X16 0.75_X19 0.875_X11 0.875_X13.5
        scheduled_set fine_aging_0.0015 30.8 30 $cores "--vs_ab 0.0015" 0.3_X45 0.3_X54 0.4_X45 0.4_X54 0.5_X32 0.5_X38 0.625_X27 0.625_X32 0.75_X19 0.75_X23 \
            0.875_X11 0.875_X13.5
        ;;
    two)
        scheduled_set mixed_finer_0.0015 61.6 30 $cores "--vs_ab 0.0015 --vs_law slip" 0.75_X23 &
        sleep 40                # so that the next set sees the cores in use
        scheduled_set fine_mixed_0.015 30.8 30 $cores "--vs_ab 0.015 --vs_law slip" 0.1_X19 0.1_X23 0.2_X19 0.2_X23 0.4_X16 0.4_X19 0.5_X13.5 0.5_X16 \
            0.625_X13.5 0.625_X16 0.75_X16 0.75_X19 0.875_X11 0.875_X13.5
        scheduled_set fine_mixed_0.005 30.8 30 $cores "--vs_ab 0.005 --vs_law slip" 0.1_X38 0.1_X45 0.2_X38 0.2_X45 0.3_X27 0.3_X32 0.4_X19 0.4_X23 0.5_X13.5 0.5_X16 \
            0.625_X11 0.625_X13.5 0.75_X8 0.75_X9.5 0.875_X8 0.875_X9.5
        wait
        ;;
    next)
        scheduled_set fine_aging_0.015_next 30.8 30 $cores "--vs_ab 0.015" 0.75_X9.5 0.75_X11 0.75_X13.5 &
        scheduled_set finer_aging_0.015 61.6 30 $cores "--vs_ab 0.015" 0.75_X16 &
        wait
        ;;
    long)
        scheduled_set fine_aging_long_0.015 30.8 90 $cores "--vs_ab 0.015" 0.75_X16
        ;;
    *)
        grep "^#" "$0"
        exit 1
        ;;
esac
echo FINE_ONSETS_DONE $mode
