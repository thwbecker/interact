#!/bin/bash
# mixed_check.sh [binary_directory] [cores]: longer and finer runs with the aging law in the locked and the slip law in the creeping part (mixed_law.sh has
# the standard ones), all sets at once (jackie). Other starting states: start_states.sh two_*
#   mixed_long_<a - b>: both sides of each onset and the sizes above it where the partial ruptures are absent again, 90 recurrence
#                       estimates in place of 30
#   mixed_fine_<a - b>: the two series with such a gap, 30.8 cells per min(L_inf, L_b) in place of 15.4
bin=${1-/tmp/rsf_solve_law}
cores=${2-80}
export PATH=$bin:$PATH
source "$(dirname "$0")/common.sh"
scheduled_set mixed_fine_0.015 30.8 30 $cores "--vs_ab 0.015 --vs_law slip" 0.3_X13.5 0.3_X16 0.3_X19 0.3_X23 &
scheduled_set mixed_fine_0.0015 30.8 30 $cores "--vs_ab 0.0015 --vs_law slip" 0.75_X16 0.75_X19 0.75_X23 0.75_X27 0.75_X32 &
scheduled_set mixed_long_0.015 15.4 90 $cores "--vs_ab 0.015 --vs_law slip" 0.1_X19 0.1_X23 0.2_X19 0.2_X23 0.3_X13.5 0.3_X16 0.3_X19 0.3_X23 \
    0.4_X16 0.4_X19 0.5_X13.5 0.5_X16 0.625_X13.5 0.625_X16 0.75_X16 0.75_X19 0.875_X11 0.875_X13.5 &
scheduled_set mixed_long_0.005 15.4 90 $cores "--vs_ab 0.005 --vs_law slip" 0.1_X38 0.1_X45 0.2_X38 0.2_X45 0.3_X27 0.3_X32 0.4_X19 0.4_X23 \
    0.5_X13.5 0.5_X16 0.625_X11 0.625_X13.5 0.75_X8 0.75_X9.5 0.875_X8 0.875_X9.5 &
scheduled_set mixed_long_0.0015 15.4 90 $cores "--vs_ab 0.0015 --vs_law slip" 0.1_X54 0.2_X54 0.3_X54 0.4_X54 0.5_X54 0.625_X32 0.625_X38 \
    0.75_X16 0.75_X19 0.75_X23 0.75_X27 0.75_X32 0.875_X13.5 &
wait
echo MIXED_CHECK_DONE
