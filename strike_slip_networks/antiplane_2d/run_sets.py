#!/usr/bin/env python3
"""
run_sets.py [one | two]: directories with the runs of the onset maps, for all scripts; prints one list (for shell scripts). At each
point the finished run with the finest cells is used (check_runs.finest), so that the order does not matter.
"""
import sys

# aging and slip law, a - b 0.005 in the creeping part
ONE = ("slip_space aging_half creep_aging_0.005 fine_aging_0.005 slip_conv slip_half slip_conv_h slip_x512 slip_fine_h slip_fine_i "
       "slip_fine_j slip_fine_k slip_fine_l slip_fine_n fine_lower_0.005 creep_slip_0.005 review_slip").split()
# two state variables, matched to the slip law
TWO = "two_r0.2 two_matched two_grid two_fine_h two_fine_i two_fine_j two_fine_l two_fine_lower review_two".split()
# other a - b in the creeping part
CREEP = {"0.0015": "creep_aging_0.0015 creep_slip_0.0015 creep_fine_0.0015 fine_aging_0.0015 fine_lower_0.0015".split(),
         "0.015": "creep_aging_0.015 creep_slip_0.015 creep_fine_0.015 "
                  "fine_aging_0.015 fine_aging_0.015_next finer_aging_0.015 fine_lower_0.015".split()}
# three times as long as the maps, by a - b of the creeping part
LONG = {"0.005": ["long_aging"], "0.0015": ["creep_long_0.0015"], "0.015": ["creep_long_0.015", "fine_aging_long_0.015"]}


def by_creep():
    """[(a - b of the creeping part, directories)] of all maps"""
    return [("0.005", ONE + TWO)] + list(CREEP.items())


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in ("one", "two"):
        sys.exit(__doc__)
    print(" ".join(ONE if sys.argv[1] == "one" else TWO))
