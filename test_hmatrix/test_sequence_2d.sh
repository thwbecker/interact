#!/bin/bash
#
# test_sequence_2d.sh [rsf_solve] [jobs] [ranks] [settings ...]: does a tolerance of the H-matrix change the sequence of earthquakes?
#
# The first two cycles of a uniform antiplane fault in a whole space (after Wu and Chen, 2014; W/hc 31.5, b/a 3, 1575 cells), just below the size at
# which partial ruptures begin, with the dense matrix and with each of the settings (quoted options of rsf_solve; default: the list below).
# Prints the events, F: full rupture, p: partial. The dense matrix gives F only. One to two minutes with 5 jobs of 4 ranks.
#
here=$(cd "$(dirname "$0")" && pwd)
export solver=$(realpath "$(command -v "${1-rsf_solve}")") ranks=${3-4} OMP_NUM_THREADS=1
jobs=${2-5}
shift $(($# < 3 ? $# : 3))
settings=("$@")
if [ ${#settings[@]} -eq 0 ]; then
    settings=("-use_hmatrix 4 -hmmvp_tol 1e-3" "-use_hmatrix 4 -hmmvp_tol 1.3e-6" "-use_hmatrix 4" "-use_hmatrix 1 -mat_htool_epsilon 1e-4"
              "-use_hmatrix 1" "-use_hmatrix 3 -hacapk_ztol 1e-2" "-use_hmatrix 3")
fi
export antiplane=$here/../strike_slip_networks/antiplane_2d
work=$(mktemp -d) || exit 1
cd "$work" || exit 1
python3 $antiplane/gen_antiplane.py wuchen 31.5 --a_over_b 0.333333 --chc 50 --out input > /dev/null || exit 1

one() {
    # number options: run in a directory of its own
    cp -r input run$1
    cd run$1 || exit 1
    mpirun -np $ranks $solver $(cat run.opts) $2 -stop_time_yr 1.3 -rtol 1e-6 -ts_rk_type 3bs -rsf_catalog -vel_event 0.01 > rsf_solve.log 2>&1 ||
        echo "run with $2 failed, see $PWD/rsf_solve.log"
    PYTHONPATH=$antiplane python3 -W ignore -c 'import sys, antiplane as pa; print("%-42s %s" % (sys.argv[1], pa.letters(pa.whole_sequence(".")["full"])))' "$2"
}
export -f one
n=0
for s in "-use_hmatrix 0" "${settings[@]}"; do
    printf '%s\0%s\0' $((n++)) "$s"
done | xargs -0 -n 2 -P $jobs bash -c 'one "$@"' _ | sort
echo "runs are in $work"
