#!/bin/bash
# start_states.sh set [binary_directory] [cores] [dry]: runs next to the onsets that start from the state of another run instead of steady state
# (map_state.py), one line per run in start_states.txt; runs whose directory exists are left alone. Evaluated by start_table.py.
#   one_*  same law in the locked and the creeping part (start_states/)
#     below    largest size with full ruptures only, from an alternating run (before: state before a partial rupture)
#     above    smallest size with partial ruptures, from a run with full ruptures only
#     fine     two slip-law cases of "below" with 30.8 cells
#     both     a/b 0.625: longer, finer cells, next size
#     creep    both sides of the onsets with a - b 0.015 and 0.0015 in the creeping part
#     next     where both sequences exist next to an onset: next size, finer cells, longer
#     cells, fine_all   both sides of the aging-law onsets with 30.8 cells
#   two_*  aging law in the locked, slip law in the creeping part (mixed_start/): start, onsets, next, fine_all likewise;
#          needs an rsf_solve with -state_law_file
set=${1:?"set, see start_states.txt"}
bin=${2-/tmp/rsf_solve_jackie}
cores=${3-30}
dry=${4-}
export PATH=$bin:$PATH
source "$(dirname "$0")/common.sh"

one_run() {
    # fields of a line of start_states.txt
    local dir=$2 from=$3 size=$4 cells=$5 recurrences=$6 ranks=$7 state=${8#-}
    [ -e $dir ] && return
    mkdir -p "$(dirname $dir)"
    if [ $size = source ]; then
        mkdir $dir
        for f in geom.in rsf.dat ic.in law.in params.txt run.opts stations.in; do
            [ -e $from/$f ] && cp $from/$f $dir/
        done
        run_case $dir $recurrences $ranks -rsf_series_file series.bin -rsf_series_stride 20 -rsf_series_vdense 1e-3 -rsf_series_dt_yr 0.01
    else
        python3 map_state.py $from $size $cells $dir 1 $state 2> $dir.err | tail -n 1 > $dir.src
        run_case $dir $recurrences $ranks
    fi
}
export -f one_run

lines=$(awk -v s=$set '$1 == s' runs/start_states.txt)
[ -n "$lines" ] || { echo "$0: no set $set in start_states.txt"; exit 1; }
if [ "$dry" = dry ]; then
    echo "$lines"
    exit
fi
ranks=$(echo "$lines" | awk '$7 > n {n = $7} END {print n}')
jobs=$((cores / ranks > 0 ? cores / ranks : 1))
# the sources first, as the other runs start from them
echo "$lines" | awk '$4 == "source"' | xargs -r -P $jobs -L 1 bash -c 'one_run "$@"' _
echo "$lines" | awk '$4 != "source"' | xargs -r -P $jobs -L 1 bash -c 'one_run "$@"' _
echo START_STATES_DONE $set
