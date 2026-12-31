#!/bin/bash
#
# run_fd.sh [-q] [-n] recurrences jobs threads binary run[=source] ... [-- options of rsf_solve]
#
# Fully dynamic runs from the start, several at a time, in the current directory. A run is a directory a<a/b>_<W/L_inf>_c<8|15>v<vs_W>...
# with the input; if it is not there the input is copied from the directory source, or made by mkfd.py for the aging law (b 0.02, 7.7 or
# 15.4 cells, creeping part of vs_W W). A run with a log is not started again.
#
#   recurrences   length of the run in estimates of the recurrence time (15; long runs 45), or - for the time in <run>/stop_yr (fdfrom.py)
#   -q            first the quasi-dynamic run with the same input, <run>qd
#   -n            only make and check the input
#
# Example, three times as long with another binary:  run_fd.sh 45 4 8 /tmp/rsf_fd3_knox/rsf_solve new_a0.4_38_c15v1long=a0.4_38_c15v1
#
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build/lib/ PATH=/home/twb/progs/src/petsc/build/bin:$PATH
memory_kb=100000000             # limit for one process; the largest runs so far used 30 GB

make_input() {
    # run [source]
    local run=$1 source=$2 ab x tag
    [ -e $run ] && return 0
    if [ -n "$source" ]; then
        mkdir $run && cp $source/{geom.in,rsf.dat,ic.in,params.txt,run.opts,stations.in} $run/
        return
    fi
    IFS=_ read -r ab x tag <<< "${run#new_}"
    [[ $tag =~ ^c(8|15)v([0-9.]+) ]] || { echo "$run: no cells and vs_W in the name"; return 1; }
    local cells=7.7
    [ ${BASH_REMATCH[1]} = 15 ] && cells=15.4
    python3 $here/mkfd.py $x aging 0.02 ${ab#a} $cells $run --vs_W ${BASH_REMATCH[2]} 2> /dev/null
}

equal_cells() {
    # run: the code must find one segment; with unequal steps in depth, even from rounding, it finds hundreds and fills the memory
    awk 'NR == 2 {d = $2 - z} NR > 2 && ($2 - z - d) ^ 2 > (1e-8 * d) ^ 2 {bad = 1} {z = $2} END {exit bad}' $1/geom.in ||
        { echo "$1: cells are not equally spaced, make geom.in with mkfd.py"; return 1; }
}

start() {
    # run stop_yr [options]: run it unless there is a log
    local run=$1
    [ -e $run/rsf_solve.log ] && { echo "$run has a log, not started"; return; }
    $here/run1.sh $run $2 $binary 1 $threads "${@:3}"
    echo "$(date +%m-%d\ %H:%M) $run $(tail -n 1 $run/rsf_solve.log)"
}

one() {
    # run[=source] [options]
    local run=${1%%=*} source="" stop n
    [[ $1 == *=* ]] && source=${1#*=}
    shift
    make_input $run $source && equal_cells $run || return 1
    n=$(wc -l < $run/geom.in)
    if [ $recurrences = - ]; then
        stop=$(cat $run/stop_yr)
    else
        stop=$(awk -v n=$recurrences '{for (i = 1; i < NF; i++) if ($i == "t_est_yr") printf "%.10g", n * $(i + 1)}' $run/params.txt)
    fi
    echo "$run: $n cells, $stop yr"
    [ $check_only = 1 ] && return
    if [ $twin = 1 ]; then
        make_input ${run}qd $run
        start ${run}qd $stop
    fi
    start $run $stop -fd_mode 1 -fd_lmax $((15 * n / 2)) "$@"
}

twin=0
check_only=0
while getopts qn option; do
    case $option in
        q) twin=1 ;;
        n) check_only=1 ;;
        *) exit 1 ;;
    esac
done
shift $((OPTIND - 1))
[ $# -ge 5 ] || { sed -n '3,15s/^# \{0,1\}//p' "${BASH_SOURCE[0]}"; exit 1; }
recurrences=$1 jobs=$2 threads=$3 binary=$4
shift 4
runs=()
while [ $# -gt 0 ] && [ "$1" != -- ]; do
    runs+=("$1")
    shift
done
[ "${1-}" = -- ] && shift
export here threads binary recurrences twin check_only
export -f make_input equal_cells start one
ulimit -v $memory_kb
printf '%s\n' "${runs[@]}" | xargs -P $jobs -I{} bash -c 'one "$@"' run_fd.sh {} "$@"
echo "$(date +%m-%d\ %H:%M) all done"
