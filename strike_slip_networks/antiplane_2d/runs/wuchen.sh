#!/bin/bash
#
# wuchen.sh [cores] [recurrences]: setup of Wu & Chen (2014) in a whole space, aging law, for bench_wuchen.py. Results in
# wuchen/ab<a/b>_X<W/hc>_c<cells per hc>_t<time step tolerance>[_<change>], events above 0.01 m/s as in the paper.
#
# standard: 20 cells per hc and tolerance 1e-5; fine: 50 and 1e-7 (the paper has 10 to 170 cells and 1e-6 to 1e-9). Single changes at
# b/a 2: half-space with the fault 50 W deep, tolerance, cells, other random start (seed), stronger perturbation of the start (amp)
#
cores=${1-40}
recurrences=${2-40}
. "$(dirname "$0")/common.sh"

one_run() {
    # a/b W/hc cells_per_hc tolerance change ranks recurrences
    local change=$5 name=wuchen/ab$1_X$2_c$3_t$4 gen=""
    [ $change != none ] && name=${name}_$change
    case $change in
        deep) gen="--depth_W 50" ;;
        seed) gen="--seed 2" ;;
        amp) gen="--ic_amp 0.5" ;;
    esac
    tail -n 1 $name/rsf_solve.log 2> /dev/null | grep -q '^wall' && return      # finished
    python3 gen_antiplane.py wuchen $2 --a_over_b $1 --chc $3 $gen --out $name > /dev/null || return
    run_case $name $7 $6 -rtol $4 -vel_event 0.01 < /dev/null
}
export -f one_run

cases() {
    # a/b W/hc cells tolerance change
    for x in 8.6 22 31.5 42 50 63 90 105; do
        echo 0.5 $x 20 1e-5 none
        echo 0.5 $x 50 1e-7 none
    done
    for x in 11 16 22 31.5 45 63; do
        echo 0.333333 $x 20 1e-5 none
        echo 0.333333 $x 50 1e-7 none
    done
    for x in 22 45 63 90 132 180; do
        echo 0.75 $x 20 1e-5 none
        echo 0.75 $x 50 1e-7 none
    done
    for x in 22 31.5 42; do
        echo 0.5 $x 20 1e-5 deep
        echo 0.5 $x 20 1e-7 none
        echo 0.5 $x 50 1e-5 none
        echo 0.5 $x 20 1e-5 seed
        echo 0.5 $x 20 1e-5 amp
    done
}

mkdir -p wuchen
ranks=4
cases | awk -v r=$ranks -v n=$recurrences '{print $2 * $3, $0, r, n}' | sort -g | cut -d' ' -f2- |
    xargs -P $((cores / ranks)) -L 1 bash -c 'one_run "$@"' _
