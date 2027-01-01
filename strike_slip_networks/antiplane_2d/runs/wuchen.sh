#!/bin/bash
#
# wuchen.sh [cores] [recurrences]: setup of Wu & Chen (2014) in a whole space, aging law, for bench_wuchen.py. Results in
# wuchen_starts/ab<a/b>_X<W/hc>_c<cells per hc>_t<time step tolerance>_s<seed>a<amplitude of the start>, events above 0.01 m/s as in the paper.
#
# This fault amplifies any error (accuracy/README.md), so that each size is run with a tight tolerance (5dp, 1e-10; matrix dense up to 1500
# cells, hmmvp 1e-11 above) and from several starts: random disturbances of the plate rate by 0.1 and by 50 percent. Finer cells at b/a 2.
#
cores=${1-24}
recurrences=${2-20}
. "$(dirname "$0")/common.sh"

one_run() {
    # a/b W/hc cells_per_hc tolerance seed amplitude ranks recurrences
    local name=wuchen_starts/ab$1_X$2_c$3_t$4_s$5a$6
    tail -n 1 $name/rsf_solve.log 2> /dev/null | grep -q '^wall' && return      # finished
    python3 gen_antiplane.py wuchen $2 --a_over_b $1 --chc $3 --seed $5 --ic_amp $6 --out $name > /dev/null || return
    run_case $name $8 $7 -hmmvp_tol 1e-11 -rtol $4 -vel_event 0.01 < /dev/null
}
export -f one_run

cases() {
    # a/b W/hc cells tolerance seed amplitude
    local x seed amp
    for seed in 1 2 3; do
        for amp in 1e-3 0.5; do
            for x in 8.6 22 31.5 42 50 63 90 105; do echo 0.5 $x 20 1e-10 $seed $amp; done
        done
    done
    for amp in 1e-3 0.5; do
        for x in 22 31.5 42 50 63; do echo 0.5 $x 50 1e-10 1 $amp; done
        for x in 22 31.5 42; do echo 0.5 $x 100 1e-10 1 $amp; done
        for x in 11 16 22 31.5 45 63; do echo 0.333333 $x 20 1e-10 1 $amp; done
        for x in 22 45 63 90 132 180; do echo 0.75 $x 20 1e-10 1 $amp; done
    done
}

mkdir -p wuchen_starts
ranks=2
cases | awk -v r=$ranks -v n=$recurrences '{print $2 * $3, $0, r, n}' | sort -g | cut -d' ' -f2- |
    xargs -P $((cores / ranks)) -L 1 bash -c 'one_run "$@"' _
echo WUCHEN_DONE
