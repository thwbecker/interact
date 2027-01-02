#!/bin/bash
#
# wuchen_models.sh [cores] [recurrences] [rsf_solve] [directory]: Wu & Chen (2014) in a whole space, aging law, at the sizes of their Fig. 9 and with a and b of
# their models A to E. Results in <directory>/b<b>_ab<a/b>_X<W/hc>_c<cells per hc>_t<time step tolerance>_s<seed>a<amplitude of the start>.
#
# This fault amplifies any error (accuracy/README.md): dense matrix, cells with exact coordinates (gen_antiplane.py), 5dp with 1e-12. Events above
# 0.01 m/s as in the paper. f0 is 0.3, as in the first set (wuchen_models), which was made with an rsf_solve that refused f0/a = 600 of the models D and E; the
# result does not depend on it any more (tested at W/hc 31.5, accuracy/README.md). Starts: two random disturbances of the plate rate by 0.1 percent and one by
# 50 percent; finer cells for one of them.
#
cores=${1-24}
recurrences=${2-20}
export program=${3-/home/twb/progs/src/interact/bin/rsf_solve}
export directory=${4-wuchen_models}
. "$(dirname "$0")/common.sh"
export PATH=$(dirname $program):$PATH

one_run() {
    # b a/b W/hc cells_per_hc seed amplitude tolerance ranks recurrences
    local name=$directory/b$1_ab$2_X$3_c$4_t$7_s$5a$6
    python3 -c 'import sys, antiplane; sys.exit(not antiplane.run_finished(sys.argv[1]))' $name && return
    python3 gen_antiplane.py wuchen $3 --b $1 --a_over_b $2 --chc $4 --seed $5 --ic_amp $6 --f0 0.3 --out $name > /dev/null || return
    run_case $name $9 $8 -use_hmatrix 0 -rtol $7 -vel_event 0.01 < /dev/null
}
export -f one_run

cases() {
    # b a/b W/hc cells_per_hc seed amplitude tolerance
    local x start
    for start in "1 1e-3" "2 1e-3" "1 0.5"; do
        for x in 8.6 22 31.5 42 50 63 75 90 105; do echo 0.016 0.5 $x 20 $start 1e-12; done     # A
        for x in 63 83.8 125.7; do echo 0.020 0.6 $x 20 $start 1e-12; done                      # B
        echo 0.019 0.789474 112 20 $start 1e-12                                                 # C
        for x in 31.5 40 50; do echo 0.004 0.25 $x 20 $start 1e-12; done                        # D
        for x in 42.7 60; do echo 0.003 0.333333 $x 20 $start 1e-12; done                       # E
    done
    for x in 22 31.5 50 63; do echo 0.016 0.5 $x 50 1 1e-3 1e-12; done
}

mkdir -p $directory
ranks=2
cases | awk -v r=$ranks -v n=$recurrences '{print $3 * $4, $0, r, n}' | sort -g | cut -d' ' -f2- |
    xargs -P $((cores / ranks)) -L 1 bash -c 'one_run "$@"' _
echo WUCHEN_MODELS_DONE
