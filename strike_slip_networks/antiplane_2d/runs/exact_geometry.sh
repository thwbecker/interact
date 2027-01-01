#!/bin/bash
#
# exact_geometry.sh [-o options] top cores ranks run ...: repeat runs with the cells of geom.in given to all digits, everything else as in the run (friction,
# start, options, length), in top/<run>. Until 2026-12-30 gen_antiplane.py wrote 9 digits, which leaves gaps between the cells
#
#   -o options   further options of rsf_solve in one argument, e.g. -o "-ts_rk_type 3bs -rtol 1e-5" for the time steps of the runs before 2026-12-31
#
options=""
if [ "$1" = -o ]; then
    options=$2
    shift 2
fi
export options
top=$1 cores=$2 ranks=$3
shift 3
. "$(dirname "$0")/common.sh"

repeat() {
    # top ranks run
    local new=$1/$3 old=$3
    tail -n 1 $new/rsf_solve.log 2> /dev/null | grep -q '^wall' && return
    mkdir -p $new
    cp $old/{rsf.dat,ic.in,run.opts,stations.in,params.txt} $new/ || return
    [ -f $old/law.in ] && cp $old/law.in $new/
    python3 - $old/geom.in $new/geom.in <<'PY' || return
import sys
import numpy as np
g = np.loadtxt(sys.argv[1])
n = len(g)
size = -2 * g[-1, 1] / (2 * n - 1)                          # equal cells from the surface down, without gaps
z = (np.arange(n) + 0.5) * size
if np.abs(z + g[:, 1]).max() > 1e-5 * size * n or np.abs(g[:, 5] - size / 2).max() > 1e-6 * size:
    sys.exit("cells of %s are not equal" % sys.argv[1])
with open(sys.argv[2], "w") as f:
    for x in z:
        f.write("0 %.17e 0 0 -90 %.17e 0 0\n" % (-x, size / 2))
PY
    # number of recurrence estimates of the old run
    run_case $new $(awk -v t="$(awk '!/#/ {t = $3} END {print t}' $old/rsf_monitor.dat)" \
        '{for (i = 1; i < NF; i++) if ($i == "t_est_yr") {print t / $(i + 1); exit}}' $old/params.txt) $2 $options < /dev/null
}
export -f repeat
printf '%s\n' "$@" | xargs -P $((cores / ranks)) -I{} bash -c 'repeat "$@"' _ $top $ranks {}
