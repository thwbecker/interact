#!/bin/bash
# mixed_law.sh [dry]: different evolution laws in the locked and in the creeping part (gen_antiplane.py --vs_law, rsf_solve
# -state_law_file), with the sizes, cells and a - b of creep_test.sh and creep_test2.sh, which have one law (jackie)
#   mixed_as_<a - b>: aging law in the locked part, slip law in the creeping part, all a/b
#   mixed_sa_<a - b>: slip law in the locked part, aging law in the creeping part, a/b 0.5
# Partial ruptures: more than 1.05 events per full rupture, as in the maps.
dry=${1-}
export PATH=/tmp/rsf_solve_law:/home/twb/progs/src/petsc/build/bin:$PATH OMP_NUM_THREADS=1
cd "$(dirname "$0")/.." || exit 1
c="python3 ./run_phase_diagram.py --cmin 15.4 --ncpus 90"
[ "$dry" = dry ] && c="$c --dry"
h="-use_hmatrix 4 -hmmvp_tol 1e-3"
xa="4.8 5.7 6.7 8 9.5 11 13.5 16 19 23 27 32 38 45 54"
only=""
for x in 64 90 128 152 181 215 256; do only="$only si_slip_b0.02_ab0.5_X$x"; done
for v in 0.005 0.0015 0.015; do
    $c --laws slip --x 64 90 128 152 181 215 256 --cycles 12 --maxcells 12000 --maxnp 8 --order small --dir mixed_sa_$v --gen_opts="--vs_ab $v --vs_law aging" --rsf_opts="$h" --only $only > mixed_sa_$v.log 2>&1 &
    sleep 5
done
for v in 0.005 0.0015 0.015; do
    # the sets one next to the other, they share the cores
    (
        $c --laws aging --x $xa --maxcells 1500 --maxnp 4 --order small --dir mixed_as_$v --gen_opts="--vs_ab $v --vs_law slip" > mixed_as_$v.s.log 2>&1
        $c --laws aging --x $xa --maxcells 9000 --maxnp 6 --order small --dir mixed_as_$v --gen_opts="--vs_ab $v --vs_law slip" --rsf_opts="$h" > mixed_as_$v.log 2>&1
    ) &
    sleep 5
done
wait
echo MIXED_LAW_DONE
