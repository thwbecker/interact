#!/bin/bash
# gaps_aging_grid.sh [dry]: aging-law grid with 15.4 cells per min(L_inf, L_b), as the slip law (knox)
dry=${1-}
export LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/ PATH=/tmp/rsf_solve_knox:/home/twb/progs/src/petsc/build/bin:$PATH OMP_NUM_THREADS=1
cd /home/twb/progs/src/interact/strike_slip_networks/antiplane_2d
n=""
for d in slip_space/si_aging_b0.02_*; do
 b=$(basename $d)
 case $b in *failed*) continue;; esac
 [ -d slip_conv/$b ] || n="$n $b"
done
c="python3 ./run_phase_diagram.py --plan grid --laws aging --cmin 15.4 --maxnp 6 --ncpus 58 --order small --dir aging_half"
if [ "$dry" = dry ]; then $c --maxcells 60000 --only $n --dry; exit; fi
$c --maxcells 1500 --only $n > aging_half.s.log 2>&1
$c --maxcells 60000 --rsf_opts="-use_hmatrix 4 -hmmvp_tol 1e-3" --only $n > aging_half.log 2>&1
echo AGINGGRIDDONE
