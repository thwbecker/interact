#!/bin/bash
# gaps_grid.sh [dry]: two-state law matched to the slip law (dc1/dc2 0.2, b2/b = 1.25 - 1.5 a/b, possible
# for a/b 0.17 to 0.83), all grid sizes not yet in two_r0.2 or two_matched; jackie; small cases with the
# dense matrix (hmmvp does not load below about 500 cells on several ranks)
dry=${1-}
export OMP_NUM_THREADS=1 PATH=/tmp/rsf_solve_jackie:/home/twb/progs/src/petsc/build/bin:$PATH
cd /home/twb/progs/src/interact/strike_slip_networks/antiplane_2d
s="1 1.4 2 2.8 4 5.7 8 11 16 23 32 45 64 90 128 181 256 362 512"
one(){
 ab=$1; q=$2; xmax=$3; n=""
 for X in $s; do
  awk "BEGIN{exit !($X<=$xmax)}" || continue
  [ -d two_r0.2/si_two_b0.02_ab${ab}_X$X ] || [ -d two_matched/si_two_b0.02_ab${ab}_X$X ] || n="$n si_two_b0.02_ab${ab}_X$X"
 done
 c="python3 ./run_phase_diagram.py --plan grid --laws two --cmin 15.4 --c1min 10.3 --maxnp 6 --ncpus 90 --order small --dir two_grid"
 if [ "$dry" = dry ]; then $c --maxcells 60000 --gen_opts="--b2_b1 $q --rho 0.2" --only $n --dry; return; fi
 $c --maxcells 1500 --gen_opts="--b2_b1 $q --rho 0.2" --only $n > grid_$ab.s.log 2>&1
 $c --maxcells 40000 --rsf_opts="-use_hmatrix 4 -hmmvp_tol 1e-3" --gen_opts="--b2_b1 $q --rho 0.2" --only $n > grid_$ab.log 2>&1
}
one 0.2 19 512 &
one 0.3 4 362 &
one 0.4 1.857142857143 256 &
one 0.5 1 256 &
one 0.625 0.454545454545 181 &
one 0.75 0.142857142857 90 &
wait
echo GRIDDONE
