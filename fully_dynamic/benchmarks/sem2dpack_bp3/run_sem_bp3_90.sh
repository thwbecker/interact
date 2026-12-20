#!/bin/sh
# BP3-FD at 90 degrees dip with sem2dpack (branch cycle_TP_ndof2), one-sided antisymmetric model;
# see HANDOFF_sem2dpack.md.
# usage: run_sem_bp3_90.sh [sem2dpack binary] [h0_km] [tend_yr] [eqmax] [outdir] [problem]
#   h0 0.4 (element size on the fault; ngll 5 gives about h0/4 node spacing), tend 1500,
#   eqmax 100 (stop after this many events), outdir sem_<problem>_h<h0>, problem bp3_90 (in-plane,
#   Par_bp3_90.inp), bp3_90_2s (in-plane with a two-sided fault, no symmetry reduction,
#   Par_bp3_90_2s.inp and mk_mesh_bp3_90_2s.py) or bp1 (antiplane, Par_bp1.inp: the same fault,
#   mesh and friction, a check of the set-up against BP1-FD)
# The quasi-static matrix is constant, so it is factored once (sparse LU, nested dissection);
# iterative solvers with the branch's defaults stall (see the handoff notes).
bin=${1-$HOME/sem2dpack/SRC/sem2dpack}
h0=${2-0.4}
tend=${3-1500}
eqmax=${4-100}
prob=${6-bp3_90}
out=${5-sem_${prob}_h$h0}
here=$(cd "$(dirname "$0")" && pwd)
[ -x "$bin" ] || { echo "sem2dpack binary $bin not found"; exit 1; }
mkdir -p $out
case $prob in
  *_2s) python3 $here/mk_mesh_bp3_90_2s.py $h0 400 400 1.15 20 $out/bp3_90.mesh2d || exit 1 ;;
  *) python3 $here/mk_mesh_bp3_90.py $h0 400 400 1.15 20 $out/bp3_90.mesh2d || exit 1 ;;
esac
ttot=$(python3 -c "print('%.6e' % ($tend*3.15576e7))" | sed 's/e/d/')
sed -e "s#MESHFILE#bp3_90.mesh2d#" -e "s#TTOTAL#$ttot#" -e "s#EQMAX#$eqmax#" \
    -e "s#verbose='1111'#verbose='0001'#" -e "s#itInfo = 2000#itInfo = 1000#" $here/Par_$prob.inp > $out/Par.inp
cd $out && $bin Par.inp -ksp_type preonly -pc_type lu -pc_factor_mat_ordering_type nd > run.log 2>&1
echo "sem2dpack: rc $?"
python3 $here/sem_events.py .
