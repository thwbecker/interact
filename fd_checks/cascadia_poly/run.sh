#!/bin/bash
#
# Earthquake cycles on a 2-D Cascadia section, quasi-dynamic (QD) by default; with one more flag, -fd_mode 1,
# the same run with fully dynamic (FD) earthquakes. Two cases, both from PD13 (test_twod/cascadia/PD13_nosigma):
#   megathrust   the megathrust alone
#   splays       the same megathrust elements and the four splay faults
#
# usage, from the repository root: fully_dynamic/subduction2d/run_cascadia_case.sh case [rsf_solve options]
#   run_cascadia_case.sh megathrust                 QD
#   run_cascadia_case.sh megathrust -fd_mode 1      FD, nothing else changed
#   run_cascadia_case.sh splays
#   run_cascadia_case.sh splays -fd_mode 1
#   run_cascadia_case.sh splays geometry            write the input files only
# Any other option of rsf_solve can be added in the same way (rsf_solve.md, rsf_solve_fd.md).
#
# Output: outdir/case/geom (inputs), outdir/case/qd or outdir/case/fd_mpi (run.log has the command). When both are there:
#   python3 fully_dynamic/subduction2d/compare_runs_2d.py outdir/case qd fd_mpi
#   python3 fully_dynamic/subduction2d/plot_cascadia_compare.py outdir/case
# Figure of the two geometries: plot_cascadia_cases.py outdir
#
# Settings, plain assignments:
section=test_twod/cascadia/PD13_nosigma
h=250                             # element length, m
years=5000
nproc=12                          # MPI ranks, one thread each
outdir=fd_checks/cascadia_poly
bin=fd_checks/cascadia_poly/rsf_solve

root=`pwd`
case=$1
shift
case "$case" in
  megathrust) groups=0 ;;
  splays) groups=0,1,2,3,4 ;;
  *) echo "usage: $0 megathrust|splays [geometry | rsf_solve options, e.g. -fd_mode 1]" 1>&2; exit 1 ;;
esac
geom=`cd $section && ls geom_*.in`
g=$outdir/$case/geom
if [ ! -s $g/rsf_ab.in ]; then
  python3 fully_dynamic/subduction2d/coarsen_2d.py $section $g $h $geom $groups || exit 1
fi
[ "$1" = "geometry" ] && exit 0

name=qd
[[ " $* " == *" -fd_mode 1 "* ]] && name=fd_mpi
run=$outdir/$case/$name
[ -e $run ] && { echo "$0: $run exists, move it first" 1>&2; exit 1; }
mkdir -p $run
cd $run || exit 1
cmd="mpirun -np $nproc $root/$bin -geom_file ../geom/$geom -rsf_file ../geom/rsf_ab.in -rsf_dc_file ../geom/rsf_dc.in \
 -rsf_sigma_file ../geom/rsf_sigma.in -rsf_vpl_file ../geom/rsf_vpl.in -rsf_ic_file ../geom/rsf_ic.in \
 -state_law 1 -shear_modulus 3.0e10 -s_wave_speed 3464 -f0 0.6 -v0 1e-6 -vpl 1.2e-9 -calc_sigma_dot 1 \
 -vel_event 1e-3 -track_events 1 -ts_rk_type 3bs -rtol 1e-5 \
 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 -stop_time_yr $years $*"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
echo "$cmd" > run.log
s0=`date +%s`
nice -n 5 $cmd >> run.log 2>&1
rc=$?
echo "$case $name: rc $rc, wall $(( `date +%s` - s0 )) s, `hostname`, `md5sum < $root/$bin | cut -c1-8`, `date '+%F %H:%M'`" >> ../summary.txt
exit $rc
