#!/bin/bash
# One run of a 2-D section with rsf_solve, quasi-dynamic or with dynamic phases, which continues by itself after a stop:
# if its directory holds a checkpoint, the run goes on from there (bit by bit the same as without the stop, rsf_solve.md),
# also to a later end time. For Cascadia sections with the parameters of docs/cascadia_2d_qd_fd.md.
#
# usage: run_case.sh [-b binary] [-c s] [-m GB] [-l log] ranks casedir name years [rsf_solve options]
#   casedir/geom   input files: geom_*.in, rsf_ab.in, rsf_dc.in, rsf_sigma.in, rsf_vpl.in, rsf_ic.in and, if there,
#                  rsf_stress_rate.in (written by coarsen_2d.py, make_active_splays.py, start_state.py)
#   casedir/name   output; run.log starts with the command
#   years          end of the run; options are added at the end and win over the ones set here
#   -b binary      program (default bin/rsf_solve of the repository); give a private copy for runs of days
#   -c s           wall clock between checkpoints (default 1800; one is written after each dynamic phase in any case)
#   -m GB          stop the run if less memory than this is left on the machine (default 0: no check)
#   -l log         file to which one line with the return code and wall time is added (default casedir/../log)
# QD:  run_case.sh 8 fd_checks/cascadia_active/r_g250_h125 qd 20000
# FD:  run_case.sh 24 fd_checks/cascadia_active/r_g250_h125 fd_mpi 6000 -fd_mode 1
root=$(cd "$(dirname "$0")/../.." && pwd)
bin=$root/bin/rsf_solve; wall=1800; mem=0; log=""
while getopts b:c:m:l: o; do
  case $o in
    b) bin=$(readlink -f "$OPTARG") ;;
    c) wall=$OPTARG ;;
    m) mem=$OPTARG ;;
    l) log=$(readlink -f "$OPTARG") ;;
    *) exit 1 ;;
  esac
done
shift $((OPTIND - 1))
[ $# -ge 4 ] || { echo "usage: run_case.sh [-b binary] [-c s] [-m GB] [-l log] ranks casedir name years [options]"; exit 1; }
n=$1; d=$(readlink -f "$2"); r=$3; years=$4; shift 4
[ -x "$bin" ] || { echo "run_case.sh: no program $bin"; exit 1; }
geom=$(ls "$d"/geom/geom_*.in 2>/dev/null | head -1)
[ -s "$geom" ] || { echo "run_case.sh: no $d/geom/geom_*.in"; exit 1; }
[ -n "$log" ] || log=$(dirname "$d")/log
mkdir -p "$d/$r"; cd "$d/$r" || exit 1
opt="-geom_file ../geom/$(basename "$geom") -rsf_file ../geom/rsf_ab.in -rsf_dc_file ../geom/rsf_dc.in -rsf_sigma_file ../geom/rsf_sigma.in"
opt="$opt -rsf_vpl_file ../geom/rsf_vpl.in -rsf_ic_file ../geom/rsf_ic.in"
[ -s ../geom/rsf_stress_rate.in ] && opt="$opt -rsf_stress_rate_file ../geom/rsf_stress_rate.in"
opt="$opt -state_law 1 -shear_modulus 3.0e10 -s_wave_speed 3464 -f0 0.6 -v0 1e-6 -vpl 1.2e-9 -calc_sigma_dot 1 -sigma_floor 1e6"
opt="$opt -ts_rk_type 3bs -rtol 1e-5 -track_events 1 -vel_event 1e-3 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 -rsf_series_stride 20 -rdx_monitor 1e-3"
opt="$opt -rsf_checkpoint_wall $wall -stop_time_yr $years"
if [ -s rsf_checkpoint.bin ]; then
  opt="$opt -rsf_restart rsf_checkpoint.bin"
elif [ -s run.log ]; then
  echo "run_case.sh: $d/$r holds a run without checkpoint; remove or rename it first"; exit 1
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1	# one thread per MPI rank
s=$(date +%s)
echo "mpirun -np $n $bin $opt $*" >> run.log
nice -n 5 mpirun -np "$n" "$bin" $opt "$@" >> run.log 2>&1 &
p=$!
while [ "$mem" -gt 0 ] && kill -0 $p 2>/dev/null; do
  free=$(awk '/MemAvailable/{print int($2/1e6)}' /proc/meminfo)
  if [ "$free" -lt "$mem" ]; then
    echo "$(basename "$d") $r stopped: $free GB left on $(hostname)" >> "$log"
    kill -TERM $p
  fi
  sleep 60
done
wait $p; rc=$?
echo "$(basename "$d") $r rc $rc wall $(($(date +%s) - s)) s $(hostname) $(date '+%F %H:%M')" >> "$log"
exit $rc
