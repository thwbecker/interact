#!/bin/bash
# All runs and comparisons for the question whether rsf_solve's in-plane FD events are too small
# (BP3-FD at 90 degrees against sem2dpack; see HANDOFF_sem2dpack.md). Run from the repository
# root after make bin/rsf_solve; results in fd_checks/sem2dpack_bp3/summary.txt (and figures and
# sem2dpack runs there; the rsf_solve runs are in fd_checks/bp3 and fd_checks/orient2d).
#
# usage: fully_dynamic/benchmarks/sem2dpack_bp3/run_fd_checks.sh [sem2dpack binary] [threads]
#   sem2dpack binary: default ~/progs/src/sem2dpack/SRC/sem2dpack (cycle branch, with
#   sem2dpack_petsc_ge322.patch for PETSc >= 3.22); threads: OpenMP threads for each rsf_solve
#   run (default 16; three rsf_solve and three sem2dpack runs go at the same time).
#
# Runs (each skipped if its result is already there):
#   rsf_solve  BP3 90 degrees, 50 m, QD and FD to 300 yr      -> fd_checks/bp3/bp3_thrust_90_dz50_fix
#   rsf_solve  BP1 (antiplane, same friction), 50 m, QD and FD -> fd_checks/orient2d/orient2d_ss90_dz50
#   sem2dpack  BP3 90 degrees, one-sided, h0 0.2 km, 300 yr   -> fd_checks/sem2dpack_bp3/sem_bp3_90_h0.2
#   sem2dpack  BP3 90 degrees, two-sided, h0 0.2 km, 300 yr   -> fd_checks/sem2dpack_bp3/sem_bp3_90_2s_h0.2
#   sem2dpack  BP1, one-sided, h0 0.2 km, 600 yr              -> fd_checks/sem2dpack_bp3/sem_bp1_h0.2
# Comparisons: first event, slip at fixed depths (cmp_event1.py), event lists of all runs.
sem=${1-$HOME/progs/src/sem2dpack/SRC/sem2dpack}
nt=${2-16}
B=fully_dynamic/benchmarks
S=$B/sem2dpack_bp3
[ -x bin/rsf_solve ] || { echo "run from the repository root (bin/rsf_solve not found)"; exit 1; }
[ -x "$sem" ] || { echo "sem2dpack binary $sem not found"; exit 1; }
F=fd_checks/sem2dpack_bp3                   # sem2dpack runs, logs, summary and figures
R3=fd_checks/bp3/bp3_thrust_90_dz50_fix     # rsf_solve BP3 run (written by run_bp3.sh)
R1=fd_checks/orient2d/orient2d_ss90_dz50    # rsf_solve BP1 run (written by run_orient2d.sh)
mkdir -p $F
top=`pwd`
log=$F/run.log
echo "run_fd_checks `date`" > $log

have_phase() {                  # $1: run directory with fd/run.log
  grep -q 'rsf_fd: phase 2:' $1/fd/run.log 2>/dev/null
}
have_sem() {                    # $1: sem2dpack run directory
  [ -s $1/Flt05_sem2d.dat ] && grep -q 'rc 0' $1.log 2>/dev/null
}

# rsf_solve runs, in the background
parts=""
[ -s $R3/qd/rsf_series.bin ] || parts="q"
have_phase $R3 || parts="$parts f"
if [ -n "$parts" ]; then
  OMP_NUM_THREADS=$nt $B/run_bp3.sh 90 thrust 50 300 "$parts" "" fix > $F/bp3_dz50.log 2>&1 &
fi
if ! have_phase $R1; then
  OMP_NUM_THREADS=$nt $B/run_orient2d.sh ss90 50 600 > $F/bp1_dz50.log 2>&1 &
fi
# sem2dpack runs (serial each), in the background
cd $F
have_sem sem_bp3_90_h0.2    || $top/$S/run_sem_bp3_90.sh $sem 0.2 300 3 sem_bp3_90_h0.2 bp3_90 > sem_bp3_90_h0.2.log 2>&1 &
have_sem sem_bp3_90_2s_h0.2 || $top/$S/run_sem_bp3_90.sh $sem 0.2 300 3 sem_bp3_90_2s_h0.2 bp3_90_2s > sem_bp3_90_2s_h0.2.log 2>&1 &
have_sem sem_bp1_h0.2       || $top/$S/run_sem_bp3_90.sh $sem 0.2 600 5 sem_bp1_h0.2 bp1 > sem_bp1_h0.2.log 2>&1 &
cd $top
echo "`date`: waiting for the runs (logs in $F/)" | tee -a $log
wait
echo "`date`: runs done" | tee -a $log

# comparisons
out=$F/summary.txt
{
  echo "== run_fd_checks `date`"
  echo
  echo "== rsf_solve phases"
  grep -H 'rsf_fd: phase [12]:' $R3/fd/run.log $R1/fd/run.log | cut -c1-200
  echo
  echo "== rsf_solve BP3 90 degrees, 50 m: QD and FD events"
  python3 $B/bp3_summary.py $R3
  echo
  echo "== rsf_solve BP1 (antiplane), 50 m: QD against FD"
  python3 $B/orient2d_summary.py $R1 --skip 1
  for d in sem_bp3_90_h0.2 sem_bp3_90_2s_h0.2 sem_bp1_h0.2; do
    echo
    echo "== sem2dpack $d"
    python3 $S/sem_events.py $F/$d
  done
  echo
  echo "== first event, BP3 90 degrees: rsf_solve 50 m against sem2dpack one-sided"
  python3 $S/cmp_event1.py $R3 $F/sem_bp3_90_h0.2 $F/e1_bp3_1s.png
  echo
  echo "== first event, BP3 90 degrees: rsf_solve 50 m against sem2dpack two-sided"
  python3 $S/cmp_event1.py $R3 $F/sem_bp3_90_2s_h0.2 $F/e1_bp3_2s.png
  echo
  echo "== first event, BP1 (antiplane): rsf_solve 50 m against sem2dpack one-sided"
  python3 $S/cmp_event1.py $R1 $F/sem_bp1_h0.2 $F/e1_bp1.png
} > $out 2>&1
cat $out
