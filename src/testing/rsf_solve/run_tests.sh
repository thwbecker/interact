#!/bin/sh
# Tests of the fully dynamic extension of rsf_solve (src/rsf_solve/fd*.c, rsf_fd.c; plan and
# results in fully_dynamic/docs/fd_plan.md). Run from the repository root after
#   make rsf_testing bin/rsf_solve
# usage: src/testing/rsf_solve/run_tests.sh [tiers] [MPI launch command]
#   tiers, comma separated (default unit,ruptures):
#     unit     the C modules against the prototype and exact references (about 3 minutes)
#     ruptures 2-D and 3-D ruptures of the test drivers fd_dynamic and fd3d_test against the
#              prototype and earlier values (about 10 minutes)
#     rsf      rsf_solve end to end (e2e/*.sh: static gates, cycles, 2-D half plane, 3-D
#              planes and surfaces; about 30 minutes on one core)
#     mpi      identical results on 1, 2, 3 and 4 MPI ranks (3-D marcher, dense couplings,
#              2-D faults; 30 minutes or more on one core)
#     all      all of them
#   MPI launch command: e.g. "mpirun", "mpiexec", "srun"; default the first of mpirun,
#   mpirun --oversubscribe, mpirun --allow-run-as-root --oversubscribe that starts 4 ranks
# Scratch output: fd_checks/tests/fd_dynamic (the e2e scripts: fd_checks/tests/<name>).
# Optional libraries for some checks (skipped without them): TDD_LIB, Crouch and Starfield's
# 2-D kernels for the Python checkers (default /tmp/tdd/libtdd.so; build:
#   gfortran -O2 -fPIC -shared -cpp -Isrc/includes -DUSE_DOUBLE_PRECISION src/green/tdd_coeff.F -o /tmp/tdd/libtdd.so)
# Prints one line per check (PASS, FAIL or SKIP, wall seconds, the check's own last line) and a
# summary; returns non-zero if any check failed. The prototype tests are separate:
# fully_dynamic/proto/tests/run_proto_tests.sh.
d=src/testing/rsf_solve
R=`pwd`                    # the repository root (the script is run from there)
tmp=fd_checks/tests/fd_dynamic   # scratch directory of the checks (the e2e scripts use fd_checks/tests/<name>)
tiers=${1-unit,ruptures}
mpi=${2-}
npass=0
nfail=0
nskip=0
failed=""
t_start=`date +%s`
mkdir -p $tmp

# result name status detail: status 0 PASS, 1 FAIL, 2 SKIP
result() {
  case $2 in
    0) npass=$((npass + 1)); tag="PASS";;
    2) nskip=$((nskip + 1)); tag="SKIP";;
    *) nfail=$((nfail + 1)); tag="FAIL"; failed="$failed
  $1";;
  esac
  printf "%-4s %-58s %s\n" "$tag" "$1" "$3"
}

# check name command: runs the command (a string, in $tmp) and reports its exit status with the
# wall time and the last line of its output; a last line containing FAIL counts as failed too
check() {
  name=$1
  shift
  t0=`date +%s`
  ( cd $tmp && eval "$*" ) > $tmp/check.out 2>&1
  st=$?
  last=`grep -v '^ *$' $tmp/check.out | tail -1 | cut -c1-90`
  echo "$last" | grep -q FAIL && st=1
  result "$name" $st "($((`date +%s` - t0)) s) $last"
}

# skip name reason
skip() {
  result "$1" 2 "($2)"
}

want() {
  case ",$tiers," in
    *",$1,"*|*",all,"*) return 0;;
  esac
  return 1
}

have_python() {
  command -v python3 > /dev/null 2>&1
}

have_tdd() {
  have_python && [ -s ${TDD_LIB-/tmp/tdd/libtdd.so} ]
}

# fsrup_check name sense top_ref mid_ref bot_ref fault_top [options]: the 2-D half-plane rupture of
# fd_dynamic fsrup, |slip| top / middle / bottom within 1 cm of the reference values
fsrup_check() {
  name=$1
  t0=`date +%s`
  ( cd $tmp && $R/bin/fd_dynamic fsrup $2 1 3000 200 $6 3 30 $7 ) > $tmp/fsrup.out 2>/dev/null
  msg=`awk -v t=$3 -v m=$4 -v b=$5 '{for(i=1;i<=NF;i++) if($i=="bottom"){top=$(i+1); mid=$(i+3); bot=$(i+5)}}
       END {if(top == ""){print "no result"; exit 1}
            d=0; e=top-t; if(e<0)e=-e; if(e>d)d=e; e=mid-m; if(e<0)e=-e; if(e>d)d=e; e=bot-b; if(e<0)e=-e; if(e>d)d=e;
            print "slip " top " / " mid " / " bot " m, largest difference " d " m"; if(d>0.01) exit 1}' $tmp/fsrup.out`
  result "$name" $? "($((`date +%s` - t0)) s) $msg"
}

# fsrup_win_check name tol_m top_ref mid_ref bot_ref [options]: the vertical in-plane fault of 15 km
# from the free surface (100 m, 30 s, fd_dynamic fsrup), |slip| top / middle / bottom within tol_m
# usage: name tolerance top middle bottom options [fsrup arguments]
fsrup_win_check() {
  name=$1
  t0=`date +%s`
  ( cd $tmp && $R/bin/fd_dynamic fsrup ${7:-1 1 15000 100 0 30 90} $6 ) > $tmp/fsrup.out 2>/dev/null
  msg=`awk -v tl=$2 -v t=$3 -v m=$4 -v b=$5 '{for(i=1;i<=NF;i++) if($i=="bottom"){top=$(i+1); mid=$(i+3); bot=$(i+5)}}
       END {if(top == ""){print "no result"; exit 1}
            d=0; e=top-t; if(e<0)e=-e; if(e>d)d=e; e=mid-m; if(e<0)e=-e; if(e>d)d=e; e=bot-b; if(e<0)e=-e; if(e>d)d=e;
            print "slip " top " / " mid " / " bot " m, largest difference " d " m"; if(d>tl) exit 1}' $tmp/fsrup.out`
  result "$name" $? "($((`date +%s` - t0)) s) $msg"
}

# scec_check name tol file "col ref col ref ..." command: runs a SCEC case of fd_dynamic and compares the slip in the given columns of the last line of its
# station file (fully_dynamic/benchmarks/tpv_dip2d.py, tpv_branch2d.py) with a published solution, relative tolerance tol
scec_check() {
  name=$1
  t0=`date +%s`
  ( cd $tmp && rm -f $3 && eval "$5" ) > $tmp/scec.out 2>&1
  msg=`awk -v tl=$2 -v c="$4" '!/^#/ {for(i=1;i<=NF;i++) x[i]=$i; nr++}
       END {if(!nr){print "no result"; exit 1}
            n=split(c,a," "); w=0; for(i=1;i<n;i+=2){e=x[a[i]]/a[i+1]-1; if(e<0)e=-e; if(!(e<=w))w=e}
            printf "largest difference in slip %.2f percent (%g allowed)\n", 100*w, 100*tl; if(!(w<=tl)) exit 1}' $tmp/$3`
  result "$name" $? "($((`date +%s` - t0)) s) $msg"
}

find_mpi() {
  if [ -z "$mpi" ] && command -v mpirun > /dev/null 2>&1; then
    for m in "mpirun" "mpirun --oversubscribe" "mpirun --allow-run-as-root --oversubscribe"; do
      if $m -np 4 true > /dev/null 2>&1; then
        mpi=$m
        break
      fi
    done
  fi
}

# ---------------------------------------------------------------------------------------------
if want unit; then
  echo "== unit: C modules against the prototype and exact references"
  check "FFT" "$R/bin/test_fd_fft"
  check "segments (polylines, element geometry)" "$R/bin/test_fd_segments"
  for f in $d/ref/ref_inplane_*.txt $d/ref/ref_antiplane_*.txt; do
    check "2-D tables `basename $f .txt | sed 's/ref_//'`" "$R/bin/test_fd_tables $R/$f"
  done
  # the coupled rate-and-state solve of the dynamic phase, slip in both directions (2026-11-18)
  check "rate and state solve, Newton" "$R/bin/test_fd_rsf"
  check "rate and state solve, elementwise fallback" "$R/bin/test_fd_rsf -tfr_maxit 1"
  # reflected half-plane waves of element pairs against an exact integral, before and beyond the critical angle (head wave, 2026-12-23)
  check "half plane reflected waves against the exact integral" "$R/bin/test_fd_hplap"
  if have_python; then
    # reflected half-plane stresses by DWN (fd_plan.md M10) against the prototype
    check "half plane DWN against the prototype" "python3 $R/$d/py/test_fd_hpdwn.py $R/bin/test_fd_hpdwn"
    # non-parallel 2-D pairs (fd_plan.md N1): dense tables for a kinked pair
    for a in 30 -45; do
      for m in 0 1; do
        check "dense 2-D pair, angle $a, mode $m" "$R/bin/test_fd_dense $a $m dense_${a}_${m}.txt -fd_ctol 0 > /dev/null && python3 $R/$d/py/test_fd_dense.py $a $m dense_${a}_${m}.txt"
      done
    done
  else
    skip "Python checkers (DWN, dense pairs)" "no python3"
  fi
  if have_tdd; then
    # batch reflected tables: DWN (M10) and Cagniard-de Hoop (M11) against the prototypes and
    # Crouch and Starfield
    check "half plane DWN batch tables" "$R/bin/test_fd_hpdwn_batch 4 250 500 40 > hpb.txt && python3 $R/$d/py/test_fd_hpdwn_batch.py hpb.txt"
    check "half plane Cagniard-de Hoop batch tables" "$R/bin/test_fd_hpdwn_batch 4 250 500 40 cdh -fd_hpcdh_every 1 > hpc.txt && $R/bin/test_fd_hpdwn_batch 4 250 500 40 cdh > hpc_a.txt && python3 $R/$d/py/test_fd_hpcdh.py hpc.txt hpc_a.txt"
    check "Cagniard-de Hoop tables of vertical segments finite" "$R/bin/test_fd_hpdwn_batch 16 50 20000 3000 cdh 90 > hpv.txt && ! grep -qi 'nan\|inf' hpv.txt"
  else
    skip "half plane batch tables (DWN, Cagniard-de Hoop)" "no TDD_LIB"
  fi
  # 3-D kernels, surface layer and surface stability, quasi-2-D limit, plane pairs
  check "3-D kernels" "$R/bin/fd3d_test kernels $R/$d/ref/ref_fd3d_kernels.txt"
  check "3-D surface layer" "$R/bin/fd3d_test layer $R/$d/ref/ref_fd3d_layer.txt"
  check "3-D surface layer (FFT)" "$R/bin/fd3d_test layer $R/$d/ref/ref_fd3d_layer.txt -fd3d_layer_fft 1"
  check "3-D virtual surface" "$R/bin/fd3d_test surf $R/$d/ref/ref_fd3d_surf.txt"
  check "3-D quasi-2-D limit" "$R/bin/fd3d_test q2d $R/$d/ref/ref_fd3d_q2d.txt"
  check "3-D parallel plane pair" "$R/bin/fd3d_test pair"
  check "3-D parallel plane pair (1)" "$R/bin/fd3d_test pair 1"
  # several 3-D planes of any orientation (G1): a fault split into two planes reproduces the
  # single plane (upright, dipping and turned), strike and dip slip; the dense coupling equals
  # the Toeplitz pair for parallel planes
  for c in "0 90 2 1" "35 -30 2 1" "0 90 2 2" "35 -30 2 2"; do
    check "3-D split planes ($c)" "$R/bin/fd3d_test multi $c"
  done
  check "3-D dense coupling against the Toeplitz pair" "$R/bin/fd3d_test multipair"
  # H6: the generic global-frame element response against the one-fault surface code, rotated
  check "3-D H6 frames" "$R/bin/fd3d_test h6frames"
  check "3-D H6 strips" "$R/bin/fd3d_test h6strips"
fi

# ---------------------------------------------------------------------------------------------
if want ruptures; then
  echo "== ruptures: test drivers against the prototype and earlier values"
  # TPV205-2D at 100 m against the prototype station series, direct and partitioned convolution
  for B in "" 16; do
    check "TPV205-2D (convolution ${B:-direct})" "$R/bin/fd_dynamic tpv205 100 12 $R/$d/ref/ref_tpv205_dx100.txt ${B:+-fd_conv_b $B}"
  done
  # Harris and Day case D, two segments with normal-stress coupling, both step senses
  for W in 500 -500; do
    ref=$d/ref/ref_hd_D_W`echo $W | sed 's/-/m/'`_dx100.txt
    check "Harris and Day D (W $W)" "$R/bin/fd_dynamic hd $W 100 8 $R/$ref -fd_conv_b 16"
  done
  # second-order marching (Stepper.enable_nl)
  check "Harris and Day D (W 500), second order" "$R/bin/fd_dynamic hd 500 100 8 $R/$d/ref/ref_hd_nl_W500_dx100.txt -fd_nl 1"
  check "TPV205-2D, second order" "$R/bin/fd_dynamic tpv205 100 12 $R/$d/ref/ref_tpv205_nl_dx100.txt -fd_nl 1"
  # 2-D in-plane half plane with exact kernels (M10, M11): spontaneous rupture on a 3 km fault
  # of 200 m dipping 30 degrees, buried (top 400 m) or reaching the surface, thrust and normal.
  # Cagniard-de Hoop tables (the default since 2026-11-22): within 1 cm of the values of
  # 2026-11-19. DWN tables (-fd_hp_method dwn, the reference): within 1 cm of the values of
  # 2026-11-05 at -fd_hpdwn_q 8 (the default q = 4 is 6 mm lower at the top of the thrust reaching
  # the surface). The thrust reaching the surface with Cagniard-de Hoop: reference DWN with -fd_hpdwn_q 16 (2026-12-24); the 15 mm at its bottom that were put down to
  # smoothed fronts before were the missing head wave.
  fsrup_check "half plane rupture CdH, buried thrust" -1 0.672 1.323 0.657 400 ""
  fsrup_check "half plane rupture CdH, buried normal" 1 0.229 0.916 0.563 400 ""
  fsrup_check "half plane rupture CdH, thrust to the surface" -1 2.304 2.085 0.899 0 ""
  fsrup_check "half plane rupture CdH, normal to the surface" 1 1.561 1.555 0.770 0 ""
  fsrup_check "half plane rupture DWN, buried thrust" -1 0.673 1.322 0.663 400 "-fd_hp_method dwn"
  fsrup_check "half plane rupture DWN, buried normal" 1 0.229 0.916 0.563 400 "-fd_hp_method dwn"
  fsrup_check "half plane rupture DWN, thrust to the surface" -1 2.305 2.087 0.898 0 "-fd_hp_method dwn"
  fsrup_check "half plane rupture DWN, normal to the surface" 1 1.562 1.555 0.773 0 "-fd_hp_method dwn"
  # the window tolerance of the cycles (-fd_tol 1e-2) in the half plane, against the full window
  # (10.046 / 7.739 / 1.147 m, within 0.4 percent of sem2dpack, fully_dynamic/benchmarks/
  # sem2dpack_rupture): before 2026-12-20 the window dropped the reflected waves of deep pairs (2.77 m
  # at the top) and, with that fixed, the tail of slow slip (8.97 m); with -fd_tail 1, 10.216 m; with
  # every lag of the reflected window kept (-fd_hp_keep 1, 2026-12-21) the full-window values
  fsrup_win_check "half plane rupture, window 1e-2 with tail" 0.03 10.046 7.739 1.147 "-fd_fsrup_tol 1e-2 -fd_tail 1"
  # the same for a 30 degree thrust from the surface (200 m, 20 s; every lag: 9.076 / 7.411 / 1.554 m):
  # 9.116 / 7.420 / 1.557 m; without -fd_hp_keep 9.633 / 8.067 / 1.608 m at -fd_tol 1e-3
  fsrup_win_check "half plane rupture, 30 degrees, window 1e-2" 0.08 9.076 7.411 1.554 "-fd_fsrup_tol 1e-2" "-1 1 15000 200 0 20 30"
  # a 10 degree thrust from the surface (6 km, 200 m, 8 s): the elements at the trace are nearer to their
  # images than they are long (cdh_entry_split, 2026-12-21; before, the top element's first lag was 600
  # times too large and it never slipped). Reference: DWN with -fd_hpdwn_q 16 (q 8: 6.584 / 4.806 / 1.236 m; the default 4 is not converged here: 6.661 / 4.889 / 1.292 m).
  # Before 2026-12-23, without the head wave: 6.519 / 4.771 / 1.218 m
  fsrup_win_check "half plane rupture, 10 degrees to the surface" 0.03 6.592 4.813 1.239 "" "-1 1 6000 200 0 8 10"
  # a megathrust and a splay: 30 degree thrust, 60 degree splay 7 km behind it, 9 km each, both to the surface; slip of the splay. sem2dpack 5.899 / 4.191 m at the top and the
  # middle (sem_fsrup_dip.py with kv2, 2026-12-24); the bottom element (nucleation, depends on the element size) is our own value at 200 m
  fsrup_win_check "half plane, 30 degree thrust and 60 degree splay" 0.12 5.899 4.191 1.278 "-fd_fsrup_second 7000 -fd_fsrup_dip2 60 -fd_fsrup_nuc 2400" "-1 1 9000 200 0 8 30"
  # SCEC TPV12-2D: 60 degree normal fault to the surface, normal stress evolving; slip at 8 s at 0, 1.5, 3, 4.5, 7.5, 12 km down dip against 6.25 m elements
  # (E. M. Dunham, public series dunham3): 200 m elements 0.2 to 0.7 percent, 100 m 0.0 to 0.2
  scec_check "SCEC TPV12-2D, dipping, evolving normal stress" 0.012 t12_scec.dat "2 18.461 6 18.899 10 19.490 14 19.964 18 20.181 22 15.502" "$R/bin/fd_dynamic fsrup 1 1 15000 200 0 8 60 -fd_fsrup_case tpv12 -fd_fsrup_out t12"
  # SCEC TPV14-2D: branch of 30 degrees that starts 100 m from the main fault; slip at 8 s, main fault -2, 2, 5, 9 km and branch 2, 5, 9 km, against SeisSol with the
  # same gap (public series pelties): 100 m elements up to 3.8 percent, 50 m up to 1.5
  scec_check "SCEC TPV14-2D, branch" 0.045 br14_scec.dat "2 6.217 6 5.236 10 4.895 14 3.738 18 1.489 22 2.195 26 2.521" "$R/bin/fd_dynamic branch 14 100 8 br14"
  # two parallel 60 degree normal faults 3 km apart (cross-fault half-plane tables; the second stops the
  # first): the second fault's slip, within 0.5 percent of sem2dpack in potency at 100 m
  fsrup_win_check "half plane, two faults, 60 degrees" 0.02 6.007 5.703 1.213 "-fd_fsrup_tol 1e-3 -fd_fsrup_second 3000 -fd_fsrup_nuc 2400" "1 1 15000 200 0 20 60"
  # 3-D: TPV3 (slip weakening) and TPV101 (rate and state, 6 s) at 500 m against the prototype
  check "3-D TPV3" "$R/bin/fd3d_test tpv3 500 $R/$d/ref/ref_tpv3_dx500.txt"
  check "3-D TPV101" "$R/bin/fd3d_test tpv101 500 $R/$d/ref/ref_tpv101_dx500.txt 6"
  # stability of the 3-D virtual surface per wavenumber (several minutes)
  check "3-D virtual surface stability" "$R/bin/fd3d_test surfstab 4"
  # 3-D mirror-image free surface against the explicit doubled fault
  check "3-D mirror surface" "$R/bin/fd3d_test mirror 500 6"
  check "3-D mirror surface, second order" "$R/bin/fd3d_test mirror 500 6 -fd3d_nl 1"
  # 3-D stepover smoke test: case-B strength, 500 m step, 500 m elements: segment 1 must rupture
  check "3-D stepover (segment 1 triggered)" "$R/bin/fd3d_test stepover -500 500 12 0.25 0.645 > so.out; grep -q 'segment 1 triggered' so.out && grep -q 'ruptured 2[0-9].[0-9] km (max slip 1.1' so.out && echo 'segment 1 triggered: PASS'"
  # several faults with one virtual surface (G3b): a dipping fault split along dip reproduces it
  for c in 1 2; do
    check "3-D several faults, one surface ($c)" "$R/bin/fd3d_test msurf $c 2"
  done
  # H6 check (1), short: two faults sharing a strike, partitioned strips against the several-fault
  # surface (G3b) on the same cells, prescribed slip (the full check: fd3d_test h6step 12)
  check "3-D H6 strips against the several-fault surface" "$R/bin/fd3d_test h6step 8 0"
  if have_python; then
    # D1: partitioned dense lag tables against all lags, TPV14 at 1 km over 10 s, exact dumps
    # within 1e-7 relative; H8: band block-Jacobi strip solve against dense LU within 1e-10
    check "3-D TPV14 partitioned tables against all lags" "$R/bin/fd3d_test tpv14 1000 14 10 -fd3d_dp 0 -fd3d_dump dp0.txt > /dev/null 2>&1 && $R/bin/fd3d_test tpv14 1000 14 10 -fd3d_dp 1 -fd3d_dump dp1.txt > /dev/null 2>&1 && python3 $R/$d/py/fd3d_dumpdiff.py dp0.txt dp1.txt 1e-7"
    check "3-D strips, band preconditioned solve against LU" "$R/bin/fd3d_test h6step 12 2 -fd_strips_solver lu -fd3d_dump sv0.txt > /dev/null 2>&1 && $R/bin/fd3d_test h6step 12 2 -fd_strips_solver bj -fd3d_dump sv1.txt > /dev/null 2>&1 && python3 $R/$d/py/fd3d_dumpdiff.py sv0.txt sv1.txt 1e-10"
  else
    skip "3-D dump comparisons (TPV14, strips)" "no python3"
  fi
fi

# ---------------------------------------------------------------------------------------------
if want rsf; then
  echo "== rsf: rsf_solve end to end"
  check "QD/FD sequence against the prototype" "cd $R && $d/e2e/test_fd_sequence.sh"
  check "2-D curved fault, rate and state (Romanet and Ozawa)" "cd $R && $d/e2e/test_fd_curved.sh"
  if have_python; then
    # march and hand-over against an exact solution (needs scipy); the normal-stress floor in the friction solve (both 2026-12-24)
    check "2-D uniform fault against the exact solution, b = 0" "python3 $R/$d/e2e/test_fd_uniform.py $R/bin/rsf_solve"
    check "2-D normal-stress floor in dynamic phases" "python3 $R/$d/e2e/test_fd_floor.py $R/bin/rsf_solve"
    # catalog rows and rupture times of dynamic events, refused settings (2026-12-27)
    check "event catalog and rupture times with dynamic phases" "cd $R && python3 $d/e2e/test_fd_catalog.py bin/rsf_solve"
    # restarted runs give the same output byte by byte (2027-01-02)
    check "restart without and with dynamic phases, exact" "cd $R && python3 $d/e2e/test_restart_exact.py bin/rsf_solve"
    # one 3-D plane with H-matrix statics (2026-12-29)
    check "3-D plane with H-matrix statics against dense" "cd $R && python3 $d/e2e/test_fd3d_hmatrix.py bin/rsf_solve"
  else
    skip "2-D uniform fault, normal-stress floor" "no python3"
  fi
  check "2-D half plane static gate (Cagniard-de Hoop)" "cd $R && $d/e2e/test_fd_halfplane.sh"
  check "2-D half plane static gate (DWN)" "cd $R && $d/e2e/test_fd_halfplane.sh \"-fd_hp_method dwn\""
  check "3-D static gate" "cd $R && $d/e2e/test_fd3d_gate.sh"
  check "3-D parallel planes" "cd $R && $d/e2e/test_fd3d_pair.sh"
  check "3-D several planes" "cd $R && $d/e2e/test_fd3d_multi.sh"
  check "3-D several faults, one surface" "cd $R && $d/e2e/test_fd3d_msurf.sh"
  check "3-D dipping thrust, virtual surface" "cd $R && $d/e2e/test_fd3d_dip.sh"
fi

# ---------------------------------------------------------------------------------------------
if want mpi; then
  echo "== mpi: identical results on several ranks"
  find_mpi
  if [ -n "$mpi" ]; then
    echo "MPI launch command: $mpi"
    mkdir -p $tmp/mpi1 $tmp/mpi3
    # the 3-D marcher, bit-identical on 1 and 3 ranks (S2); the virtual surface split by
    # wavenumber (S3): TPV10 at 1 km for 3 s
    check "3-D marcher on 1 and 3 ranks" "cd mpi1 && $R/bin/fd3d_test tpv101 500 - 4 -fd3d_nl 1 > out 2>/dev/null; cd ../mpi3 && $mpi -np 3 $R/bin/fd3d_test tpv101 500 - 4 -fd3d_nl 1 > out 2>/dev/null; cd .. && cmp mpi1/tpv101_rt.dat mpi3/tpv101_rt.dat && echo identical"
    check "3-D virtual surface on 1 and 3 ranks" "cd mpi1 && $R/bin/fd3d_test tpv10 1000 30000 0 2 tv > /dev/null 2>&1; cd ../mpi3 && $mpi -np 3 $R/bin/fd3d_test tpv10 1000 30000 0 2 tv > /dev/null 2>&1; cd .. && cmp mpi1/tv_st12000.dat mpi3/tv_st12000.dat && cmp mpi1/tv_st00000.dat mpi3/tv_st00000.dat && echo identical"
    # dense couplings split by receiver rows (H7): several planes (30 degree bend, images),
    # several faults with one surface, strips of different strikes, TPV14 at 1 km; exact dumps
    # of the final state on 1, 2 and 4 ranks identical
    for c in "multi 30 90 2 1 1" "msurf 1 2" "h6step 8 2" "tpv14 1000 14 2"; do
      t=`echo $c | cut -d' ' -f1`
      check "3-D dense couplings, $t, on 1, 2 and 4 ranks" "for n in 1 2 4; do mkdir -p h7_$t/n\$n; ( cd h7_$t/n\$n && rm -f dump.txt && $mpi -np \$n $R/bin/fd3d_test $c -fd3d_dump dump.txt > out 2>/dev/null ); done; [ -s h7_$t/n1/dump.txt ] && cmp h7_$t/n1/dump.txt h7_$t/n2/dump.txt && cmp h7_$t/n1/dump.txt h7_$t/n4/dump.txt && echo identical"
    done
    # rsf_solve: 2-D faults (M8, M10; curved fault and half plane) and 3-D (H7)
    check "rsf_solve 2-D faults on 1, 2 and 4 ranks" "cd $R && $d/e2e/test_fd_mpi2d.sh \"$mpi\""
    have_python && check "event catalog and rupture times on 3 ranks" "cd $R && python3 $d/e2e/test_fd_catalog.py bin/rsf_solve \"$mpi -np 3\""
    have_python && check "restart with dynamic phases on 3 ranks, exact" "cd $R && python3 $d/e2e/test_restart_exact.py bin/rsf_solve \"$mpi -np 3\" -k fd"
    check "rsf_solve 2-D faults on 1, 2 and 4 ranks (DWN)" "cd $R && $d/e2e/test_fd_mpi2d.sh \"$mpi\" \"-fd_hp_method dwn\""
    check "rsf_solve 3-D on 1, 2 and 4 ranks" "cd $R && $d/e2e/test_fd3d_mpi.sh \"$mpi\""
  else
    skip "MPI checks" "no MPI launch command that starts 4 ranks"
  fi
fi

echo "== $npass passed, $nfail failed, $nskip skipped ($((`date +%s` - t_start)) s; tiers $tiers)"
if [ $nfail -gt 0 ]; then
  echo "failed:$failed"
  exit 1
fi
exit 0
