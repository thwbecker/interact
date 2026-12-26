#!/bin/bash
# gaps_aging.sh: runs for the gaps near the onsets
cd "$(dirname "$0")/.." || exit 1
C="python3 ./run_phase_diagram.py --plan grid --laws aging --maxcells 20000 --maxnp 6 --ncpus 90 --order small --only  si_aging_b0.02_ab0.2_X23 si_aging_b0.02_ab0.2_X32 si_aging_b0.02_ab0.3_X16 si_aging_b0.02_ab0.3_X23 si_aging_b0.02_ab0.4_X11 si_aging_b0.02_ab0.4_X16 si_aging_b0.02_ab0.625_X8 si_aging_b0.02_ab0.625_X11 si_aging_b0.02_ab0.875_X8 si_aging_b0.02_ab0.875_X11"
$C --cmin 15.4 --dir slip_conv --rsf_opts="-use_hmatrix 4 -hmmvp_tol 1e-3"
$C --cmin 7.7 --dir slip_ic2 --seed 2 --ic_amp 0.5
echo GAPS_AGING_DONE
