#!/bin/bash
# ktip_runs.sh: all-cell series on both sides of the onsets for ktip.py (jackie): short continuations
# from the last checkpoint of finished runs (slip_profiles/prof1.sh), or repeats where there is none
cd /home/twb/progs/src/interact/strike_slip_networks/antiplane_2d
b=/tmp/rsf_solve_jackie
one(){
 r=$1; np=$2
 if [ -f $r/rsf_checkpoint.bin ]; then t=8; else t=$(awk '{for(i=1;i<NF;i++) if($i=="t_est_yr") print 15*$(i+1)}' $r/params.txt); fi
 ./slip_profiles/prof1.sh $r $b $np $t 4
}
export -f one; export b
A="aging_half/si_aging_b0.02_ab0.1_X64 aging_half/si_aging_b0.02_ab0.2_X45 aging_half/si_aging_b0.02_ab0.3_X11 aging_half/si_aging_b0.02_ab0.3_X32
 aging_half/si_aging_b0.02_ab0.4_X23 aging_half/si_aging_b0.02_ab0.5_X8 aging_half/si_aging_b0.02_ab0.5_X23 aging_half/si_aging_b0.02_ab0.625_X16
 aging_half/si_aging_b0.02_ab0.75_X11 aging_half/si_aging_b0.02_ab0.75_X16 slip_conv/si_aging_b0.02_ab0.1_X32 slip_conv/si_aging_b0.02_ab0.1_X45
 slip_conv/si_aging_b0.02_ab0.2_X23 slip_conv/si_aging_b0.02_ab0.2_X32 slip_conv/si_aging_b0.02_ab0.3_X16 slip_conv/si_aging_b0.02_ab0.3_X23 slip_conv/si_aging_b0.02_ab0.4_X11
 slip_conv/si_aging_b0.02_ab0.4_X16 slip_conv/si_aging_b0.02_ab0.625_X8 slip_conv/si_aging_b0.02_ab0.625_X11 slip_conv/si_aging_b0.02_ab0.75_X8
 slip_conv/si_aging_b0.02_ab0.875_X8 slip_conv/si_aging_b0.02_ab0.875_X11"
B="slip_half/si_slip_b0.02_ab0.5_X90 slip_conv_h/si_slip_b0.02_ab0.5_X181 slip_conv_h/si_slip_b0.02_ab0.5_X256 slip_half/si_slip_b0.02_ab0.3_X256 slip_conv_h/si_slip_b0.02_ab0.3_X362
 slip_half/si_slip_b0.02_ab0.75_X64 slip_conv_h/si_slip_b0.02_ab0.625_X90 slip_conv_h/si_slip_b0.02_ab0.625_X128 slip_conv_h/si_slip_b0.02_ab0.625_X181
 two_r0.2/si_two_b0.02_ab0.5_X181 two_r0.2/si_two_b0.02_ab0.5_X256 two_matched/si_two_b0.02_ab0.3_X256 two_matched/si_two_b0.02_ab0.3_X362 two_matched/si_two_b0.02_ab0.75_X64
 two_matched/si_two_b0.02_ab0.625_X128 slip_x512/si_slip_b0.02_ab0.1_X512 slip_x512/si_slip_b0.02_ab0.2_X512 slip_half/si_slip_b0.01_ab0.5_X128 slip_half/si_slip_b0.01_ab0.5_X256
 slip_half/si_slip_b0.02_ab0.5_X362 slip_half/si_slip_b0.02_ab0.4_X362 two_matched/si_two_b0.02_ab0.75_X90"
for r in $A $B; do [ -d $r ] || echo "missing $r"; done
echo $A | tr ' ' '\n' | xargs -P 4 -I{} bash -c 'one {} 1' &
echo $B | tr ' ' '\n' | xargs -P 4 -I{} bash -c 'one {} 4' &
wait
echo KTIPRUNSDONE
