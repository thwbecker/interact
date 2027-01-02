# 2-D FD validation: results (plan: fd_2d_validation_plan.md)

## State of 2026-12-21, night (supersedes the older tables below where they differ)

Code: src of this date, i.e. with -fd_hp_keep 1 (every lag of the reflected window kept) and cdh_entry_split (elements close to
their own mirror image). References: sem2dpack master, ngll 5; dipping faults with Kelvin-Voigt rows kv 0.2 (weaker damping
left noise in the normal stress and wrong slip). Potency = slip integrated over the fault at the end of the run (20 s; vertical
30 s), fd_dynamic / sem2dpack. "Every lag": -fd_fsrup_tol 1e-12; "defaults": -fd_fsrup_tol 1e-3.

Single faults:
| case | reference | every lag, 200 / 100 / 50 m | defaults, 100 m |
|---|---|---|---|
| vertical, from the surface | 50 m | - / - / 1.0011 | 1.0023 (200 m 1.0045, 50 m 1.0011) |
| 60 degrees thrust, from the surface | 100 m | 1.0062 / 1.0040 / 1.0027 | 1.0040 |
| 60 degrees normal, from the surface | 100 m | 1.0085 / 1.0050 / 1.0031 | 1.0050 |
| 60 degrees thrust, buried 1 km | 100 m | 1.0246 / 1.0136 / 1.0078 | |
| 30 degrees thrust, from the surface | 100 m | 0.9998 / 0.9994 / 0.9997 | 1.0034 |
| 30 degrees normal, from the surface | 100 m | 1.0069 / 1.0043 / 1.0029 | 1.0118 |
| 30 degrees thrust, buried 2 km down dip (1 km depth) | 200 m | 1.0190 / 1.0110 / 1.0070 | |
| 20 degrees thrust, from the surface | 200 m | | 1.0105 (200 m 1.0096) |
| 20 degrees normal, from the surface | 200 m | | 1.0023 (200 m 1.0024) |
| 15 degrees thrust, from the surface | 200 m | | 1.0114 (200 m 1.0115) |
| 15 degrees normal, from the surface | 200 m | | 1.0086 (200 m 1.0081) |
| 15 degrees thrust, nucleation zone 2.4 km | 200 m (400 m) | | 1.0109 (1.0238); 200 m 1.0100 (1.0228) |
(the every-lag runs of the dipping cases were made before cdh_entry_split, which does not change them at these dips: 30 degrees,
200 m, equal to the printed mm)
20 and 15 degrees (s15, cmp.sh; made with cdh_entry_split): one usable reference mesh each with the 1.2 km nucleation zone. With 2.4 km at 15 degrees, sem2dpack's
potency rises by 1.3 percent from 400 to 200 m, towards fd_dynamic, so part of the remaining 1 percent can be the reference. Slip on 0.1 to 0.9 Lf
within 2.2 percent everywhere, 0.9 percent or better on average. Rupture times: fd_dynamic 0.2 to 0.5 s earlier (median), 0.03 s later with the 2.4 km nucleation zone, so the offset is the slow
start in the small zone. Peak slip rates at the stations: at 20 degrees normal sem2dpack's are 28 to 112 percent higher, but as spikes shorter than 0.1 s;
averaged over 0.3 s they agree to 1 to 4 percent there, and to about 10 percent or better in all four cases (peakv.py). At 400 m with the 1.2 km zone (3 elements)
sem2dpack's 15 degree ruptures died at the start: not usable.

Two parallel faults (cross-fault tables), fd_dynamic -fd_fsrup_second, nucleation zones of 2.4 km, defaults, 100 m; fault 1 / 2:
| case | reference | ratio |
|---|---|---|
| 60 degrees thrust, 3 km apart | 200 m | 1.0065 / 1.0027 |
| 60 degrees normal, 3 km apart (fault 2 stops fault 1) | 100 m | 1.052 / 1.002 (fault 1 slips a sixth as much as fault 2) |
| 30 degrees thrust, 4 km apart | 200 m | 0.984 / 1.015 |
With the 1.2 km nucleation zone, only 0.36 MPa above strength, the 60 degree normal pair ruptured in fd_dynamic (all sizes) and
died at the start in sem2dpack (400 to 100 m): a marginal start, not a test of the kernels.

Cycles, BP3-FD, 100 m (events 1 and 2: slip, time):
| case | defaults | reference: same code, -fd_tol 1e-6 | before -fd_hp_keep |
|---|---|---|---|
| 30 degrees thrust | 1.312 m; 255.26 yr, 0.23 m | 1.314 m; 255.27 yr, 0.20 m | 1.405 m; 275.69 yr, 1.17 m |
| 60 degrees normal | 1.602 m; 292.09 yr, 1.218 m | 1.605 m; 292.08 yr, 1.220 m | 1.686 m; 292.59 yr, 1.187 m |
| 60 degrees thrust | 1.393 m | 1.396 m; 287.41 yr, 1.331 m | 1.399 m; 287.45 yr, 1.330 m |
(the 1e-6 runs at 60 degrees were made without -fd_hp_keep, which that tolerance makes irrelevant). 90 degrees, defaults, to 600 yr:
events at 183.93, 275.80, 406.35, 494.03 yr, slip 1.515, 0.939, 1.795, 0.288 m, now close to the 50 m run (183.92, 275.62, 409.16,
496.20; 1.517, 0.950, 1.816, 0.299 m), so most of the earlier 100 m / 50 m disagreement at event 3 was the window tolerance.
Independent reference: event 1 at 60 degrees only, see the section of 2026-12-23 below.

Other checks: one planar fault with a 0.001 degree kink against the straight one, BP3 60 degrees: event 1 slip equal to the printed
digits, onset 0.01 yr earlier. Final state against exact half-plane statics (static_check.py), 10 degrees, 60 s: 0.1 percent.
Dips below 30 degrees to the surface: Cagniard-de Hoop against DWN on a 6 km fault: 15 degrees 0.1 to 0.2 percent at the top and
middle (3 percent at the bottom element), 10 degrees 2 percent; at 5 degrees 19 percent, where DWN is itself not converged in its time refinement (q 4 to 8) and
fd_dynamic converges only slowly with element size (11.2 m at 50 m, 11.8 at 100 m, 12.7 at 200 m at the top): not confirmed.
Test suite: 76 tests, all pass (the failure of "3-D parallel planes" was an Open MPI option given to MPICH's mpirun in the
test script); four of the tests are new or tightened and would have caught the errors found today.

Cost, quiet walter, single vertical rupture 15 km / 30 s, defaults: 100 m 177 / 30 / 13 s on 1 / 8 / 32 threads (0.39 GB), 50 m
227 / 103 s on 8 / 32 threads (2.9 GB). BP3 60 degrees, 100 m, to the end of event 1 (total / phase): 16 OpenMP threads 287 /
147 s, 16 MPI ranks 318 / 180 s, 32 MPI ranks 185 / 110 s, the same slip (s14/bp3t.sh).
-fd_hpdwn_win 1.0 instead of 1.5 made the phases of two BP3 cases (30 degrees thrust, 60 normal) 15 to 30 percent faster (shared machine) with event 1 and 2
slip within 0.01 m and times within 0.003 yr; single rupture, 60 degrees normal: 0.2 percent. PD13 at 250 m: lag data 4.4 GB (3.9 without
-fd_hp_keep).

Not checked: dips below 10 degrees that reach the surface; non-parallel faults in the half plane against an independent code (their tables are checked
statically, and by Cagniard-de Hoop against DWN); faults that join. (Curved fault and rate-and-state friction with normal stress changes in the whole plane: next section, 2026-12-22.)

## Curved fault with rate-and-state friction and normal stress changes: Romanet and Ozawa (2021), 2026-12-22

Their seamount (BSSA 112, 78-97, Figures 4 to 6): in-plane, whole plane, y = A exp(-((x - 7 km)/km)^2) on 10.24 km, one rupture from x 2 km; reference fdBIEM (space-time boundary
elements, 10 m, "exact solution" in their terms; Ozawa's fd2d) and qdBIEM. benchmarks/run_romanet2021.sh, plot_romanet2021.py; slip at 10.1 s traced from the vector graphics
(romanet2021_ref/). The start (58 MPa + a Gaussian of 15 MPa, psi 0.5) is not in the paper but in the code it names. Runs: fd_checks/romanet2021.

A 300 m (slope to 26 percent), 40 m elements, slip summed over 16 stations / theirs, rms between 0.5 and 9.7 km:
| | ratio | rms |
|---|---|---|
| QD | 1.001 | 0.7 % |
| FD -fd_tol 1e-2 (default until 2026-12-22) | 1.174 | 20 % |
| FD 1e-3 / 1e-4 / 1e-5 | 1.021 / 1.008 / 1.003 | 3.0 / 1.0 / 0.4 % |
| FD 1e-4 without -fd_tail / 1e-2 without it | 0.970 / 0.791 | 3.7 / 23 % |
(-fd_xi 0.05: no change; first-order steps, -fd_nl 0: 1.004.) At 20 m and 1e-4: A 300 / 100 / 30 m rms 0.8 / 0.9 / 0.9 percent, QD 0.7 / 1.2 / 0.6.

The half plane, with its defaults: the same fault turned by 0, 10, 25, 60 and 205 degrees and put 40 km deep (benchmarks/romanet2021_deep.py). No reflection returns within 10 s, so the
whole-plane solution must come out: ratio 1.001, rms 0.22 percent, the same slip at every dip. So the tables, windows (-fd_hp_keep) and normal stress coupling of the code used for Cascadia are
checked on a dipping, curved fault with rate-and-state friction; the reflected waves are not in this test (they are in the sem2dpack ruptures above: planar faults, slip weakening).

- This is the first independent check of a curved fault, and of rate-and-state friction with normal stress changes in a dynamic rupture. The solver is right, the old default was not.
- Cause: in the dense tables of pairs that are not parallel each element pair has its own window, and at 1e-2 those of near elements end too early; parallel pairs share the longest one. A flat fault
  and a stepover (two parallel faults 1 km apart) change by 0.1 percent between 1e-2 and 1e-4. Changed: such pairs in the in-plane whole plane now use 1e-4 unless -fd_tol is given (tol_dense, rsf_fd.c).
- The half plane (Cascadia, BP3) is not affected: -fd_hp_keep keeps the lags there; PD13 event 1 changes by 0.02 percent from 1e-3 to 1e-5. Not checked: curved antiplane faults.
- The half plane is more accurate at its default (0.22 percent) than the whole plane at 1e-4 (1.0), because it keeps every lag up to the image's S time: the better cure for the whole plane would be the
  same rule; not done.
- Earlier in-plane whole-plane FD runs with curved or non-parallel faults at the default have to be redone if they are used.

## Thomas, Lapusta, Noda and Avouac (2014), QD and FD, redone 2026-12-22

### Reassessment, 2026-12-23 evening (supersedes the FD statistics and the word "systematic" further down)

Two mistakes of ours, one new reference code.

1. The traced Figure 4 held events twice. Its curves are drawn backwards in overlapping pieces; sorted by time, 2 of the FD and 6 of the QD drops came out double. Redone in drawing order
   (thomas2014_ref/fig4_*.txt). Paper, from 100 yr, drops of at least 1 MPa: FD one per 136 yr (18), 1.95 MPa, before 29.31; not 122 yr (20). QD one per 114 yr (20), 1.67 MPa; not 108 (21).
   Released by drops of at least 0.4 MPa: FD 15.5, QD 17.0 kPa/yr; not 17.2 and 19.4. QD crossings counted rupture by rupture: 59 of 203 (29 +- 3 percent, four 100 m runs), theirs about 18.
   Not to be read as full agreement: all nine FD runs (five at 100, two at 50, two unfinished at 30 m) give more than 136 yr per large event (139 to 192; mean 160, scatter 17), so theirs is 1.4 standard deviations
   low. One run of theirs cannot tell chance from a small remaining bias; the spectral runs may.
2. Our patch crossings were counted on ruptures joined within one day (plot_cascadia_cycles.events), theirs rupture by rupture (black lines of Figure 2). Counted their way our FD gives 53 percent at every
   element size: 79 of 148 (100 m, 5 runs), 29 of 55 (50 m, 2), 14 of 26 (30 m so far); not 64 to 75. Theirs: about 41 (Figure 8b, made for Kaneko et al. (2010) with an older code; reading +-5, counting
   error about 7 with their "more than 50" events), and 4 of 13 in the run of Figure 2a, counted by eye.
3. benchmarks/sbi_thomas2014.c: their method (spectral, antiplane, period 480 km, waves always on, two-stage steps, history windows per mode) written from Lapusta et al. (2000) and Lapusta and Liu (2009); no code
   shared with rsf_solve. Runs: fd_checks/thomas2014/sbi.

| first two ruptures, 36 GPa | first: slip 40 to 200 km, m / peak, m/s | second (crosses the patch) |
|---|---|---|
| rsf_solve 30 m | 2.714 / 19.06 | 4.488 / 25.8 |
| spectral, 29.3 m, period 480 km | 2.710 / 19.10 | 4.622 / 22.5 |
| spectral, 58.6 m, period 480 km | 2.696 / 15.3 | 4.595 / 17.6 |
| spectral, 58.6 m, period 960 km | 2.702 / 15.3 | 4.493 / 17.4 |

- So the FD of rsf_solve is confirmed by a second independent code for rate-and-state ruptures on a planar antiplane fault: 0.15 percent in slip in the first rupture (rms 8 mm along the fault), 0.1 percent in the second once the
  period is taken out (the two at different element sizes). The peak of the second differs by 13 percent, open.
- The stiffness is 36 GPa. The mean stress from 5 to 28 yr, before any event, fitted to their curves with a free shift in time: rms 0.002 to 0.003 MPa at 36 GPa for QD and FD, 0.004 at 37, 0.005 at 35, 0.028 at 30, where the first
  event also starts at the wrong end. This also confirms the loading and the uniform initial state L/Vpl, which the paper does not give.
- Their Figure 2a shows our first two ruptures: right segment, stop in the patch, new start at 110 km, left segment, back through the patch; slip about 6.7 and 8.2 m, ours 6.8 and 8.2.
- At 30 m the first three large FD events come at 36.8, 122.3, 249.6 yr (theirs 38.3, 125.7, 242.8, reading +-1 yr), drops 2.24, 1.26, 1.85 MPa (2.38, 1.47, 2.02); then the sequences part. At 50 m they part at the second.

What can differ between Thomas et al. and us, and what each is worth:
| difference | effect | status |
|---|---|---|
| shear modulus, 30 stated, 36 used | everything | settled from their curves; authors asked |
| periodic copies at 480 km (we have none) | second rupture +2.3 percent slip, first event 0.26 yr later | tested for the first two ruptures; effect on the statistics open. The earlier "not the cause" came from the early QD stress only |
| length of the wave history (not stated) | windows of Lapusta et al. (2000), 1 period, qw 4: first peak 9.8 instead of 15.3 m/s at 58.6 m; Lapusta and Liu (2009) report the same and use rc >= 100. Later sequence changes too | their peak, 27 m/s, points to long windows; authors could tell |
| element size, 29.3 m | see above, sequence not converged | 30 m runs going on |
| a - b of the patch, 0.004 (Figures 2, 5) or 0.002 (Table 1, Figure 1; also the steady stress behind their 29.4 MPa for the weakening case) | not tested by us; in their Figure 8 fewer crossings at 0.004 | authors could tell |
| code version: Figure 8b from Kaneko et al. (2010), Figures 2 to 4 new | they report up to 5 percent in crossing | theirs |
| rupture speed 3.56 km/s stated, above cs 3.3 | figure gives 3.05 to 3.3 | misprint or other cs, open |
Statistics with their method at their element size, 2600 yr: sbi/rc100_16k, rc100_8k done, see the event rate below; qd16k stopped at 747 yr.

### Patch crossing: explained, 2026-12-23 18:00

The 41 percent we compared with belongs to another run than Figures 2 to 4. Figure 9, F2, shows the slip of every event of that run (Kaneko et al., 2010) as vector curves (thomas2014_ref/fig9_f2.txt), so both sides go
through the same count (crossing_thomas2014.py); ruptures that break a segment, and reach beyond the patch by at least:
| | ruptures | 0 km | 20 km | half a segment | both segments |
|---|---|---|---|---|---|
| F2 of the paper, FD | 55 | 40 % | 35 % | 24 % | 13 % |
| rsf_solve FD 30 GPa, 100 m | 33 | 39 % | 30 % | 24 % | 12 % |
| rsf_solve FD 30 GPa, 50 m | 29 | 45 % | 28 % | 28 % | 24 % |
| rsf_solve FD 36 GPa, 100 m, 5 runs | 148 | 53 % | 48 % | 41 % | 30 % |
| rsf_solve FD 36 GPa, 30 m, 2 runs, to 1385 and 1182 yr | 27 | 56 % | 41 % | 37 % | 26 % |
| spectral FD 36 GPa, 58.6 m, long / short history, 2600 / 4000 yr | 39 / 60 | 49 / 52 % | 46 / 45 % | 41 / 43 % | 18 / 12 % |
| spectral FD 36 GPa, 29.3 m, long history, 2600 yr | 31 | 48 % | 42 % | 32 % | 29 % |
| spectral FD 30 GPa, long / short history, 4000 yr | 53 / 55 | 42 / 47 % | 30 / 33 % | 26 / 29 % | 19 / 13 % |
- F2 was run with the stated 30 GPa, by its first two ruptures (left segment first; not chaotic): slip profile against F2, one x scale fitted, rms 0.25 to 0.37 m at 30 GPa with slip of the second 2 to 7 percent high; 0.46 to
  0.55 m at 36 GPa with the second 7 to 13 percent low. Best: 30 GPa with the short history windows of Lapusta et al. (2000). Likely, not proven. Figures 2 to 4 are 36 GPa (stress curve).
- At 36 GPa two codes without common parts give the same share, 53 and 50 percent. The run to compare with is Figure 2a, 4 of 13 by eye: our eight FD runs give 4, 5, 6, 6, 6, 7, 7, 7 in their first 13, so 4 is low but occurs.
- QD: Figure 8a gives 20 percent at a - b 0.004 with a counting error of 5 to 6, its neighbours 40 (0.003) and 21 (0.005); between those one expects about 30. Ours 29 +- 3 (59 of 203), spectral 22 of 75 (29 percent). No discrepancy left.
- Event rate (drops of at least 1 MPa, from 100 yr on), final for the finished runs: spectral FD 36 GPa one per 125 yr (20 events, 1.85 +- 0.08 MPa, long history) and 130 yr (30, 1.81 +- 0.06, short), 29.3 m with the long history 147 yr (17 events, intervals 149 +- 16, 1.99 +- 0.15 MPa); paper 136 (18, 1.95).
  QD spectral 126 yr (31, 1.67 +- 0.05), paper 114 (20, 1.67). rsf_solve FD, nine runs: 160 yr (124 events; 139 to 192 per run). So the longer FD interval of rsf_solve is not chance: the spectral code with the same friction gives the paper's.
  Suspected cause: the periodic copies at 480 km, which rsf_solve does not have. The spectral code with copies 960 km apart (sbi/per960_full, 2600 yr) gives one per 156 yr (16 events), drop 2.28 MPa, crossing 57 percent (16 of 28):
  rsf_solve has 160 yr, 2.0 to 2.35 MPa, 53 to 56 percent. But the 29.3 m run with copies at 480 km (2026-12-24) gives 147 yr, 1.99 MPa, 48 percent, within its error of both: one run each does not
  separate copies, element size and chance (our own runs scatter from 139 to 192). Earlier versions of this note called this explained; it is not. Several runs with other initial states are needed for each period.
  Ensemble (58.6 m, five initial states and 2600 yr each, fd_checks/thomas2014/sbi/ens_period.sh, 2026-12-24): copies 480 km 146 +- 7 yr, 2.00 +- 0.06 MPa (single runs 130 to 162 yr); 960 km 153 +- 6 yr, 2.08 +- 0.06 MPa (133 to 164): no measurable difference. The paper's 136 yr is within the range of single runs of either.
- For the authors: 36 or 30 GPa in which figure, and the history windows.

### As of 2026-12-22 and the morning of 2026-12-23

One tool: benchmarks/run_thomas2014.sh and plot_thomas2014.py (paper curves traced from their Figures 3a and 4 in thomas2014_ref/; one event finder for
all, from 100 yr on). Runs: fd_checks/thomas2014/. The tables of 2026-12-08 are superseded.

| | paper QD | QD 30 GPa, 50 m | QD 36 GPa, 100 m | QD 40 GPa, 100 m | paper FD | FD 30 GPa, 50 m | FD 36 GPa, 100 m |
|---|---|---|---|---|---|---|---|
| first event, yr / stress before, MPa / drop, MPa | 36.9 / 29.58 / 1.57 | 29.5 / 29.42 / 1.49 | 35.9 / 29.57 / 1.60 | 38.9 / 29.66 / 1.65 | 37.8 / 29.58 / 2.38 | 29.5 / 29.42 / 2.16 | 35.9 / 29.57 / 2.35 |
| drops of at least 1 MPa: one per, yr (number) | 108 (21) | 156 (16) | 109 (23) | 96 | 122 (20) | 192 (13) | 192 (13) |
| their mean drop, MPa | 1.66 +- 0.06 | 1.72 +- 0.10 | 1.57 +- 0.09 | 1.73 +- 0.05 | 1.96 +- 0.09 | 2.00 +- 0.13 | 2.46 +- 0.19 |
| stress before them, MPa | 29.83 | 29.79 | 29.80 | 29.81 | 29.35 | 29.30 | 29.67 +- 0.13 |
| released by drops of at least 0.4 MPa, kPa/yr | 19.4 | 14.0 | 18.0 | 20.2 | 17.2 | 12.2 | 14.0 |
| ruptures crossing the patch, percent | about 18 | 34 +- 8 | 33 +- 7 | 44 +- 7 | about 41 | 58 +- 10 | 75 +- 10 |
| peak slip rate of fast events, m/s | 2.3 | 2.6 | 2.2 | 2.7 | 21.3 | 20.3 | 15.4 |

The 30 GPa runs start from a uniform slip rate, the 36 and 40 GPa runs from a uniform state L/Vpl. All to 2600 yr.

What was checked (QD, mostly 100 m):
- Resolution: released stress 13.6 kPa/yr at 100 m, 14.0 at 50 m: not the cause.
- Domain: period 480 km, friction on 240 km, Vpl on the rest (Kaneko et al., 2010, Nat. Geosci. 3, 363-369, supplement S2.1). Confirmed in Figure 2 of Thomas et al.:
  slip at x = 0 grows by 2.5 m per 50 yr. Neighbours at 480 km change the early mean stress by less than 0.01 MPa: not the cause.
- Initial state: decides the side of the first event (right, as theirs, for a uniform state of 1 yr or 30 yr) but moves it only between 26 and 31 yr: not the cause alone.
- Crossing the patch: 0.26 MPa per m of slip for ruptures that cross, 0.33 for those that do not: too small a difference.
- Static stiffness: with mu/(1 - nu) = 40 GPa (in-plane, nu 0.25) and the state L/Vpl the first event comes at 38.9 yr on the right and the release rate agrees. The
  in-plane mode of rsf_solve gives the same events (38.88, 39.15, 54.32, 61.44, 116.98 yr).

- In-plane or antiplane: antiplane. Their Figure 2 has a slip line every 2 s: the FD front advances 6.1 to 6.6 km per line, 3.05 to 3.3 km/s, up to cs = 3.3 km/s (the
  3.56 km/s of the text is not what the figure shows; QD 0.95 to 1.0 km/s, text 0.98). Our antiplane FD: up to 3.21 km/s between stations 30 km apart; in-plane FD: 2.7 km/s and a peak slip
  rate of 10 m/s in the first event (theirs 27).
- Stiffness from their figures alone: slip after the first event (Figure 2) against its stress drop (Figure 4), the same estimate applied to our runs at 30, 32.7, 35 and
  40 GPa: 34 to 35 GPa from QD, 38 from FD (one 30 GPa run as the FD reference), about +-3. The stress before the first event agrees best at 35 GPa.

Reading (2026-12-23):
- QD: with 36 GPa instead of the stated 30 the paper is matched in the first event, event rate, stress before, drop and released stress; only the
  patch-crossing percentage is higher (2 standard errors; theirs read off the colours of their Figure 8, about +-5).
- 36 GPa is what the same group uses in later papers, with the same wave speed: Lambert and Lapusta (2021, JGR 126, e2021JB022193) and Lambert, Lapusta and Faulkner
  (2021, JGR 126, e2021JB021886), both Table 1: 36 GPa, 3299 m/s. That supports, but does not prove, that Thomas et al. ran 36 and printed 30; the authors would know (Thor asked them, 2026-12-23).
- FD: the first event is matched at 36 GPa: drop 2.35 (theirs 2.38) MPa, and at their element size also the peak slip rate: 15.7 / 21.0 / 25.8 m/s at 100 / 50 / 30 m (theirs 27.3 at
  29 m), while its slip changes by 1.5 percent and its time by 0.7 yr. The later statistics are not matched: fewer large events, more of them crossing the patch, less
  stress released. Not chance: five initial states at 100 m (ens_table.py) give 156 +- 20 yr per large event (theirs 122), drop 2.13 +- 0.18 MPa (1.96), released 14.5 +- 0.5 kPa/yr (17.2),
  71 +- 4 percent crossing (about 41); +- is the scatter between runs, for the crossing the counting error. QD, four of them: 115 +- 8 yr (108), 1.59 +- 0.05 MPa (1.66), 18.4 +- 0.6 kPa/yr (19.4), 33 +- 3 percent (about 18).
- Not the history tolerance: -fd_tol 1e-2 (default), 1e-3, 1e-5 give the first two events' slip to 0.2 percent (1.7975 / 1.7983 / 1.8010 m, 2.9621 / 2.9626 / 2.9689 m).
- Element size, 30 GPa, 100 against 50 m: same statistics (208 / 192 yr, 1.93 / 2.00 MPa, 12.6 / 12.2 kPa/yr, 56 / 58 percent crossing); only the peak slip rate
  changes (15.6 / 20.3 m/s). That does not mean converged, see the next point.
- Element size, 36 GPa, 100 against 50 m: 156 +- 20 yr per large event (5 runs) / 172 +- 8 (2 runs), drop 2.13 / 2.26 MPa, released 14.5 / 14.2 kPa/yr, crossing 71 +- 4 / 64 +- 7 percent. Doubling
  the resolution, 3.4 to 6.8 cells, does not move our FD statistics towards the paper's (122 yr, 1.96 MPa, 17.2 kPa/yr, about 41 percent); its largest slip rate does (31.0 against 29.8 m/s).
  The difference is systematic and unexplained. The direct comparison, 30 m to 2600 yr (their size 29 m; full30.sh, and full30_th1.sh from a second initial state), was started
  2026-12-23, about two days. Its first event is that of 50 m, its next large one is not (125.0 yr, 3.13 m, against 178.9 yr, 6.89 m; sem2dpack h 0.25 km 134.7 yr, 4.13 m): the sequence still changes from 50 to 30 m.
  That is no statement on the statistics: at 50 m from the other initial state the second event comes after 63 yr too.
  Interim, 2026-12-23 16:00 (after 100 yr; drops of at least 1 MPa): 7 events in 966 yr (one per 138 yr, 1.90 +- 0.14 MPa, 8 of 11 crossing) and 5 in 829 yr from the second initial state (166 yr, 2.26 +- 0.32 MPa,
  5 of 8). Together one per 150 yr, 13.7 kPa/yr released, 13 of 19 (68 percent) crossing: as at 100 and 50 m, not as in the paper (122 yr, 16.0 kPa/yr by the same count, about 41 percent). Six events at 10:00 had looked closer
  to it; that was scatter.
- How far such statistics can be expected to agree: Lambert and Lapusta (2021) study FD sequences on two segments with a creeping barrier (a crustal-plane model, other
  elasticity than here). Sequences and the rate of two-segment ruptures converge only with at least 22 cells in the quasi-static cohesive zone Lambda0; with 4.5 to 9 cells
  the rate went anywhere from 0.25 to 0.95 (0.48 to 0.54 converged), although single events agreed to 1 percent and the results looked plausible; at a higher
  instability ratio the rate had not converged even in their finest runs, while stress drops were robust. Here Lambda0 = (9 pi / 32) mu L / (b sigma) = 339 m at 36 GPa: 3.4 cells at 100 m, 6.8 at 50 m,
  and 11.7 at the 29 m of Thomas et al., all below 22. So neither our FD statistics nor, by this criterion, theirs need be converged, and a mismatch in event rate or patch crossing is not
  by itself evidence against either code.

The test: the same geometry with a resolved cohesive zone (2026-12-23). L 26 mm instead of 8, 36 GPa, else unchanged: Lambda0 1.1 km, 11 cells at 100 m, 22 at 50 m.
rsf_solve (l26.sh) against sem2dpack (benchmarks/sem2dpack_bp3/mk_sem_thomas.py, elements 0.5 km, ngll 5), one event definition for both (cmp_sem_thomas.py;
slip and drop are means over 40 to 200 km, events less than 1 yr apart count as one):

| | rsf_solve 100 m (11 cells) | rsf_solve 50 m (22 cells) | sem2dpack h 0.5 km |
|---|---|---|---|
| large, both segments | 171.9 yr, 13.89 m, 3.30 MPa | 171.9 yr, 13.91 m, 3.30 MPa | 170.3 yr, 14.02 m, 3.36 MPa |
| small, one after the other | 340.6 yr, 2.20 m | 340.3 yr, 2.18 m | 336.0 and 338.4 yr, 1.05 + 1.13 m |
| large, both segments | 498.6 yr, 12.94 m, 3.05 MPa | 523.2 yr, 14.49 m, 3.33 MPa | 515.0 yr, 14.16 m, 3.32 MPa |
| small pair | 675.1 and 679.6 yr, 1.37 + 3.98 m | 686.0 and 689.3 yr, 1.03 + 1.15 m | 654.4 and 655.7 yr, 0.69 + 0.67 m |
| large, both segments | none: 807.5, 809.4, 929.7 yr, 3.1 to 4.0 m | 872.7 yr, 14.04 m, 3.26 MPa | 886.0 yr, 16.36 m, 3.79 MPa |
| small pair | (sequence differs) | 1043.9 and 1057.3 yr, 1.04 + 4.29 m | 1019.4 and 1025.5 yr, 0.59 + 0.86 m |

- **Correction 2026-12-25:** the 0.25 km mesh of sem2dpack is done (2600 yr) and leaves its own 0.5 km mesh at event 2 (312.9 against 336.0 yr; second large event 481.9 against 515.0). The agreement of single events after the first,
  next line, is therefore not evidence; the statistics are (matrix, point 9): both segments every 333 +- 15 yr (ours, 50 m), 369 +- 53 (0.25 km), 347 +- 31 (0.5 km).
- With 22 cells the two codes give the same sequence for 1000 yr: large events within 1.6 percent in time, 0.8, 2.3 and 14 percent in slip; the small pairs
  between them come within 1 to 5 percent in time, but their slip differs by up to a factor of 5. Then the sequences part. With 11 cells our run is as good for the first
  two events and leaves the sequence after the third. This is the criterion of Lambert and Lapusta (2021), seen here in one case, not a proof of it.
- After they part the statistics still agree. Events that break both segments: rsf_solve 50 m 8 in 2600 yr, 333 +- 15 yr apart (standard error), slip 12.7 +- 0.9 m; sem2dpack h 0.5 km
  7 in 2386 yr, 347 +- 31 yr, 13.6 +- 0.8 m. Of the events that break at least one segment, 8 of 11 and 7 of 8 break both.
- sem2dpack itself is not converged in the small events: with elements of 0.25 km the first event is the same (170.3 yr, 13.98 m), the next small pair comes at 312.9 and 329.5 yr instead of 336.0 and 338.4, the next large one at 481.9 yr (12.4 m) instead of 515.0.
- L 8 mm, first event: sem2dpack h 0.25 km 34.1 yr, 7.25 m, 29.55 / 1.94 MPa; rsf_solve 100 m 36.0 yr, 7.24 m, 29.57 / 1.90 MPa, but starting at the other end of the fault (45 against 197 km).
  With 0.5 km elements sem2dpack is under-resolved there (15.7 yr), as we are at 200 m.
- Consequence for Thomas et al.: a mismatch of the FD event statistics at 3 to 12 cells does not tell which code is right. What can be compared there is the first event, and that agrees.

## FD cycles on a dipping fault against sem2dpack (2026-12-23)

BP3-FD thrust, sem2dpack's cycle branch, two-sided skewed mesh (mk_bp3_dip_2s.py), Kelvin-Voigt rows 0.2; ours 100 m, defaults, fixed code
(fd_checks/bp3/bp3_thrust_60_dz100_fixed; the _fix1221 runs predate -fd_hp_keep, do not use them); cmp_event1.py. sem2dpack needs a delay T between normal stress and strength
(BC_DYNFLT_NOR kind 2), which ours does not have: without it three of four runs at 60 degrees lost the event when it reached the
surface (nodes oscillate, open, and the friction solver divides by a sigma = 0), and at 30 degrees the nucleation breaks up into node-sized bursts.

60 degrees, event 1 (sem2dpack: slip to the end of its dynamic phase, 23 s after onset; ours until max V < 1e-3 m/s, 1447 s after onset):
| | rsf_solve 100 m | h0 0.2 km, T 0.02 s | h0 0.2 km, T 0.05 s | h0 0.4 km, T 0.02 / 0.1 s |
|---|---|---|---|---|
| onset, yr | 177.14 | 176.12 | 176.40 | 175.44 / 177.10 |
| mean slip, 0 to 40 km, m | 1.400 | 1.392 | 1.398 | 1.398 / 1.419 |
| slip at 0 / 5 / 10 km, m | 3.576 / 3.642 / 3.568 | 3.597 / 3.647 / 3.568 | 3.602 / 3.658 / 3.577 | 3.595 / 3.650 / 3.565 (T 0.02) |
| slip at 12.5 / 15 km, m | 3.024 / 2.221 | 3.041 / 2.216 | 3.078 / 2.225 | 3.104 / 2.223 (T 0.02) |
| peak slip rate, m/s | 18.3 | 20.1 | 8.1 | 8.8 / 9.0 |

- Event 1 agrees: mean slip to 0.6 and 0.1 percent, slip at 0 to 15 km to 0.6 percent (T 0.02; 1.8 at the hypocentre with T 0.05), time to 0.6 percent. Below 16 km the intervals differ (afterslip).
  T changes sem2dpack's mean slip by 0.5 percent, about as much as the two codes differ; it sets sem2dpack's peak slip rate, which therefore is not compared.
- Our own convergence, event 1: 50 m elements give 177.13 yr and 1.402 m at the end of the phase, 100 m 177.14 yr and 1.393 m (0.6 percent; 30 degrees 1.0 percent).
- With h0 0.1 km (T 0.02, 2026-12-23) sem2dpack's event 1 is at 177.15 yr (ours 177.14 / 177.13 at 100 / 50 m; h0 0.2 km 176.12): the difference in time was sem2dpack's element size.
  Mean slip to the end of the event: 1.409 m, ours at 50 m 1.406 m; at 0 / 5 / 10 / 12.5 / 15 km 3.638 / 3.688 / 3.605 / 3.089 / 2.241 against 3.593 / 3.661 / 3.585 / 3.001 / 2.229 m (0.5 to 1.2, at 12.5 km 2.9 percent).
- Event 2 does not agree, and sem2dpack is no reference for it: 264.2 yr, 0.79 m (h0 0.2, T 0.02), 252.5 yr, 0.17 m (h0 0.2, T 0.05), 252.5 yr, small (h0 0.1, T 0.02); ours 287.4 yr, 1.33 m.
  Reason: from event 1 on its normal stress becomes rough from node to node and the roughness grows linearly in time, also where the fault is locked. rms about the 2 km running mean, 1 to 25 km down dip, MPa:
  | t, yr | 170 | 178 | 200 | 230 | 250 |
  |---|---|---|---|---|---|
  | h0 0.1, T 0.02 | 0.004 | 0.016 | 0.323 | 0.738 | 1.008 |
  | h0 0.2, T 0.02 | 0.005 | 0.006 | 0.068 | 0.149 | 0.203 |
  | h0 0.2, T 0.05 | 0.005 | 0.004 | 0.063 | 0.140 | 0.194 |
  | rsf_solve, 100 and 50 m | 0.004 | 0.001 | 0.001 | 0.002 | 0.003 |
  Five times faster at half the element size, so refining makes it worse. At 5 km its normal stress change at 250 yr is 3.7 MPa (h0 0.1), 1.5 and 1.0 (h0 0.2), ours 1.25 and 1.24 at 100 and 50 m. Slip still agrees
  to about 1 percent at 250 yr. That the roughness triggers the early small event is likely, not shown. sem2dpack's later events (354.8 and 431.3 yr with T 0.02, 375.1 and 450.7 with T 0.05) are void for the same reason.
  At 30 degrees the roughness is there from before event 1 (h0 0.1: 1.1 MPa at 170 yr, 5.6 at 230) and event 1 comes at 156.6 yr, as with h0 0.2. sem2dpack's cycle branch can be used on a dipping
  fault to the end of event 1, at 60 degrees, not further. Runs stopped at 301 and 233 yr.
  The open event 3 at 90 degrees is a different matter: the one-sided runs have no normal stress change by symmetry.
- Our own convergence, event 2 (100 / 50 m, slip at the end of the phase): 60 degrees 287.39 / 287.28 yr, 1.329 / 1.326 m; 30 degrees, a small event, 255.26 / 254.39 yr, 0.232 / 0.190 m (18 percent less).
  Converged is not the same as checked: no independent solution for event 2.
- Our later events, 100 m only: 60 degrees 399.2, 510.1 yr, 1.36, 1.34 m (regular); 30 degrees 365.4, 432.9, 557.3 yr, 2.08, 0.27, 2.10 m (large and small in turn).
- 30 degrees: no reference. Ours (fixed code): 176.22 yr, 1.312 m, and 1.326 m with 50 m elements (1.0 percent); event 2 above. sem2dpack with T 0.02: 178.7 yr, 1.403 m at h0 0.4 km (one
  corrupt record at 0.8 yr), 155.5 yr, 1.08 m at h0 0.2 km, and its quasi-static solution diverged afterwards. Its normal stress is rough at the grid scale already in the quasi-static steps before the
  event (0.1 to 1.6 MPa; 0.002 to 0.06 at 60 degrees). h0 0.1 km: 156.6 yr, see above.

# Older tables

Run directories: fd_checks/validation/ (s1: timings of fd_dynamic fsrup, s2: sem2dpack timings,
s2b: BP3 timings, s6: BP3 onset comparison); every run in fd_checks/validation/runs.txt.

## Accuracy (status 2026-12-21)

| case | rsf_solve / fd_dynamic | sem2dpack | result |
|---|---|---|---|
| single rupture, vertical, to the surface, half plane, 30 s, every lag | 100 / 50 / 25 m | 100 m elements, ngll 5 (200 to 100 m changes its potency by 0.1 percent) | potency 1.0033 / 1.0021 / 1.0014; slip on 0.1 to 0.9 Lf within 0.2 to 1.1 percent; rupture time 0.31 / 0.23 / 0.18 s early |
| the same, window tolerance 1e-2 with -fd_tail | 100 m | same | potency 1.017 (the window tolerance, not the element size, sets the error here) |
| step 3 (2026-12-21): half plane against sem2dpack 50 m (graded mesh, ngll 5, 5040 s on one core) | 200 / 100 / 50 / 25 m | | tol 1e-2: potency 1.015 / 1.016 / 1.016 / 1.013 (set by the window tolerance); tol 1e-3: 1.0146 / 1.0097 / 1.0056 / 1.0031, slip on 0.1 to 0.9 Lf within 0.26 to 1.7 percent, decreasing with element size; every lag at 50 m: 1.0011 (the same 50 m at tol 1e-3: 1.0056, so most of that excess is the window). Rupture times, median fd - sem: -329 / -249 / -166 / -113 ms (tol 1e-3), shrinking with refinement (nucleation; see the README of sem2dpack_rupture) |
| step 3: whole plane against sem2dpack 50 m (10688 s on one core) | 200 / 100 / 50 / 25 m, tol 1e-2 | | potency 1.0145 / 1.0080 / 1.0048 / 1.0032, slip on 0.1 to 0.9 Lf within 0.2 to 3.1 percent (largest near the top) |
| BP3-FD 90 degrees, event 1, slip over the same interval | 100 / 50 m | h0 0.2 km, one-sided | 0 to 15 km: within 1.2 to 3.8 / 0.7 to 1.4 percent; rupture times at the stations within 0.1 to 0.3 s; state before the event (theta, V, tau) the same to about 0.05 in log10 and 0.03 MPa |
| BP3-FD 90 degrees, events 1 to 2 | 100 / 50 m | one- / two-sided | 91.67 / 91.70 yr against 91.48 / 91.85 yr |
| BP1 antiplane, event 1 | 50 m | h0 0.2 km | slip at 0 to 15 km within 0.4 to 4.5 percent, mean 1.5650 against 1.5656 m (not yet redone with the same-interval definition) |
| BP3-FD 90 degrees, afterslip after event 1 | 50 m | h0 0.2 km, one-sided | slip at 17.5 / 20 / 25 km from 36 days to 1 yr after onset within 1.3 to 2.0 / 1.0 to 1.5 / 0.5 to 1.2 percent, slip rates within 0.03 in log10 (0.1 at 25 km after 0.5 yr); at 3 and 10 yr within 0.8 and 0.4 percent (cmp_afterslip.py; s6/afterslip_dz50.png) |
| BP3-FD 90 degrees, events to 600 yr | 100 / 50 m | h0 0.2 km one- and two-sided, h0 0.1 km one-sided (to 420 yr) | events 1, 2 agree; event 3: sem2dpack 368.3 yr (h0 0.2) and 391.6 yr (h0 0.1), rsf_solve 395.6 / 409.2 yr (100 / 50 m), 393.3 yr (100 m, -rtol 1e-8): not converged in either code (fd_plan.md, 2026-12-21) |
| BP1 antiplane, events to 600 yr | 100 / 50 m | h0 0.2 km | intervals 105.4 / 106.2, 118.9 / 118.9, 112.9 / 112.8 yr against 104.5, 119.4, 112.8; mean slip per event within 1.7 percent |

The BP3 runs at 90 degrees above used -fd_tol 1e-2 (before the 1e-3 default of 2026-12-21).

Open: dipping faults (running); dips below 30 degrees, curved faults and pairs of faults in the half
plane are not checked against an independent solution (done since: fd_2d_validation_matrix.md).

## Speed (status 2026-12-20; walter, AMD 64 cores; times are wall clock)

sem2dpack (master) runs on one thread: its process has one thread with OMP_NUM_THREADS=8 (the solver
loop is not parallel), so its times are single-core times.

Single rupture (fsrup, half plane, 15 km, 30 s):

| run | cores | tables | marching | wall | memory |
|---|---|---|---|---|---|
| fd_dynamic 200 m, tol 1e-2 | 8 threads | 3.9 s | 0.7 s | 4.6 s | 54 MB |
| fd_dynamic 100 m, tol 1e-2 | 8 threads | 18.2 s | 8.6 s | 26.8 s | 378 MB |
| fd_dynamic 100 m, tol 1e-2 | 1 thread | 137.4 s | 25.3 s | 162.7 s | 381 MB |
| fd_dynamic 100 m, every lag | 8 threads | 23.4 s | 14.0 s | 37.4 s | 394 MB |
| fd_dynamic 50 m, tol 1e-2 | 8 threads | 107.5 s | 88.1 s | 195.7 s | 2.87 GB |
| fd_dynamic 50 m, every lag | 8 threads | 148.2 s | 161.6 s | 309.9 s | 2.95 GB |
| whole plane 100 / 50 m, tol 1e-2 | 8 threads | 0.7 / 2.6 s | 0.9 / 12.6 s | 1.7 / 15.2 s | 22 / 73 MB |
| sem2dpack h 200 m (graded mesh, 28696 elements) | 1 | | | 356 s | 122 MB |
| sem2dpack h 100 m (graded mesh, 51496 elements) | 1 | | | 1302.6 s | 215 MB |

Where the time goes in the half plane: the reflected-wave part of the dense tables. The direct part
alone builds in under 1 s at 100 m with 20 MB (whole plane); the half plane needs 18 s and 378 MB.
The window tolerance saves little there (50 m: 2.87 against 2.95 GB), because the reflected window
(-fd_hpdwn_win 1.5 times the image S time, here most of the 30 s) and the direct lags up to it
are kept for every pair. Shortening the reflected window saves little time and costs accuracy (100 m:
-fd_hpdwn_win 1.5 / 1.0 / 0.75 / 0.5: 25.3 / 23.3 / 21.6 / 17.4 s, top slip 10.22 / 10.36 / 10.52 /
10.82 m against 10.05 m with every lag).

BP3-FD 90 degrees, 100 m, to 190 yr (one event), 8 threads: run 389 s, of which phase 1 159 s
(history sums 149 s: dense products 122 s, their prefix moments 27 s) and about 230 s set-up
(mostly the table build). -fd_ctol 1e-7 / 1e-6 / 1e-5: lag data 492 / 424 / 350 MB, phase 159 / 154 /
132 s, results identical (mean slip 1.5088 m). The lag values are single precision already.
sem2dpack BP3 (h0 0.2 km, cycle branch) to 300 yr: 3898 s ("solver MPI time", one rank).

Interim conclusion on speed: in the whole plane the FD is fast (Toeplitz tables, FFT convolution).
In the half plane, single-core cost at equal accuracy is of the same order as sem2dpack's (100 m
every lag about 230 s on one core, by the ratio of the 8-thread times, against sem2dpack 200 m 356 s,
which is closer to its converged value); the reflected-wave tables are the reason, and they are
the target of any speed-up.

Series of 2026-12-21 (s2t; half plane, 15 km, 30 s, tol 1e-2; the other socket was loaded), wall s:

| element | 1 thread | 4 | 16 | 32 | whole plane (1 or 32 threads) | sem2dpack, one core |
|---|---|---|---|---|---|---|
| 200 m | 25.6 | 6.7 | 2.1 | 2.1 | 0.2 | 356 |
| 100 m | 157 | 40.9 | 13.3 | 9.6 | 1.3 | 1303 |
| 50 m | 1226 | 308 | 92 | 63 | 13.7 | 5040 |
| 25 m | - | - | 1074 | 674 | 112 (32) | - |

tol 1e-3 costs 10 to 20 percent more. Equal element size is not equal accuracy: sem2dpack has four node
intervals per element and is within 0.1 percent of its 100 m result at 200 m. The interim conclusion
above stands. Not done from the plan: MPI scaling, the cost-against-accuracy figure.
