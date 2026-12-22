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
Independent references for dipping cycles are missing: sem2dpack's cycle branch blew up at the first event (60 degrees) without
Kelvin-Voigt rows.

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

Not checked: dips below 10 degrees that reach the surface; non-parallel faults against an independent code (their tables are checked
statically, and by Cagniard-de Hoop against DWN); faults that join; rate-and-state single ruptures against an independent code.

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
plane are not checked against an independent solution (HANDOFF.md, section 4, item 3).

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
