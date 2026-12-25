# 2-D FD code: what is validated, what failed, what is untested

Started 2026-12-23. One row per code path. "Independent" = another code or an exact solution; our own convergence or DWN-against-CdH tests do not count as such.
The fixes below are in src since 2026-12-24 08:52 (patch: fd_checks/build_floor/fd_fixes_20261224.patch). Runs named v3 / v4 used private builds: v3 = src of a1b90ab plus the fixes, v4 = v3 with the floor of elements
that start below it corrected. Checked after applying it (fd_checks/patch_check): run_tests.sh all, 83 passed, 0 failed, 0 skipped; QD of the old and new binary byte-identical (BP3 30 thrust, 60 normal, 200 m, 600 yr);
FD of the new binary and v4 byte-identical (BP3 30 thrust, 3 events; PD13 500 m evolving stress, 2 events, 8 ranks), v3 and v4 too (PD13 event 1).
The slip law in 2-D FD phases (-state_law 2) was added to src after that by another session; aging-law FD output unchanged by it (BP3 30 thrust, their check). The slip law is not covered by this table.
Details in fd_2d_validation.md, fd_2d_best_practices.md.

## Assessment of the night 2026-12-24/25 (tests with exact or published solutions first)

1. **Friction with full elastodynamics, exact.** Linear response of steady sliding after a perturbation of the state (Rice, Lapusta and Ranjith, 2001), solved by Laplace transform, no free parameter; benchmarks/fd_exact
   (stab.c, run_stab.py: the marcher and tables of rsf_solve compiled from src). Relative rms error of the slip-rate history, 200 / 100 / 50 / 25 m, V0 0.1 m/s: in-plane 9.0 / 2.6 / 0.69 / 0.18, antiplane 8.5 / 2.2 / 0.59 / 0.15
   percent; 0.01 m/s: 0.9 / 0.23 / 0.06 / 0.02 and 1.2 / 0.30 / 0.08 / 0.02; 1 m/s: 13 / 5.7 / 2.1 / 0.7 and 13 / 5.6 / 1.9. Second order. Growth or decay within 0.1 percent on both sides of the critical wavelength
   (0.8 to 4 times it). Whole plane, one straight fault, constant normal stress, amplitudes small. The slip law gives the same, exact, linear response (merged source).
2. **Free surface, dip and normal-stress coupling, quasi-static, published theory.** Critical length of a rate-weakening patch at h / Lb 0.1 (Silver and Ciardo, 2026): our half-plane matrices give kappa 0.3617 for a 30 degree
   reverse fault (theirs 0.362), 0.4364 antiplane (0.436), 0.57889 deep (0.57889): benchmarks/fd_exact/patch_stability.py. rsf_solve in QD (patch_stability_qd.py): perturbations decay at Lc/Lb 3.6 and grow at 3.7 (3.62);
   normal fault 4.4 and 4.5 (matrices 4.36), no coupling 3.9 and 4.0 (3.95). So the size and the sign of the coupling are right for thrust and normal faults.
3. **Resolution decides whether a cycle means anything.** BP3 30 degrees with nearly equal time steps (-fd_cfl 0.44 to 0.56; fd_checks/ens_bp3): at 200 m (2.0 cells in Lambda0) event 1 is the same (1.30 m), event 2 comes between
   248 and 273 yr with 0.10 to 1.17 m, and the sequences have nothing in common. At 100 m (4.0 cells) event 2 is 257.6 to 259.9 yr, 0.97 to 0.99 m in four of five runs and stops early in one (0.52: 253.7 yr, 0.15 m).
   **At 50 m (8 cells) the default step gives 257.8 yr and 0.97 m, but 0.48 and 0.52 give 256.6 yr, 0.23 m and 256.1 yr, 0.18 m: the rupture stops at 5 to 7 km instead of reaching the surface. Event 2 is not converged; the
   agreement of 100 and 50 m at the default step (first noted here as convergence) does not show it.** Event 1 differs by 0.3 to 0.5 percent in mean slip between these runs, enough to decide event 2. The 25 m run, default step, starts
   event 2 at 256.64 yr after 1.342 m in event 1, like 0.48 at 50 m and unlike the default at 50 m, and **it stops early: 0.216 m, about 5 km from the surface (2026-12-25 01:40)**. So the small event 2 is the better resolved result, the 0.97 m at the default step with 100 and 50 m was wrong. **The state decides, not the rupture** (crossed runs at 50 m from the states about 4500 s before event 2, fd_checks/bp3_state/ev2_50): from the state of the default
   run event 2 is 0.970 and 0.972 m with steps 0.50 and 0.52, from the state of the 0.52 run 0.184 and 0.184 m. The state of the 0.48 run with step 0.50 gives 0.227 m, as the 0.48 run itself. So the FD phase from a given state is reproducible to 0.2 percent; the two states differ by 0.06 MPa in mean shear
   stress above 15 km. Slip of event 1 at 25 m, default step (3.479, 2.872, 2.187 m at 10, 12.5, 15 km), lies with 0.48 and 0.52 at 50 m (3.472 to 3.480, 2.868 to 2.874, 2.183 to 2.189), not with the default at 50 m (3.464, 2.857,
   2.171). That event 2 stops early at 25 m too was predicted from this before the
   run got there. The 25 m state put on 50 m cells gives 0.212 m with 0.50 and 0.52, against 0.216 m in the 25 m run itself. 25 m with 0.52: event 1 1.346 m, event 2 starts at 256.04 yr; that phase was cut off to free the host and repeated from its state 4854 s before onset (ev2_50/s25_0.52): **0.178 m, small too (2026-12-25 07:30)**. So 25 m gives the small event with both steps. **sem2dpack from the same two states (independent code, h0 0.2 and 0.1 km) does the same:** from the state of the default run it breaks the
   whole fault (2.085 and 2.069 m at 12.6 km, ours 2.057; 2.601 and 2.603 m at 2 km, ours 2.600), from the state of the 0.52 run it stops at the same depth (0.922 and 0.903 m at 12.6 km, 0.594 and 0.508 at 7.5 km, 0 at 5 km;
   ours 0.893, 0.464, 0). So the rupture on a dipping fault is right also at its threshold.
   **All conclusions drawn from single events after the first at 200 m are withdrawn** (tolerances, DWN against Cagniard-de Hoop, with and without the head wave: event 3 at 362 to 377 yr is within the scatter).
4. **Means are robust where sequences are not.** Mean recurrence of BP3 30 degrees between event 3 and the last one before 965 yr (the same window for all; mean +- spread over runs with different
   steps): 92.5 +- 5.9 yr over nine runs at 200 m, 93.7 +- 3.7 over five at 100 m, 93.4 +- 0.5 over three at 50 m (93.9, 93.0, 93.4 at 0.50, 0.48, 0.52), slip 1.10, 1.15, 1.15 m; the scatter shrinks with the elements, the mean stays.
   At 50 m no small event after event 2 (to 960 yr); QD 75.6 yr
   (periods 64.7 and 86.6 yr in turn, the same at 100 and 50 m; Erickson et al., 2023: about 65 and 80). FD/QD at 50 m 1.23 to 1.24, not the 1.35 of the single 200 m run.
5. **Cascadia PD13 (4.7 cells at 500 m), eight time steps from 0.44 to 0.54, 7300 to 7600 yr (fd_checks/ens_cas/stats.py):** events 1 to 3 alike in all (times within 10 yr, slip within 1.6 m), then the runs part: 111 yr apart at event 4,
   253 at event 10. The settled cycle is robust: 790 +- 14 yr, 18.1 +- 0.6 m (spread over runs), FD/QD **1.49 +- 0.03** in recurrence and **1.54 +- 0.05** in slip; 250 m, one run: 1.48 / 1.51. With **fixed** normal stress four steps repeat the same 11 events (7 yr, 0.1 m), FD/QD 1.30 / 1.39. PD07 evolving: 250 and 500 m give the same four events (10 yr, slip within 5 percent). PD06 evolving too (times within 1 yr of the range of five time steps at 500 m, slip within 5 percent of their mean, 2026-12-25). With steps 0.48, 0.50, 0.52 PD07 and PD06 (500 m, evolving) repeat their sequences (events within 26 yr, slip within 1 m); settled FD/QD 1.09 / 1.21 to 1.22 and 1.07 / 1.18. Of the evolving PD13 runs, four settle to equal events (788 to 790 yr),
   the others alternate or wander about the same mean.
6. **The time step.** -fd_cfl 0.5 is stable and has the least noise, but its slip is less accurate than at 0.48 and 0.52 against the spectral code (in-plane, 100 and 50 m) and sem2dpack (BP3 state A, 100 m); a change of the in-plane default to 0.52 is proposed (table below), Thor decides.

   | in-plane test, error against the reference | 0.48 | 0.50 | 0.52 |
   |---|---|---|---|
   | TPV14-2D branch, rms slip rate against SeisSol, mean of 7 stations, 100 / 50 m | 29 / 8.6 % | 48 / 22 % | 17 / 5.4 % |
   | TPV210-2D dip 60, rms slip rate, 100 / 50 m | 21 / 15 % | 28 / 20 % | 18 / 13 % |
   | the same, slip at 3 s, mean of the stations | -3.8 / -1.1 % | -8.3 / -3.0 % | -2.1 / -0.6 % |
   | TPV12-2D dip 60, rms slip rate, 50 m, against six to nine other codes | 7 to 16 % | 6 to 15 % | 8 to 16 % |
   | whole-plane cycle, event 1, rms slip against the spectral code, 100 / 50 m | 42 / 17 mm | 62 / 28 mm | 33 / 12 mm |
   | BP3 30 degrees, state A, rms slip against sem2dpack h0 0.1 km, 100 / 50 m | 18 / 12 mm | 23 / 14 mm | 17 / 11 mm |
   | exact friction + elastodynamics, 0.01 m/s, 100 m | 0.19 % | 0.23 % | 0.20 % |
   | the same, 0.1 m/s, 100 m | 2.4 % | 2.6 % | 2.7 % |
   | exact expanding crack, slip-rate noise, 100 m | about 78 % | 39 % | 79 % |

   So 0.5 is worse where fronts are sharp, better in TPV12 and in the noise of the exact crack, i.e. it damps short waves more. TPV14 at 100 m over the step: 21 (0.46), 29 (0.48), 44 (0.495), 47 (0.499), 48 (0.500), 39 (0.501),
   28 (0.505), 18 (0.51), 17 (0.52), 19 (0.54), 22 percent (0.60): a peak at 0.5, not rounding. At 0.5 the S wave from the ends of an element reaches its centre after exactly one step; that this is the reason was not tested.
   Antiplane: no such difference (exact test, whole-plane cycle); 3-D not tested. fd_checks/cfl_test/tpv (ev.py, ev14.py); fd_dynamic itself has 0.5 fixed. Private copy of the merged source with 0.52 in-plane (fd_checks/build_52, 2026-12-25): 82 of 83 checks
   pass (unit, ruptures, rsf, mpi); the sequence against the prototype failed on its step count only (1949, 2000 to 2030 expected) and passes with -fd_cfl 0.5, the prototype's step. Patch ready, not applied: inplane_cfl052.patch there. In-plane steps below about 0.4 are unstable (0.25 and 0.125 fail within 30 s of rupture; known, Tada and Madariaga, 2001). Exact expanding crack: slip error 0.2 to 0.5 percent at 100 m for
   all steps from 0.42 to 0.58, slip-rate noise in-plane smallest at 0.5 (39 percent of the mean rate against 78 and 79 at 0.46 and 0.52). In ruptures with friction 0.5 gives 0.5 to 1 percent less slip than its neighbours at 200 and
   100 m (2 percent less at the lower end), on BP3 and in the whole plane, and at 100 m is further from the spectral code (event 1 rms 55 against 26 mm) and from sem2dpack (12.6 km: -2.7 against -2.2 percent). Both choices go to the same
   limit in the exact test and in the BP3 event from a given state (state A, slip at 12.60 km, the same place in all: 2.120 m at 0.50 and 2.129 to 2.132 at the others with 100 m, 2.141 at 0.50, 2.146 and 2.149 at 0.48 and 0.52 with 50 m; an earlier version of this line compared element centres
   25 m apart): 0.5 only gets there more slowly. sem2dpack, h0 0.2 km: 2.179 m, so ours is 2.3 to 2.7 percent below at 100 m and 1.4 to 1.7 at 50 m, still closing; it does not matter whether slip is taken at 15 s or at the end of the
   phase. sem2dpack's own spread: h0 0.1 km gives 2.173 m (-0.3 percent), damping
   time 0.05 s for 0.02 s gives 2.135 m (-2.0 percent). Against h0 0.1 km ours at 50 m is 1.1 to 1.5 percent below. The damping of sem2dpack lowers its slip, so without any it may be higher; that limit was not run. Whole plane at 50 m, against the spectral code with 29.3 m: mean slip of event 1 -0.57 / -0.33 / -0.24 percent and
   of event 2 -1.00 / -0.77 / -0.68 at 0.50 / 0.48 / 0.52, rms 28 / 17 / 12 and 53 / 40 / 35 mm; peak slip rate of event 2 -32 / -25 / -16 percent. The step multiple (-fd_xi 0.25) leaves 7 to 8 percent error in the exact test at 0.01 to 0.03 m/s, whatever the element size (1.3 percent at
   0.1); BP3 event 1 changes by less than 0.05 percent, later events within their scatter.
7. **Marginal events.** Event 5 of the in-plane cycle: from the state of the 25 m run the event converges, 1.276 / 1.286 / 1.289 m at 100 / 50 / 25 m, the last a control that also repeats the 25 m cycle; from the state of the 50 m run it is an earthquake on 50 and 100 m elements and a slow
   transient (10^-7.5 m/s) on 25 m, also in QD. Whether it nucleates is on the edge; once it does, 50 m resolves it. Such events cannot be used to compare codes one by one.
8. **Copies of the fault in the spectral code** (Thomas et al. set-up, five runs of 2600 yr each): one event per 146 +- 7 yr at 480 km, 153 +- 6 at 960 km. No measurable effect; not the explanation of anything.
9. **Resolved Thomas geometry (L 26 mm, 36 GPa) against sem2dpack, 2600 yr, second mesh of sem2dpack done 2026-12-25:** first event 171.9 yr, 13.91 m (50 m) against 170.3 yr, 13.98 and 14.02 m (h0 0.25 and 0.5 km). The sequences after it
   do not compare: sem2dpack's own two meshes part at event 2 (312.9 against 336.0 yr) and differ by 33 yr at the second large event, so the agreement of our 50 m run with the 0.5 km mesh over 1000 yr is no proof. Statistics: events that break both segments every
   333 +- 15 yr (ours, 50 m), 300 +- 52 (100 m), 369 +- 53 and 347 +- 31 (sem2dpack 0.25 and 0.5 km; standard errors, 6 to 8 intervals), slip 12.6, 10.8, 12.1, 13.5 m (+- 0.6 to 1.0); no difference beyond the scatter.

## Defects found on 2026-12-23 (code audit and new benchmarks)

| # | defect | affects | evidence | fix | effect |
|---|---|---|---|---|---|
| 1 | reflected S-P-S head wave missing beyond the critical angle (X/H > 0.71, fd_hpcdh.c) | in-plane half plane: single faults dipping less than about 55 degrees near the surface, all pairs of separated faults; fixed and evolving normal stress alike | exact Laplace integral: reflected stresses up to 33 percent off, 1e-5 or better with the term | cdh_head | single rupture 0 to 0.3 percent in slip, two 30 degree thrusts 2 to 3 percent; BP3 30 degrees: see below |
| 2 | -sigma_floor not applied in the friction solve (fd_march.c) | evolving normal stress, phases with the floor warning | stress and slip rate of opposite sign on PD07 element 1279 | sigma_floor_solve | PD07 250 m event 1: flips gone; PD07 500 m: events 0 to 6 percent, times up to 1 percent |
| 3 | normal stress in the friction solve one iteration behind (up to 3e-2 to 5e-2 relative) | evolving normal stress | residual of the friction law | rsf_correct iterates | BP3 30 degrees: peak slip rate 4 to 12 percent, slip 1 percent |
| 4 | record of slip rates that seeds the history wrong at its last entries | all FD phases | code reading, 5 percent of the initial history stress | computed from the state, entry at the switch | alone, antiplane BP1-FD 50 m, 3 events: times 3e-4 yr, slip below 1e-4 m, peak slip rate up to 1.8 percent; alone in-plane or in long sensitive sequences: untested |
| 5 | b = 0 gives NaN state in FD | runs with b = 0 | audit run | guard | such runs were wrong |
| 6 | slip weakening: negative normal stress gives negative strength | fd_dynamic only | reading; needed by TPV210-2D | max(sigma, 0), cohesion added | |
| 7 | Newton failures of the friction solve silent; Toeplitz tables of different FFT length accepted | | | reported; refused | none seen |

Second review of the patch by an independent reader (2026-12-24): no serious defect in it; changed after it: the floor of an element that starts a phase below -sigma_floor is its starting value
(the first version of fix 2 raised its strength to 1 MPa at the switch, the QD part does not; the Cascadia sections start at 5.5 MPa or more), an MPI leak, the build without OpenMP, messages, help.
Left open by it: the iteration of fix 3 tests the normal stress, not the state (1 against 12 solves: peak rate 0.4 percent in its test); slip weakening (test drivers) uses the normal stress of the guessed
rate (34 kPa of 1.9 MPa at the top station of TPV12 at 400 m); MPI ranks on different CPU types untested. 3-D, not touched: -sigma_floor is not used (clipped at 0, a zero can be handed back to QD),
the record defect 4 and b = 0 are still there.

Open from the audit, not fixed: -fd_lmax below the validity of the tail series; -rsf_catalog and -rsf_rupture_time miss FD events; a restart above -fd_vsw runs the event QD; hand-back
offset eta V (457 Pa per phase); -limit_sigma, -rd_fac, -fd_dt_restart not honoured in FD phases; static gate blind to the sign of distant pairs.

## What defect 1 does to cycles (2026-12-23 night)

| run | events (yr; mean slip, m) |
|---|---|
| BP3 30 degrees thrust, 50 m, all fixes | 176.2 1.34; 257.8 0.97; 345.3 1.06 (default step; at 0.48 and 0.52 event 2 stops early: 0.23, 0.18 m, assessment point 3) |
| BP3 30 degrees thrust, 100 m, all fixes | 176.2 1.32; 258.1 0.97; 362.3 1.30; 443.1 0.94; 526.9 1.02 |
| the same, normal stress not iterated (without 3) | 176.2 1.32; 258.2 0.98; 361.5 1.30; 442.7 0.95 |
| the same, without the head wave (without 1) | 176.2 1.31; 255.2 0.27; 363.1 2.00; 432.3 0.78; 547.8 1.53 |
| code before | 176.2 1.31; 255.3 0.23; 365.4 2.08; 432.9 0.27; 557.3 2.10 |
| 200 m, all fixes / without the head wave | 273.2 1.17; 377.0 1.28 / 272.3 1.15; 365.1 1.12 (events 2, 3) |

Event 2 is near its limit. The head wave does not decide it directly: from one and the same state before event 2 the runs with and without it give the same event (0.975 / 0.974 m, and 0.269 / 0.269 m
from the other state). It changes the stress left by event 1, and that puts event 2 on one or the other side. Test against sem2dpack from the same states (benchmarks/sem2dpack_bp3/mk_state_event.py,
cmp_state_event.py; fd_checks/bp3_state): state A (258.06 yr): slip -1.0 to +0.2 percent above 10 km, -2.7 / -2.1 at 12.6 / 15 km at 100 m, both to the surface. State B (255.16 yr): sem2dpack and rsf_solve
at 50 m run to the surface, rsf_solve at 100 m stops at 5 km. At 50 m: final slip -1.5 percent of sem2dpack (h0 0.2 km) to 10 km, -2.8 at 12.6, -6.6 at 15 km; while the rupture runs (4, 6 s) within 0.1 to 3 percent of
h0 0.1 km. So 100 m is too coarse for an event near its limit.
State A at 50 m (A30_m2) against h0 0.2 km: -1.1 percent at the surface, +0.1 at 7.5 km, -2.1 / -1.5 at 12.6 / 15 km (100 m: -2.7 / -2.1).
Event 3 is not converged: 377 / 362 / 345 yr at 200 / 100 / 50 m (events 1 and 2 are, 100 to 50 m: 0.3 yr, 1 percent). Whether mean recurrence and slip are: long runs under way (fd_checks/bp3_v4).
At 200 m: 377.0 yr; 374.9 to 377.1 with other tolerances. With the independent DWN tables 372.6, 377.0, 362.4 yr at -fd_hpdwn_q 4, 8, 16 (event 2: 272.7, 272.5, 270.2 against 273.2 yr with Cagniard-de Hoop).
**Correction 2026-12-24:** an earlier version called this settled from the agreement at q 8; q 16 shows that was no evidence. Event 1, which starts from the same state in all runs, agrees within 0.3 percent in slip (rms 4.0, 1.1, 2.6 mm
of about 3 m at q 4, 8, 16, not monotonic in q). The states at 230 yr of the four runs continued with the Cagniard-de Hoop tables alone (fd_checks/dwn_vs_cdh) give event 2 at 273.23 / 272.72 / 272.46 / 270.16 yr and event 3 at
377.0 / 376.4 / 375.2 / 362.9 yr (from Cagniard-de Hoop, q 4, 8, 16): the state left by event 1 decides, a difference of 0.1 to 0.3 percent in event 1 becomes 3 yr in event 2 and 14 yr in event 3. Times of single later events of this
set-up are therefore no test of the tables; event 1 and the tables themselves are. Tables compared directly (30 degrees, 50 elements of 200 m to the surface, 330 lags, test_fd_hpdwn_batch; relative to the pair's largest value): DWN goes to Cagniard-de Hoop as q grows, time mean 1.7e-3 / 7e-4 / 3e-4 / 1e-4 (rms over
pairs), last 30 lags 6.7e-3 / 2.8e-3 / 1.1e-3 / 4e-5 at q 4 / 8 / 16 / 32. So the two tables agree and the DWN runs differ through their own error, largest at late lags.
**Open, found 2026-12-24:** single lags differ by up to 76 percent at every q (20 of 2500 pairs above 20 percent, all at a wave front, with shallow elements): the response has pulses narrower than a time step there and the tables take
point samples, which hit or miss them. Time integral of the samples against the mean over one lag (converged with 16 samples per lag): off by more than 5 percent for 38 (shear) and 45 (normal) pairs, but at most 6e-4 per receiver for
a uniform slip rate. Test with lag means in place of samples (private build, fd_checks/dwn_vs_cdh/build): event 1 at 200 m 0.6 to 1.4 percent less slip, peak slip rate 19.5 against 21.9 m/s, event 2 then 0.12 m at 248 yr. Which is
nearer the truth is not known; a smaller step cannot decide (-fd_cfl 0.25 is unstable in mode II, fd_plan.md). Steps of 0.42 to 0.58 and 100 m cells with both versions: running.
Long runs (bp3_v4/*_long, bp3_summary.py), intervals from event 3 on; the slip is that of the events ending them; +- standard deviation of the single intervals:

| elements | until, yr | intervals | recurrence, yr | slip, m | FD/QD recurrence (QD 75.4, 75.6, 75.6) | pattern |
|---|---|---|---|---|---|---|
| 200 m | 1500 | 11 | 101.9 +- 11.0 | 1.24 | 1.35 | 104 yr, disturbed twice |
| 100 m | 1500 | 12 | 91.5 +- 9.1 | 1.06 (with a last event of 0.29) | 1.21 | large and small in turn, the contrast growing from 885 yr on until the event at 1460 yr stops early |
| 50 m | 920 | 6 | 93.9 +- 2.8 | 1.15 | 1.24 | 96.4 and 91.0 yr in turn |
| 100 m, same window as 50 m | 920 | 6 | 90.1 +- 8.0 | 1.10 | 1.19 | |

So 100 and 50 m agree in mean recurrence to 3 to 4 percent and in slip to 5 to 8, 200 m is 9 percent too long. Single events and the size of the alternation are not converged at 100 m. Not tested: whether the 50 m
sequence also loses its regular pattern after 920 yr, and 50 against 25 m (25 m to 460 yr running, bp3_v4/long25.sh).
Other BP3 cases at 100 m with all fixes, one element size only (bp3_v3/*_all; onset yr, mean slip m): 60 thrust 177.1 1.39, 287.4 1.33, 399.1 1.36, 509.8 1.34 (110.9 yr); 60 normal 194.5, 292.1, 392.9, 493.5 1.23,
594.1 1.23 (100.6 yr); 90 183.9 1.52, 275.8 0.94, 403.8 1.76, 492.1 0.30 (event 4 stops early: marginal, needs 50 m; **50 m, 2026-12-25: 183.9 1.52, 275.8 0.94, 387.2 1.53, 479.0 0.94, 591.1 1.53, two sizes in turn, no early stop**; default step only, 0.48 and 0.52 running); 30 normal 206.7, 318.3, 420.8 1.29, 538.7 1.46 (102.6 to 117.8 yr, no pattern yet).
Cascadia PD13 at 250 m: see cascadia_2d_qd_fd.md, section 7. PD13, 500 m, mean from event 2 on: evolving 855 yr / 19.9 m (before 832 / 20.3), fixed 770 yr / 17.8 m (741 / 17.4). FD/QD for evolving stress 1.62 in recurrence (1.57), 1.69 in slip. PD07 evolving: recurrence 605 yr, slip 15.4 m (before 561 / 14.8), FD/QD 1.13 and 1.20 (1.05 / 1.16); PD06 593 +- 36 yr, 14.2 +- 3.7 m, 1.11 / 1.15 (570 / 14.1, 1.07 / 1.14; intervals from the second large event on). Both now have
large and small events in turn (PD07: 27.4, 8.8, 22.0, 11.5, 19.2, 12.4, 18.6 m), the contrast fading. At 500 m that is not to be trusted event by event; 250 m is queued.

## Code paths

| path | independent reference | result | status |
|---|---|---|---|
| friction with elastodynamics, whole plane, both modes, linear | exact (Rice et al., 2001) | second order in the element size, 0.7 percent at 50 m and 0.1 m/s; point 1 above | validated, exact |
| static half plane, dipping, normal-stress coupling | Silver and Ciardo (2026), critical lengths | three digits; rsf_solve QD on the right side of it for thrust and normal; point 2 above | validated |
| antiplane, whole plane, RS cycles | spectral code sbi_thomas2014.c; Thomas et al. 2014 | event 1 slip 0.1 percent; event rate 160 against 156 yr (spectral, copies 960 km apart), crossings 53 to 56 against 57 percent; with copies 480 km apart the spectral code gives 125 to 130 yr at 58.6 m and 147 +- 16 at 29.3 m, the paper 136; ensembles of five runs: 146 +- 7 and 153 +- 6 yr, so the copies make no measurable difference | validated |
| antiplane, half plane, RS cycles | BP1-FD (SEAS; Jiang's two domain sizes extrapolated to an infinite one, error as 1/L^2) | 12 events to 1454 yr (50 m), all within 0.2 yr: 196.36, 302.55, 421.43, 534.25, 650.25, 764.62, 879.81, 994.60, 1109.58, 1224.47, 1339.40, 1454.31 against 196.35, 302.73, 421.59, 534.33, 650.39, 764.68, 879.92, 994.66, 1109.66, 1224.53, 1339.46, 1454.36 | validated |
| in-plane, whole plane, RS cycles | spectral code, mode II kernel (checked in Laplace space, 4e-7) | ours 50 m, against 58.6 m with copies 960 / 1920 km apart and 29.3 m with 960 km: largest slip of event 1 -0.3 / -0.4 / -0.5, event 2 -0.7 / -0.5 / -0.9, event 3 (0.3 m) +5 / +12 / +6, event 4 +0.8 / +4.4 / +0.3 percent, times within 1.1 yr; event 5 -14 / -11 / -14 percent (1.11 m against 1.24 to 1.29), ours 1.22 m at 100 m, so ours is not converged there. **25 m (2026-12-24, 52 yr):** against 29.3 m with 960 km largest slip of events 1 to 5 -0.1 / -0.4 / -0.6 / -1.2 / +0.5 percent, times within 0.27 yr, peak slip rate of event 5 +8 percent, its rms slip difference 0.011 m; the spectral runs themselves give 1.238 (58.6 m, 1920 km), 1.291 (58.6 m, 960 km), 1.282 m (29.3 m, 960 km). Ours goes 1.22, 1.11, 1.29 m at 100, 50, 25 m, not monotonic, so agreement at 25 m alone does not show convergence; event 5 from the state of the 25 m run 1.1 yr before it (`fd_checks/thomas2014/ev5_state`): 1.276 / 1.286 m on 100 / 50 m cells against 1.289 in the 25 m run (rms 18 / 3.5 mm); from the state of the 50 m run: 1.194 / 1.176 m against 1.176. So 50 and 100 m resolve the event, the difference comes from the state left by the earlier events (25 m elements from the 50 m state: no earthquake, point 7 above) | events 1 to 4 validated; event 5 agrees at 25 m; it is marginal (point 7 above) |
| RS march and hand-over, uniform slip | exact ODE | converges, V at equal slip within 20 / 9 / 5 percent at 200 / 100 / 50 m, where L/V is below the time step; the runaway less than one step late; slip 1e-3 | validated |
| in-plane, half plane, vertical | sem2dpack | single rupture 0.1 to 0.5 percent, BP3 90 degrees events 1 and 2 about 1 percent | validated |
| in-plane, half plane, dip 60, evolving sigma, to the surface | SCEC TPV210-2D and TPV12-2D (five and more codes) | slip at 8 s against 6.25 m elements: TPV12 0.0 to 0.2 percent at 100 m, 0.00 to 0.07 at 50 m; TPV210 0.0 to 1.1 at both; stresses to 0.3 MPa off the surface. While the rupture runs (3 s) 100 m is 1 to 12 percent behind, 50 m half of that | validated |
| the same, dip 30 and 15 (head wave) | sem2dpack | single ruptures: +0.7 (30 thrust), +1.2 (30 normal), +1.0 / +1.1 percent (15) | validated for one rupture |
| two parallel dipping faults, half plane | sem2dpack | 30 degrees thrust +1.1 / +1.6 percent (without the head wave -1.6 / +1.5) | validated for one rupture |
| non-parallel faults (branch), whole plane, evolving sigma | TPV14-2D, TPV15-2D (SeisSol with the same 100 m gap, FaultMod) | slip at 8 s, 50 m elements: within 1.5 percent of SeisSol at all 7 stations of TPV14 and all but one of TPV15; 100 m: up to 3.8 percent; the two SeisSol runs (gap 100 m or none) differ by up to 15 percent on the branch, so the gap must be the same. TPV15 main fault 2 km beyond the junction: late slip 0.25 (50 m) to 0.52 m (100 m) against 0.05; 0.04 with a 50 m gap | validated, that station open |
| curved fault, whole plane, RS, evolving sigma | Romanet and Ozawa 2021 | 0.8 percent | validated |
| RS cycles on a dipping fault, half plane | sem2dpack: 60 degrees event 1 from the start of the cycle (0.2 percent), 30 degrees event 2 from our state before it (two states) | 1 percent in slip above 10 km, 2 to 7 below, at 100 m or, for an event near its limit, 50 m; the time between events is the QD part (BP3-QD). Published FD cycles on a dipping fault: Cui et al. (2026, finite elements, listric normal fault 60 to 30 degrees, 10 events in 1100 yr); not reproducible here (box of 100 x 50 km loaded at its side, viscoelastic below 25 km, gravity, reference slip rate not given), not compared | dynamic events validated; the sequence as a whole has no independent reference |
| non-parallel faults, half plane (megathrust with splays) | exact Laplace integral, 240 random element pairs of the PD06 and PD07 sections (hp_laplace_pairs.py with test_fd_hplap stdin) | stress on the receiver with the head wave: largest error 7e-4, median 1e-5; without: median 16 to 17 percent between different faults, largest 380 percent | reflected waves validated; validated |
| the same, rupture: 30 degree thrust and 60 degree splay 7 km behind it, 9 km each | exact statics of the final slip (static_check2.py); sem2dpack on a bent mesh (sem_fsrup_dip.py, dip2) | final shear and normal stress on both faults within 0.1 MPa of the exact statics. Slip against sem2dpack with 100 m elements, thrust, potency: main fault -0.2, splay +0.6 percent (ours 100 m; 0.0 / +0.5 at 50 m); against 200 m elements +1.1 / -0.9 (ours 100 m; without the head wave +1.1 / -2.5); normal (sem2dpack 200 m elements): potency +0.4 / -0.5 percent, the splay stops at the same place in both. A first comparison gave +2.8 / -4.7: sem2dpack's Kelvin-Voigt damping, a multiple of its global time step, was 4 times too small for the splay (4.7 MPa of node-to-node noise in the normal stress, at 200 and 100 m elements alike); with sem_fsrup_dip.py kv2 = 0.776 the splay alone agrees to 0.2 percent | validated for one rupture |
| low normal stress, floor active | none | friction law consistent, no flips | OPEN |
