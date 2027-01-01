# Accuracy of the time steps, and why some faults amplify errors

Benchmark for the time stepping of `rsf_solve` (2026-12-31): which scheme and
tolerance, at which cost, and for which faults no tolerance is enough. The
choice of the matrix is in [../../../test_hmatrix/README.md](../../../test_hmatrix/README.md).

## Best practice

1. **Use the default, `5dp` with `-rtol 1e-7`.** It costs 1.4 to 2 times as
   much as `3bs` with 1e-5 and shifts events 140 to 2600 times less.
2. **Not `5dp` with 1e-4 or 1e-5** (1e-4 was the default until 2026-12-31): events
   shifted by up to 0.7 cycles, or the run stopped, always with the slip law.
3. **Not `8vr`**: with 1e-7 and the slip law it skipped earthquakes and ended
   without a message.
4. **Matrix**: a tolerance of 1e-6 has about the same effect as `-rtol 1e-7`; 1e-3
   shifts events by up to 0.05 cycles even with a creeping part.
5. **Test whether the fault amplifies errors**: run a few cycles with `-rtol 1e-7`
   and 1e-9. If event times differ by more than 1e-3 cycles, errors set
   the timing. This is expected for a velocity-weakening fault without
   creeping parts, longer than about 12 L_inf.
6. **For such a fault** single event times, and near a change of behavior the kind
   of sequence, are properties of the noise. Use `5dp` with 1e-10, a dense matrix or
   hmmvp 1e-9, state the disturbance of the start, and repeat with others.
   Better, prescribe heterogeneity well above the numerical errors. (The last
   point follows from the mechanism, it was not tested.)
7. **Compare schemes, not only tolerances.** With `3bs` alone 1e-5 looked regular,
   and 1e-7 was worse than 1e-5.
8. **Cells whose size has few binary digits** (`gen_antiplane.py` does this), so that distances are exact. Needed for uniform
   faults without creeping parts only, as far as tested.

## Faults

`setups.py` makes four faults that differ in one property at a time. All have
the same velocity-weakening part (Wu & Chen, 2014, model A: a/b 0.5,
W/L_inf = W/hc = 22) and 20 cells per hc.

| name | loaded from | creeping part |
|---|---|---|
| two | both ends | none (Wu & Chen) |
| two_vs | both ends | W/2 on each side |
| one | the lower end, free surface | none |
| one_vs | the lower end, free surface | W below (as Cattania, 2019) |

## Why: disturbances grow before an earthquake, unless a creeping part starts it earlier

`sensitivity.py` and `growth.py` use a separate solver (8th order, tolerance
1e-10) and add a random stress of eps a sigma at seven times in the cycle. Largest
shift of the next two earthquakes for eps 1e-6, over the length of the cycle:

| law | two | one | two_vs | one_vs |
|---|---|---|---|---|
| aging | 0.15 | 0.23 | 1e-7 | 4e-7 |
| slip | 0.11 | 0.21 | 2e-7 | 6e-7 |

So it is the creeping part that matters, not the number of loaded ends. Without it,
disturbances from the first half of the cycle count most; at 0.8 of the
cycle and later the shift is 0.004 or less, since they have no time left to grow.

- Without a creeping part, the fault creeps inwards from its ends smoothly, at
  0.9 of the plate rate. This is unstable once the creeping zone is long enough,
  but nothing sets it off. A disturbance of 1e-8 stays constant until the zone is
  about 4 L_inf long, then grows exponentially to order 1 before the earthquake,
  which starts at 7 to 8 L_inf.
- The shift therefore depends on the logarithm of the disturbance: 0.10, 0.13,
  0.23, 0.32 cycles for 1e-7, 1e-6, 1e-4, 1e-2 (two). Errors of 1e-9 still count.
- With a creeping part the zone creeps at 0.3 to 0.5 of the plate rate and the
  earthquake starts when it is about 4 L_inf long, before disturbances grow.
  The shift is proportional to the disturbance, about 0.1 times it or less than 0.4.
- Size: the amplification (shift over eps, small eps) of `two` is 0.007 at W/L_inf 8.6,
  2 at 12, 2000 at 16, more than 1e5 at 22. At 8.6 the zones from both ends meet first.

Why creep is slower next to a creeping part was not tested; the after-effects of the
last rupture there are a possible cause.

## Even rounding errors count without a creeping part

`symmetry.py` computes the uniform fault of Wu & Chen (two, a/b 0.5, aging law) with a matrix
that is exactly symmetric about the centre of the fault, and with known random relative errors in its entries. Time
between full ruptures in years, 20 cells per hc, means of nine intervals:

| errors | W/hc 22 | W/hc 31.5 |
|---|---|---|
| only half of the fault computed, no asymmetry possible | 0.749 | 0.86 |
| none | 0.749 | 0.88 to 0.89 (two starts, single intervals 0.87 to 0.93) |
| 1e-14 | 0.747 | 0.839 |
| 1e-12 | 0.728 | 0.789 |
| 1e-10 | 0.694 | - |
| 1e-8 | 0.614 | 0.644 |
| 1e-6 | 0.541 | - |
| `rsf_solve`, dense matrix, 5dp 1e-10, six starts | 0.7467 | 0.8197 |
| Wu & Chen (2014) | - | 0.89 |

- The recurrence time has no limit that better time steps reach: it is set by the errors in the matrix,
  through their logarithm. Without them it is that of the paper.
- With 50 cells per hc and no errors it is 0.748 at W/hc 22, as with 20 (0.749).
- In `rsf_solve` all six starts give the same end of the fault as the starting point of all later ruptures. With the start
  mirrored, only the first rupture changes its end (`../hmat_test/mirror.sh`): the errors choose the end, not the start.
- Small errors therefore do not average out here, as they are the same in each cycle.

### Where the errors in the matrix of `rsf_solve` come from

They were 8e-14 (rms, relative) at W/hc 63 with 1260 cells, 500 times the rounding error of a number, for two reasons:

| cause | relative error | largest for | remedy |
|---|---|---|---|
| positions of up to 300 m are rounded, distances are differences of them | 1.5e-13 | the next cells | `gen_antiplane.py` rounds the cell size to 26 binary digits (1e-8): all positions and distances are exact |
| the kernel was the difference of two nearly equal terms, 1/(d - l) - 1/(d + l) | 1.4e-13, grows with d | far cells | `src/green/eval_2dsegment.c` takes the difference analytically, also for plane strain and plane stress |

With both the error is 1.7e-16 and the matrix exactly symmetric. Only the first matters for this fault: the stress from the wrong
coordinates is 2.4e-10 a sigma (W/hc 63), with exact ones 2e-13 to 3e-13 with either kernel, as the far entries are small.
`rsf_solve`, W/hc 31.5, 5dp 1e-10 (`../hmat_test/rounding.sh`), mean time between ruptures [yr]:

| kernel | coordinates rounded | exact |
|---|---|---|
| old | 0.820 | 0.884 |
| new | 0.820 | 0.885 |

So `rsf_solve` gives the 0.89 of the paper, and of `symmetry.py` without errors, within its scatter from cycle to cycle (0.02); with 1e-12 it is
0.877. With the origin in the centre of the fault, which makes the matrix symmetric but leaves the coordinates rounded, it is 0.832 (old kernel): the
irregular errors count, not only the asymmetry. At 63, where the coordinates decide whether there are partial ruptures (new kernel unless noted, events
of the whole run after the start):

| W/hc | coordinates | tolerance | full ruptures of all events | mean time between full ruptures [yr] |
|---|---|---|---|---|
| 50 | exact | 1e-10 | 40 of 40 | 0.931 |
| 50 | exact | 1e-12 | 39 of 39 | 0.934 |
| 63 | rounded | 1e-10 | 36 of 110 | 1.34 |
| 63 | rounded | 1e-12 | 33 of 102 | 1.31 |
| 63 | rounded, origin in the centre, old kernel | 1e-10 | 24 of 113 | 2.09 |
| 63 | exact, old kernel | 1e-10 | 46 of 56 | 1.01 |
| 63 | exact | 1e-10 | 45 of 57 | 1.04 |
| 63 | exact | 1e-12, two starts | 49 of 49, both | 0.940 |

At 63 both are needed: exact coordinates with 1e-10 and rounded ones with 1e-12 still give partial ruptures; `symmetry.py` has only full ruptures there too, every 0.955 yr. An H-matrix with a
tolerance of 1e-9 or 1e-11 has larger errors than the coordinates, so that this fault needs the dense matrix. Runs made before 2027-01-01 have the
rounded coordinates; with a creeping part errors of 1e-6 changed event times by less than 1e-6 cycles (a/b 0.5 tested).

### How much errors grow, and why

`amplification.py` follows an infinitely small disturbance through a cycle and compares it with the theory for a zone that creeps uniformly at
v and is held at both ends (one state variable, aging law): disturbances grow if the zone is longer than (pi^2/4) hc = 2.5 hc, and a long zone by
exp((b/a - 1) s/dc) while it slips s. Logarithm of the growth until 0.98 of the cycle (0.95 at 31.5), nothing fitted:

| W/hc | slip at the plate rate in a cycle | longest zone / hc | computed | theory |
|---|---|---|---|---|
| 8.6 | 114 dc | 3.8 | 0.8 | 1.6 |
| 12 | 155 dc | 5.1 | 4.2 | 5.9 |
| 16 | 200 dc | 6.5 | 10.8 | 12.5 |
| 22 | 262 dc | 8.3 | 21.4 | 23.4 |
| 31.5 | 301 dc | 8.3 | 23.1 | 26.6 |
| 63 | 323 dc | 8.4 | 24.6 | 30.1 |

- Steady creep of a velocity-weakening zone is an unstable equilibrium. The fault stays close to it while it slips hundreds of dc, and each few
  dc multiply a disturbance by e. That makes 5e10 at W/hc 63: 2.4e-10 a sigma from the coordinates becomes of order one when the
  earthquake is due. Errors then decide when, and at which end, it starts.
- It is a property of the equations, not of the solver: no scheme removes it, only smaller errors or real heterogeneity.
- With a creeping part the earthquake starts when the zone is about 4 hc long, before much growth (table of `sensitivity.py` above).
- Not tested: the growth for the slip law and for other a/b.

Larger faults, 16 to 20 events from the start (F full, p partial rupture), same test:

| errors | W/hc 42 | W/hc 50 | W/hc 63 |
|---|---|---|---|
| none | 0.91, F only | 0.93, F only | FFFppFFFFFppppFFFFFF; other start FFFFFFFppFFFFFFFFFFF |
| 1e-14 | 0.86, F only | 0.86, F only | FFFppppFFppppFppppFF |
| 1e-10 | - | - | FppFppFppFppFppFppFp |
| `rsf_solve`, 5dp 1e-10 | 0.854, F only | 0.852, F only | partial ruptures from all six starts, 58 to 65 of 85 to 90 events |

At 63, 30 events per run from several starts (the table has the first runs, 20 events):

| errors | tolerance of the time steps | starts | partial ruptures |
|---|---|---|---|
| 1e-14 | 1e-10 | 2 | 20 of 30 in both |
| none | 1e-10 | 4 | 6, 4, 1 and 2 of 30 |
| none | 1e-12 | 3 | none |
| half of the fault, mirrored | 1e-10 (2 starts), 1e-12 (1) | 3 | none |

So the partial ruptures at 63 come from errors, of the matrix and of the time steps; without them the fault breaks as a whole, as in Wu & Chen,
who show full ruptures only up to W/hc 66 at this a/b. Both ends start ruptures, in no fixed order. Time between ruptures [yr] without matrix errors:

| | hc/20, 1e-10 | hc/20, 1e-12 | hc/40, 1e-12 |
|---|---|---|---|
| whole fault | 0.935 to 0.939 | 0.950 to 0.953 | 0.955 |
| half of the fault, mirrored | 0.912 | 0.935 | 0.965 |

Cells of hc/40 (20 events, one start each) give full ruptures only as well. The time still changes with the tolerance and with the cells.

### Why `rsf_solve` and `symmetry.py` differ by 2 to 3 percent

Model D of Wu & Chen (a 0.001, b 0.004), W/hc 31.5, 5dp or DOP853, tolerance 1e-10 to 1e-13; means of 42 to 46 intervals, standard error 0.001 yr
or less (`../hmat_test/solvers.sh`, `../hmat_test/solvers/cause/`, not in git). At W/hc 8.6 both agree to seven digits.

| stress and state stored | loading K vpl | `rsf_solve` [yr] | `symmetry.py` with the same [yr] |
|---|---|---|---|
| full, tau and psi (as in `rsf_solve`), f0 0.1 / 0.3 / 0.55 | rounded, constant | 0.492 / 0.490 / 0.486 | 0.497 / 0.492 / 0.487 (loading not constant) |
| as differences tau - f0 sigma, psi - f0; f0 0.1, 0.3, 0.55 | rounded, constant | 0.495 to 0.497 | 0.495, 0.496 |
| as differences | sum in higher precision | 0.503 to 0.505 | 0.505, 0.506 |
| as differences | K (v - vpl) | - | 0.502, 0.503 |

- The equations, the matrix (the same to 2e-16, exactly symmetric) and the time stepping method (5dp or 8th order) are not the cause. The
  rates of `rsf_solve` are as exact as those of `symmetry.py`, compared with higher precision.
- Stress and state contain f0, which has no effect on slip at constant normal stress but is f0/a = 300 in ln v here: the rounding of the stored
  numbers and a tolerance relative to them allow larger errors in ln v. Therefore the time depends on f0.
- The loading is computed once. Its rounding error, at most 4e-15 of 17 Pa/s, is the same in each cycle: it makes almost all ruptures start at the
  same end, and 0.01 yr earlier. Without it the end changes irregularly.
- None of these times is known to be the exact one. If the digits lost in each step are carried over (5dp, `symmetry.py`), it is 0.510 and 0.521 yr
  with full variables (f0 0.3 and 0.1) and 0.504 and 0.505 yr with differences (two starts, scatter between cycles 0.002 instead of 0.008 yr);
  5dp with differences and without this 0.506 and 0.508. So the remaining rounding errors change the time by up to 4 percent, and
  not always towards longer times when one of them is removed. Why full variables give the longest times then is open.
- At W/hc 63 (model A, b/a 2, two starts, 44 or 45 intervals each, standard error 0.002 to 0.003) `rsf_solve` gives 0.940 yr for both as it is (1e-12) and
  0.960 and 0.964 with differences (tolerance 1e-11 in ln v, loading still rounded), `symmetry.py` 0.955. All 48 ruptures of both runs are full, and
  the starting end changes irregularly. The runs with differences took 3.7 and 4.9 hours instead of 51 and 53 minutes; the tolerance is stricter, and the load of the host was not the same.
- `rsf_solve` was changed in a copy only and stays as it is: nothing in it is wrong, and the times of such faults are quoted to a few percent. Whether this matters for other faults has not been tested with these changes.

Larger faults without matrix errors, b/a 2, 1e-12, hc/20 with 30 events and hc/40 with 12 to 24 (`symmetry_90.log`, `symmetry_onset.log`, `symmetry_models.log`):

| W/hc | whole fault | half, mirrored | `rsf_solve`, six starts |
|---|---|---|---|
| 50 | F only, 0.938 yr | - | F only, 0.852 yr |
| 67, 70 | irregular: 10 and 14 full of 30 at 67, 10 and 8 at 70 (two starts each) | F only, 0.921 and 0.951 yr | - |
| 75 | irregular: 8, 11 and 10 full ruptures of 30 (three starts), 10 of 30 with 1e-13, 7 of 20 with hc/40 | F only, 0.922 yr (two starts, 1e-13 too), 0.961 yr with hc/40 | - |
| 80, 85 | irregular: 10 and 13 full of 30 (one start each) | F only, 0.947 and 0.941 yr | - |
| 90 | Fpp without exception, three starts, 1.859 to 1.885 yr; 1e-10: 1.838; hc/40: 1.831 | Fp, 1.850 yr; hc/40: 1.839 | Fpp with few exceptions, 1.785 to 1.809 yr |
| 105 | Fpp without exception, 1.904 yr | Fp, 1.888 yr | Fpp, 1.793 to 1.802 yr |

- With the mirrored half, two ruptures of about W/3 from both ends happen at once and count as one partial rupture, so that Fp is the same cycle
  as Fpp. One full and two partial ruptures at 90 and 105 do not come from errors.
- At 75 the number of partial ruptures does not fall with the tolerance or the cell size, unlike at 63. They need a start that is not symmetric:
  with the mirrored half both ends always break together and the fault breaks as a whole up to 85. So for the whole fault the partial
  ruptures begin between 65 (F only, 0.959 yr) and 67, for the symmetric one between 85 and 90.
- Wu & Chen show runs at b/a 2 up to about 60 (full ruptures from one side) and then at 105 (one full, two partial), Fig. 9. 75 and 90 are not in
  the paper; their boundary W/h* 33 (66 here) is a curve between the two that they call rough.
- Without matrix errors, 1e-12, hc/20, with the parameters of the paper for b/a 1.67 (model B, a 0.012, b 0.020; dc 0.1 mm here, which only scales
  times and lengths), 3 (model E, a 0.001, b 0.003) and 4 (model D, a 0.001, b 0.004), against the points of its Fig. 9 (read off the figure,
  about 2 percent), `symmetry_models.log`, `symmetry_edge.log`:

| model | W/hc | whole fault | half, mirrored | paper |
|---|---|---|---|---|
| B | 83.8 | irregular, 16 and 20 full of 30 (two starts) | F only, 1.24 yr | F only |
| B | 125.7 | Fpp (24 events), 2.32 yr | - | one full, two partial |
| E | 42.7 | F only (two starts, and hc/40), 0.61 yr; with 1e-10 11 of 30 partial | F only | F only |
| E | 60 | Fpp, 1.19 yr | - | one full, two partial |
| D | 31.5 | F only, 0.503 yr | - | F only |
| D | 36 | irregular, 18 and 17 full of 30 (two starts) | - | - |
| D | 40 | irregular, 15, 11 and 13 full of 30 (three starts), 13 of 30 with 1e-13, 12 of 24 with hc/40 | F only | F only |
| D | 50 | Fpp, 0.970 yr | Fp, 0.963 yr | one full, two partial |

- b/a 3 with b 0.016 (not in the paper): F only at 36 and 42.7; irregular at 45 from two starts, with 1e-13 and with hc/40; the mirrored half F only
  at 45.
- The two differences, B at 83.8 and D at 40, are the largest faults with full ruptures only in the paper at that b/a. At 40 the partial ruptures
  depend neither on the tolerance nor on the cells. Why the paper has none is open.
- Onset of partial ruptures of the whole fault in W/h* = (W/hc)(1 - a/b): 32.5 to 33.5 at b/a 2, 28.5 to 30 at b/a 3 (b 0.016), 24 to 27 at b/a 4; the
  paper draws one curve at 33. So it is not at one value of W/h*.
- B at 83.8 is irregular with 1e-13 (two starts) and with hc/40 too; at 63 and 70 F only, 1.19 yr. b/a 1.27 (a 0.015, b 0.019 of model C, sigma and dc
  as here) at 112: F only, 2.08 yr, as in the paper (`symmetry_b.log`).

Full is a rupture of at least 0.9 W. At 63 the lengths of the `rsf_solve` runs are spread from 0.8 W to W, so that the number of events per
full rupture depends on this limit: 1.7 to 2.0 with 0.5 W, 3.2 to 3.6 with 0.9 W, 4.2 to 5.0 with 0.95 W. At 50 and 90 it does not.

## Schemes and tolerances

`sweep.sh`, `large.sh`, `bp5.sh`; tables: `sweep_table.py`. Largest error of an event
time over the mean interval, against `5dp` with 1e-11 (1e-10 for BP5), and right-hand
sides in thousands. Faults with a creeping part:

| scheme, rtol | one_vs aging | one_vs slip | two_vs aging | two_vs slip | BP5, 2 km |
|---|---|---|---|---|---|
| 3bs 1e-4 | 9e-3 (83) | 1e-2 (157) | 1e-1 (108) | 1e-2 (169) | 3e-4 (10) |
| 3bs 1e-5 | 4e-4 (102) | 4e-4 (271) | 3e-2 (177) | 4e-4 (299) | 2e-4 (18) |
| 3bs 1e-6 | 1e-5 (157) | 5e-6 (512) | 2e-3 (289) | 5e-6 (570) | 3e-5 (33) |
| 5dp 1e-4 | 2e-1 (132) | stopped | 7e-1 (164) | stopped | 1e-5 (13) |
| 5dp 1e-5 | 4e-4 (136) | stopped | 9e-2 (227) | stopped | 2e-6 (17) |
| 5dp 1e-6 | 2e-5 (153) | 6e-6 (277) | 3e-3 (267) | 6e-6 (291) | 2e-7 (23) |
| **5dp 1e-7** | 9e-7 (193) | 2e-7 (386) | 2e-4 (349) | 2e-7 (406) | 8e-9 (31) |
| 5dp 1e-8 | 6e-8 (267) | 2e-8 (537) | 1e-5 (484) | 1e-8 (574) | 4e-10 (44) |

A larger fault with partial ruptures (one_vs, W/L_inf 40, aging law): 3bs 1e-5 9e-3 (224), 3bs 1e-6
7e-4 (361), 5dp 1e-6 8e-4 (320), 5dp 1e-7 5e-5 (413), 5dp 1e-9 2e-7 (846).

At BP5 (3-D, 1,000 cells, too coarse for the physics) every setting is accurate, and
1e-7 costs 2.3 times as much as 1e-4: a looser tolerance is enough there.

Without a creeping part (W/L_inf 22):

| scheme, rtol | two aging | two slip | one aging | one slip |
|---|---|---|---|---|
| 3bs 1e-5 | 0.05 | 0.02 | 0.36 | 0.24 |
| 3bs 1e-7 | 0.20 | 0.001 | 0.65 | 0.12 |
| 5dp 1e-7 | 0.11 | 0.0002 | 0.35 | 0.15 |
| 5dp 1e-9 | 0.0009 | 0.00002 | 0.18 | 0.004 |
| 5dp 1e-10 | 0.0002 | 0.00001 | 0.004 | 0.008 |

A step of at most 1000 s (`-dt_max 1e3`) removes most of the error of `3bs` too
(0.0003 for `two`, aging, 1e-5), which shows that it comes from the long steps between
earthquakes. It costs more than `5dp` with 1e-10, and the step would have to be
chosen for each problem.

Matrix errors do the same (`matrix.sh`, `matrix_table.py`; hmmvp against the dense matrix, aging law):

| tolerance | one_vs | two_vs | two |
|---|---|---|---|
| 1e-3 | 4e-3 | 5e-2 | 1.2 |
| 1e-6 | 4e-7 | 1e-7 | 0.45 |
| 1e-9 | 7e-10 | 1e-9 | 0.007 |

## The runs of the study so far (3bs, 1e-5)

57 runs of the Cattania benchmark repeated with 5dp and 1e-9 (up to 1,500 cells,
`../hmat_test/ts_bench.sh`): all have the same kind of sequence. Mean time
between full ruptures (55 runs with more than one): within 1 percent in 53, 2.5 and 3.6 percent in two. Slip law next to an
onset: `../hmat_test/ts_slip.sh`, running. The uniform fault of Wu & Chen at
W/hc 50 had partial ruptures with 3bs and 1e-7, and has none with 5dp and 1e-9 or 1e-11.

The scripts in `../hmat_test/` are local, not in git.

## Not tested

Larger faults without a creeping part apart from Wu & Chen's (`../hmat_test/timestep.sh`),
faults in 3-D other than BP5, networks, a/b other than 0.5 here, `-imex`, other laws. The
limits of 4 and 12 L_inf come from a/b 0.5 and four sizes.
