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

Larger faults, 16 to 20 events from the start (F full, p partial rupture), same test:

| errors | W/hc 42 | W/hc 50 | W/hc 63 |
|---|---|---|---|
| none | 0.91, F only | 0.93, F only | FFFppFFFFFppppFFFFFF; other start FFFFFFFppFFFFFFFFFFF |
| 1e-14 | 0.86, F only | 0.86, F only | FFFppppFFppppFppppFF |
| 1e-10 | - | - | FppFppFppFppFppFppFp |
| `rsf_solve`, 5dp 1e-10 | 0.854, F only | 0.852, F only | running |

At 63 partial ruptures are rarer the smaller the errors: 13 of 20 events with 1e-10, 12 with 1e-14, 6 and 2 without. Errors of the
time steps (tolerance 1e-10) and rounding in the sums remain, so that it is open whether there are any without errors. Wu & Chen show
full ruptures only up to W/hc 66 at this a/b.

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
