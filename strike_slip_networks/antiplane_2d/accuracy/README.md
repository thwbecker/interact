# Accuracy of the time steps, and why some faults amplify errors

Which scheme and tolerance of `rsf_solve` to use, at which cost, and for which faults no tolerance is enough. The choice of the matrix is in
[../../../test_hmatrix/README.md](../../../test_hmatrix/README.md). State of 2027-01-02.

## Best practice

1. **Use the default, `5dp` with `-rtol 1e-7`.** It costs 1.4 to 2 times as much as `3bs` with 1e-5 and shifts events 140 to 2600 times less.
2. **Not `5dp` with 1e-4 or 1e-5** (1e-4 was the default until 2026-12-31): events shifted by up to 0.7 cycles, or the run stopped, always with the
   slip law. **Not `8vr`**: with 1e-7 and the slip law it skipped earthquakes and ended without a message.
3. **Matrix**: a tolerance of 1e-6 has about the same effect as `-rtol 1e-7`; 1e-3 shifts events by up to 0.05 cycles even with a creeping part.
4. **Test whether the fault amplifies errors**: a few cycles with `-rtol 1e-7` and 1e-9. If event times differ by more than 1e-3 cycles,
   errors set the timing. Expected for a velocity-weakening fault without creeping parts, longer than about 12 L_inf.
5. **For such a fault** use a dense matrix, cells whose positions are exact (`gen_antiplane.py` does this), `5dp` with 1e-12, and several starts. The kind of
   sequence is then reproducible except next to a change of it; the recurrence time was known to about 5 percent at W/hc 63, whatever the tolerance.
   Real heterogeneity well above the numerical errors should make the results robust; this follows from the mechanism and was not tested.
6. **Compare schemes, not only tolerances.** With `3bs` alone 1e-5 looked regular, and 1e-7 was worse than 1e-5.
7. **After a change of the program** run `compare_programs.py old new directory`.

## Scripts

`runs/` and the logs are not in git. All but the last two rows use a solver of their own (scipy), so that they also test `rsf_solve`.

| script | what it does |
|---|---|
| setups.py | the four faults below, their matrix and their input for rsf_solve |
| sensitivity.py, growth.py | shift of the next earthquakes by a small disturbance, and its growth through a cycle |
| amplification.py | growth of an infinitely small disturbance against theory |
| symmetry.py | recurrence time and kind of sequence of the uniform fault for known errors in the matrix |
| step_method.py | the same for the order of the steps, the stored variables, the loading and the rounding of each step |
| check_kernel.py | the matrices of setups.py |
| sweep.sh, large.sh, bp5.sh, matrix.sh; sweep_table.py, matrix_table.py | schemes, tolerances and H-matrices with rsf_solve; their tables |
| compare_programs.py | two versions of rsf_solve on 14 small problems |

## Schemes and tolerances

Largest error of an event
time over the mean interval, against `5dp` with 1e-11 (1e-10 for BP5), and right-hand
sides in thousands. Faults of the next section, W/L_inf 22. With a creeping part:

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

57 runs of the Cattania benchmark (creeping part below) with `3bs` and 1e-5 were repeated with `5dp` and 1e-9: all have the same kind of sequence, and
the mean time between full ruptures (55 runs with more than one) is within 1 percent in 53, 2.5 and 3.6 percent off in two. So the older runs of this study with a creeping
part stay in use. Three slip-law runs next to an onset are still being repeated.

## Why some faults amplify errors

`setups.py` makes four faults that differ in one property at a time. All have the same velocity-weakening part (Wu & Chen, 2014, model A: a/b 0.5) and
20 cells per hc; W/hc = W/L_inf.

| name | loaded from | creeping part |
|---|---|---|
| two | both ends | none (Wu & Chen) |
| two_vs | both ends | W/2 on each side |
| one | the lower end, free surface | none |
| one_vs | the lower end, free surface | W below (as Cattania, 2019) |

### Disturbances grow before an earthquake, unless a creeping part starts it earlier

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

### How much, and theory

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
- Not tested: the growth for the slip law and for other a/b.

## Small errors in `rsf_solve`, and what was done about them

On the uniform fault each of these changed recurrence times or the kind of sequence. All remedies are in the source (2027-01-01). With a creeping
part the last three change event times by 1e-9 to 7e-7 (`compare_programs.py`), and errors of 1e-6 in the matrix by less than 1e-6 cycles (a/b 0.5).

| cause | size | effect on the uniform fault | remedy |
|---|---|---|---|
| positions of up to 300 m are rounded, and distances are differences of them | 1.5e-13 of the entries for the next cells | 0.820 instead of 0.885 yr at W/hc 31.5; false partial ruptures at 63 | `gen_antiplane.py` rounds the cell size to 26 binary digits (1e-8), so that all positions and distances are exact |
| the kernel was the difference of two nearly equal terms, 1/(d - l) - 1/(d + l) | 1.4e-13, grows with d | none seen, as far entries are small | `src/green/eval_2dsegment.c` takes the difference analytically |
| stress and state were stored with f0 in them, 300 times larger than their changes in units of a | rounding and tolerance 300 times larger in ln v | the time depended on f0: 0.492, 0.490, 0.486 yr for 0.1, 0.3, 0.55 (b/a 4, W/hc 31.5) | tau - f0 sigma and psi - f0 are stored; now 0.503 to 0.505 yr for 0.1, 0.3, 0.6 |
| the loading K vpl is computed once, so that its rounding error is the same in each cycle | 4e-15 of 17 Pa/s | almost all ruptures start at the same end, 0.01 yr earlier | summed in long double (dense matrix) |
| the absolute tolerance of the stress was 1e-3 Pa | 30 times `-rtol 1e-12` | not separated from the two above | removed; `-rtol` is relative to a friction of 0.6, whatever f0 |

Lessons: take constants that cancel out of the variables; no differences of large numbers, in coordinates and in kernels; an error that is the
same in each cycle does not average out; and changing nothing but f0, the origin, or the start is a cheap test for all of this.
The other kernels (rectangles in 3-D, triangles) were checked against quadruple precision and corrected in the same way.

## The uniform fault of Wu & Chen (2014) as a test

Full is a rupture of at least 0.9 W. At W/hc 63 the lengths are spread from 0.8 W to W, so that the number of events per full rupture depends on this limit
there; at 50 and 90 it does not.

### Errors of the matrix set the recurrence time

`symmetry.py` uses a matrix that is exactly symmetric about the centre of the fault, with known random relative errors. Time
between full ruptures in years, b/a 2, 20 cells per hc, means of nine intervals:

| errors | W/hc 22 | W/hc 31.5 |
|---|---|---|
| only half of the fault computed, no asymmetry possible | 0.749 | 0.86 |
| none | 0.749 | 0.88 to 0.89 (two starts) |
| 1e-14 | 0.747 | 0.839 |
| 1e-12 | 0.728 | 0.789 |
| 1e-10 | 0.694 | - |
| 1e-8 | 0.614 | 0.644 |
| 1e-6 | 0.541 | - |
| `rsf_solve` with exact coordinates, 1e-10 | - | 0.885 |
| Wu & Chen (2014) | - | 0.89 |

The time depends on the logarithm of the errors. The start does not matter for long: with rounded coordinates all ruptures after the first
started at the end that the errors chose. An H-matrix with 1e-9 or 1e-11 has larger errors than the coordinates, so this fault needs the dense matrix.

At W/hc 63 the errors decide the kind too. Full ruptures of all events, `rsf_solve` with coordinates rounded or exact: 36 of 110 (rounded, 1e-10), 33 of 102 (rounded,
1e-12), 45 of 57 (exact, 1e-10), 49 of 49 from two starts (exact, 1e-12). `symmetry.py` without errors and with 1e-12 has full ruptures only (three starts), also with cells half the size.
Up to W/hc 50 there are full ruptures only with `5dp`, 1e-10 or less and positions to all digits; `3bs` with 1e-7, or positions with 9 digits,
gave false partial ruptures there too.

### The method of the time steps changes the recurrence time by up to 5 percent

`step_method.py`, W/hc 63, b/a 2, two starts each, 44 or 45 intervals (5dp without carrying 31 or 32), standard error 0.002 to 0.003 yr:

| solver, error allowed in ln v 1e-11 to 1e-10 | loading as a constant, exact sum | K (v - vpl) |
|---|---|---|
| `rsf_solve`, 5dp, 1e-12 and 1.33e-13 | 0.966, 0.966 and 0.966, 0.965 | - |
| independent, 5dp | 0.969, 0.968 | 0.960, 0.958 |
| independent, 8th order | 0.953, 0.956 | 0.950, 0.952 |
| independent, 5dp, rounding error of each step carried over | 0.994, 0.998 | 0.967, 0.969 |
| independent, 8th order, likewise | 0.955, 0.957 | 0.955, 0.952 |

- With the same method and loading the independent solver agrees with `rsf_solve`, so the difference to the 8th order is not an error of the program.
- All ruptures are full in all of these runs.
- With other tolerances 5dp gives 0.989 to 1.000 and the 8th order 0.950 to 0.962 yr (rounding carried over; one run with 1e-10 has 2 partial ruptures): both become slightly longer with a smaller
  tolerance and do not meet. The reason is open. So the time is known to about 5 percent, 0.95 to 1.00 yr.
- Carrying the rounding error over does not bring the methods closer, so it is not in `rsf_solve`.
- `rsf_solve` with the default 1e-7 is useless for this fault: 48 of 103 ruptures full at b/a 4, W/hc 31.5, where there are full ones only.

### Sizes and b/a: comparison with the figure of the paper

`symmetry.py` without matrix errors, 1e-12, hc/20, 24 to 30 events, with a and b of the models of the paper (A to E; b matters besides b/a), against the
points of its Fig. 9 (read off the figure, about 2 percent). `rsf_solve` runs of the same: `../bench_wuchen.py`.

| b/a (model) | W/hc | whole fault | half, mirrored | paper |
|---|---|---|---|---|
| 2 (A) | 50 | F only, 0.938 yr | - | F only |
| | 67, 70 | irregular, 8 to 14 full of 30 | F only | - |
| | 75 | irregular, 8 to 11 full of 30 (three starts) | F only, 0.922 yr | - |
| | 80, 85 | irregular, 10 and 13 full of 30 | F only | - |
| | 90 | Fpp, 1.859 to 1.885 yr (three starts) | Fp, 1.850 yr | - |
| | 105 | Fpp, 1.904 yr | Fp, 1.888 yr | one full, two partial |
| 1.67 (B) | 63, 70 | F only, 1.19 yr | - | F only (63) |
| | 83.8 | irregular, 16 and 20 full of 30 (two starts) | F only, 1.24 yr | **F only** |
| | 125.7 | Fpp, 2.32 yr | - | one full, two partial |
| 1.27 (C) | 112 | F only, 2.08 yr | - | F only |
| 3 (E) | 42.7 | F only, 0.61 yr (two starts) | F only | F only |
| | 60 | Fpp, 1.19 yr | - | one full, two partial |
| 4 (D) | 31.5 | F only, 0.503 yr | - | F only |
| | 36 | irregular, 18 and 17 full of 30 (two starts) | - | - |
| | 40 | irregular, 11 to 15 full of 30 (three starts) | F only | **F only** |
| | 50 | Fpp, 0.970 yr | Fp, 0.963 yr | one full, two partial |

- The two differences (bold) are the largest faults with full ruptures only in the paper at that b/a. The partial ruptures there, and those at 75, depend neither on the
  tolerance (1e-13) nor on the cells (hc/40); they need a start that is not symmetric. Why the paper has none is open.
- With the mirrored half, two ruptures of about W/3 from both ends happen at once and count as one, so that Fp is the same cycle as Fpp.
- Partial ruptures of the whole fault begin at W/h* = (W/hc)(1 - a/b) of 32.5 to 33.5 at b/a 2, 28.5 to 30 at b/a 3 (b 0.016, not in the
  paper) and 24 to 27 at b/a 4. The paper draws one curve at 33.

## Not tested

Faults in 3-D other than BP5 with 2 km cells, networks, other laws than aging and slip, `-imex` (accuracy; its results did not change with the
program). The limits of 4 and 12 L_inf come from a/b 0.5 and four sizes, the growth against theory from the aging law and a/b 0.5. Why creep is slower
next to a creeping part: the after-effects of the last rupture there are a possible cause.
