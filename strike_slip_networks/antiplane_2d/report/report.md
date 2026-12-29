# When does a uniform fault stop breaking as a whole? Partial ruptures on 2-D antiplane faults for the aging, slip and two-state slip laws

Draft for discussion, author list to be added, 28 December 2026

This file is made from report.tex by tex2md.py.

## Abstract

In quasi-dynamic simulations of a uniform antiplane fault, the size at which partial ruptures begin depends on the friction of the adjacent creeping region as well as on the locked part and its evolution law. At $a/b=0.5$ the slip law requires faults about 3 to 5 times wider than the aging law for weak velocity strengthening ($a-b=0.0015$), and 13 to 20 times wider at $a-b=0.005$. With $a-b=0.005$ the onset is at a fault width $W$ of 5.7 to 38 nucleation lengths $L_\infty$ for the aging law and 90 to 512 for the slip law, for $a/b$ of 0.1 to 0.875 and 0.2 to 0.75. A slip law with two state variables that has the same critical stiffness and the same fracture energy for a velocity step has overlapping onset intervals, although its measured breakdown work is 16 to 21 percent lower. For the aging law with fully dynamic ruptures the onset is at 1.5 to 2.4 times the quasi-dynamic size for $a/b\le0.75$. In a reconstruction of the simulations of Cattania (2019), the kind of sequence agrees in 80 of 84 cases with earthquakes in both studies, and the number of earthquakes per cycle within 25 percent in 35 of 47. The number of earthquakes per cycle still differs by a factor of two in single cases, which we cannot explain. An energy balance with the measured breakdown work gives most of the difference between the laws, but it does not contain the creeping region, and for the slip law the plate motion since the last full rupture does not decide the outcome of single events near the onset.

## 1 Introduction

Models of seismicity on fault networks combine the interaction between faults with whatever complexity each fault produces by itself. The second part has to be known first. For a single, uniform fault it is set by the size of the fault relative to a length that friction and elasticity provide: small faults break as a whole, large ones produce partial ruptures and clustering (Wu and Chen, 2014; Cattania, 2019; Barbot, 2019).

Cattania (2019) gave a simple explanation. Slip in the creeping region loads the edge of the locked fault. An earthquake nucleates once this slip has reached $S_n$, which depends on the nucleation length but not on $W$. The rupture breaks the whole fault if the slip exceeds $S_{full}$, which grows as $W^{1/2}$. Partial ruptures begin where $S_n=S_{full}$, and the number of earthquakes per cycle, i.e. per full rupture, grows as $\alpha=S_{full}/S_n\propto(W/L_\infty)^{1/2}$. The simulations of that study use the aging law and quasi-dynamic ruptures. The author notes that the slip law has two opposite effects: a smaller nucleation length favours partial ruptures, a smaller fracture energy favours full ones.

This report has three parts. The first compares our computations with published ones for similar problems (section 3; details are in the appendix). The second maps the onset of partial ruptures for three evolution laws, and for the aging law also with full elastodynamics (section 4). The third asks which parts of the energy balance hold for each law (section 5). The purpose behind it is practical: to know how much of the complexity in models of many faults, for which we use quasi-dynamic ruptures and the aging law, already belongs to the single fault. Results in three dimensions are given by Sun and Becker (2026).

## 2 Model

### 2.1 Geometry, friction and loading

The setup is that of Cattania (2019). A vertical antiplane fault reaches from the free surface to depth $W$ with velocity-weakening friction ($a<b$) and continues to depth $2W$ with velocity strengthening. It is loaded by slip at the plate rate $v_{pl}$ below. The strength is

$$\tau=\sigma\left[f_0+a\ln\frac{v}{v_0}+b\ln\frac{v_0\theta}{d_c}\right],\qquad(1)$$

regularised at low slip rate, with the aging law $\dot\theta=1-v\theta/d_c$ or the slip law $\dot\theta=-(v\theta/d_c)\ln(v\theta/d_c)$. Quasi-dynamic (QD) runs use the radiation damping term $\mu v/(2c_s)$ in place of inertia. Parameters are given in Table 1; Cattania (2019) states $\sigma$, $d_c$, $b$, $v_{pl}$ and the extent of the creeping part, but not $\mu$ and $c_s$, which are our choice; what the figures imply for $\mu$ is discussed in section 3. The evolution law is the same in the locked and in the creeping part.

**Table 1.** Parameters.

| quantity | value |
|---|---|
| shear modulus $\mu$, shear wave speed $c_s$ | 30 GPa, 3464 m/s |
| normal stress $\sigma$ | 50 MPa |
| $d_c$ | 0.1 mm |
| $b$ | 0.02 (0.01 where stated) |
| $a/b$ of the locked part | 0.1 to 0.9 |
| $a-b$ of the creeping part | 0.005 (sections 3, 4.1: other values) |
| $v_{pl}=v_0$, $f_0$ | $10^{-9}$ m/s, 0.6 |
| event threshold | 0.1 m/s |

For two state variables with the slip law (Gu et al., 1984) the state term is the sum of two, with $b_1+b_2=b$ and $d_{c1}/d_{c2}=0.2$. For a velocity step from $V_i$ to $V$ out of steady sliding the slip law gives a fracture energy of $\sigma\ln(V/V_i)\sum b_id_{ci}$. The ratio $b_2/b_1$ and $d_{c1}$ are chosen so that $\sum b_id_{ci}=bd_c$ and that the critical stiffness is that of the slip law with one state variable. The critical stiffness of a spring slider with this law is, from eq. 12b of Gu et al. (1984) in the scaling of Becker (2000),

$$\frac{k_{cr}d_{c1}}{a\sigma}=\frac{\beta_1-1+\rho\left[2\beta_1+(\beta_2-1)(2+\rho)\right]+\left\{4\rho^2(\beta_1+\beta_2-1)+\left[\beta_1-1+\rho^2(\beta_2-1)\right]^2\right\}^{1/2}}{2(1+\rho)},\qquad(2)$$

with $\beta_i=b_i/a$ and $\rho=d_{c1}/d_{c2}$. In eq. 10 of Becker (2000) the plus sign before the square root is missing in print; the value given there, 0.08028 for $\beta_1=1$, $\beta_2=0.84$, $\rho=0.048$, is that of eq. 2. The eigenvalues of the linearised slider equations give the same critical stiffness for all runs used here. With $r=a/b$ both conditions are met by

$$\frac{b_1}{b}=\frac{(1+\rho)r-\rho}{1-\rho},\qquad\frac{d_{c1}}{d_c}=\frac{\rho}{(1+\rho)(1-r)},\qquad(3)$$

which is positive for both state variables only if $1/6<r<5/6$ at $\rho=0.2$. The match holds for the slider and for the velocity step. It does not make the breakdown work of the ruptures equal: measured at the surface it is 16, 20, 21 and 21 percent lower with two state variables at $a/b$ of 0.3, 0.4, 0.5 and 0.625, at the largest size with full ruptures only.

### 2.2 Lengths

We use $L_b=\mu d_c/(b\sigma)$ and the nucleation half-length for the aging law at $a/b$ above about 0.5 (Rubin and Ampuero, 2005),

$$L_\infty=\frac{L_b}{\pi(1-a/b)^2}.\qquad(4)$$

Rubin and Ampuero (2005) find two regimes. For $a/b<0.3781$ the state variable has no time to heal or to reach steady state while slip runs away ($v\theta/d_c\gg1$); slip then accelerates on a patch of fixed half-length $1.3774\,L_b$, whatever the value of $a$. For larger $a/b$ the patch expands towards $L_\infty$, which is a good approximation above about 0.5. For small $a/b$, $L_\infty$ is shorter than $1.3774\,L_b$ and is not the nucleation length. We call the larger of the two $L_{nuc}$; it changes from one to the other at $a/b=0.52$, which is a simplification of the transition. For the slip law these are reference lengths only: its nucleation zone is smaller and shrinks as slip accelerates (Ampuero and Rubin, 2008).

### 2.3 Numerical method and definitions

The runs use `rsf_solve` of the `interact` package, a boundary element code with adaptive Runge-Kutta time steps. For larger faults the interaction matrix is compressed (relative tolerance $10^{-3}$); dense and compressed matrices gave the same sequences where both were tried. Two community benchmarks for this geometry were computed with the published parameters (Erickson et al., 2020). In BP1-QD, with full ruptures only, the time between earthquakes over 3000 years is 78.3 years for cells of 25 and 50 m; the codes compared there gave about 78.3 to 78.8 years. In BP2-QD, with alternating partial and full ruptures, there are 21 earthquakes in 1200 years for cells of 25, 50 and 100 m, and 103.5 years between the large ones at 25 m. Two of the codes compared there, one of them that of Cattania (2019), gave 21 at 25 and 50 m, and 21 and 23 at 100 m. Fully dynamic (FD) runs compute the same fault with inertia and wave propagation during ruptures.

Cells are at most $\min(L_\infty,L_b)/7.7$ for the aging law, the rule of Cattania, and half of that for the slip law. The slip law needs the finer cells: with the coarser ones partial ruptures appeared one step in size too early at $a/b$ 0.5 and 0.625. The smallest sizes with partial ruptures were then repeated with cells half as large again. This moved two onsets: at $a/b$ 0.75 the partial ruptures of the slip law at $W/L_\infty=90$ were numerical, and at $a/b$ 0.2 those of the two-state law at 512 did not occur from the standard start.

An earthquake is slip above 0.1 m/s; events less than one hour apart are merged, and the first quarter of each run is left out. A full rupture is one that slips the surface; between 1 and 10 $d_c$ of surface slip there are no events, so that the limit (5 $d_c$) does not matter. For the FD runs a full rupture is at least $0.9W$ long within the locked part; surface slip gives the same class for all but one event of all FD runs, at $a/b=0.2$, $W/L_\infty=80$. A run covers 30 times a rough estimate of the recurrence time (20 stress drops of $(b-a)\sigma$), or 8 to 12 times for some of the slip-law runs near the onset.

With $N$ the number of earthquakes per full rupture, a sequence has partial ruptures if $N>1.05$. Counting it as partial from the first partial rupture on gives the same onset in every series of this report, QD and FD, and the same class in all benchmark runs. No run has earthquakes but no full rupture. The onset is given as an interval: the largest size with full ruptures only and the smallest with partial ones, for the standard start, which is steady sliding with a perturbation of 0.1 percent. The interval is a step of the grid, not an error bar. Full ruptures only does not mean periodic: they recur at unequal intervals in 5 of 85 runs with the aging law, 15 of 121 with the slip law and 13 of 91 with two state variables, also on faults far below the onset. The coefficient of variation in these runs is up to 0.22.

A rupture that stops can come close to the surface. In two runs next to an onset, with the two-state law at $a/b=0.4$, $W/L_\infty=256$ and with the slip law at $a/b=0.5$, $W/L_\infty=152$ and $a-b=0.0015$ in the creeping part, all ruptures are longer than $0.9W$ if the creeping part is counted, but every second or third one does not reach the surface. These two onsets depend on the definition of a full rupture.

## 3 Comparison with published simulations

### 3.1 Cattania (2019)

This is an independent reconstruction, not a rerun: we do not have the input files. Fig. 2a of Cattania (2019) shows the number of earthquakes per cycle for all simulations of that study. We read $a/b$, $b$, $W/L_\infty$ and, from the colour scale, $N$ of the 88 seismic ones and ran these cases. The widths in metres are inferred, as described below. The axis was set by the three sizes given in the text (3.2, 13 and 415), which are reproduced within 0.6 percent; the colour scale ends at 10.

In all simulations of that study $a-b$ of the creeping part equals $b-a$ of the locked part (section 6 of the supporting information), and it does so in all runs of this section unless stated. The maps of section 4 have $a-b=0.005$ in the creeping part instead. The two are the same only at $a/b=0.75$, $b=0.02$, so that the maps are a comparison with Fig. 2a only there. The scaling with $L_\infty$ is expected to apply above a value of $a/b$ marked in Fig. 2 of Cattania (2019), about 0.5; the cases at smaller $a/b$ extend the comparison beyond it.

**Which width.** The published $L_\infty$ is larger than ours. For $a/b=0.75$, $b=0.02$ it is 20.5 m from Fig. 1 and the sizes in the text of Cattania (2019), against 15.3 m from eq. 4 with $\mu=30$ GPa and 20.4 m with 40 GPa, and the values in Fig. S2 are 1.31 to 1.34 times those of eq. 4 with $\mu=30$ GPa. This corresponds to a modulus of 40 GPa, which is not stated. We therefore ran two sets, both with $\mu=30$ GPa in the simulations. In the first, "inferred $W$", the width in metres follows from the published $W/L_\infty$ with 40 GPa in $L_\infty$, so that $W/L_\infty$ in our units is $4/3$ of the published value. In the second, "same $W/L_\infty$", the published ratio is used with 30 GPa in $L_\infty$. In a third, smaller set the modulus was 40 GPa in the simulations as well; it gives almost the same sequences as the second (Table 3).

The time between full ruptures distinguishes them (Table 2): with the inferred width it agrees with Fig. S4 of Cattania (2019) at all seven sizes, and in the other two sets it is 16 to 20 percent too short at $W/L_\infty$ of 3.2 and 13. The clearest case is $W/L_\infty=52$, with 5.44 and 2.94 years in the two sets against 4.7 to 5.8 in the figure. The simplest reading is that the published simulations have an antiplane modulus of 30 GPa and that 40 GPa is used only in $L_\infty$. A plane strain modulus $\mu/(1-\nu)$ with $\nu=0.25$ would be 40 GPa. This is our inference and needs to be confirmed. Below, $W/L_\infty$ is as published.

**Table 2.** Aging law, $a/b=0.75$, $b=0.02$: median time between full ruptures in years. Cattania (2019): range of the symbols in Fig. S4, read from the figure.

| $W/L_\infty$ (published) | Cattania (2019) | inferred $W$, 30 GPa | same $W/L_\infty$, 30 GPa | 40 GPa |
|---|---|---|---|---|
| 3.2 | 0.75 | 0.72 | 0.61 | 0.60 |
| 6.3 | 0.75 to 1.81 | 1.20 | 0.96 | 1.00 |
| 13 | 2.29 | 2.38 | 1.92 | 1.92 |
| 25 | 2.55 to 3.84 | 2.72 | 2.86 |  |
| 52 | 4.66 to 5.78 | 5.44 | 2.94 |  |
| 103 | 5.20 | 5.18 | 5.12 |  |
| 213 | 11.27 to 13.10 | 11.54 | 10.14 |  |

**Table 3.** Agreement with Fig. 2a of Cattania (2019) on the 59 cases finished in all sets. Same class: full ruptures only, or partial and full ruptures, in both studies. $N$: earthquakes per cycle, where both have partial ruptures.

| set | no events | same class | $N$ within 25 percent |
|---|---|---|---|
| inferred $W$, 30 GPa | 2 | 53 of 57 | 18 of 21 |
| same, $c_s=3000$ m/s | 2 | 54 of 57 | 18 of 21 |
| same, $c_s=1732$ m/s | 2 | 53 of 57 | 17 of 20 |
| same $W/L_\infty$, 30 GPa | 4 | 49 of 55 | 15 of 18 |
| same $W/L_\infty$, 40 GPa | 5 | 48 of 54 | 15 of 18 |

**Kind of sequence.** With the inferred width 86 of the 88 cases are finished; the other two are among the largest. Two have no earthquakes here, both at $W/L_\infty$ below 1. Of the other 84, 80 fall in the same class (Fig. 1a). The four exceptions ($a/b$ of 0.15, 0.3, 0.525 and 0.675) are at the largest size with full ruptures only in the published set; ours already have partial ones. The onset is in the same interval in 7 of 11 series and one step earlier in the other four, a step being a factor of about two. On the 82 cases with earthquakes in all three sets the class agrees in 78 with the inferred width and in 76 with the same $W/L_\infty$.

**Earthquakes per cycle.** Where both studies have partial ruptures, the number of earthquakes per cycle agrees within 25 percent in 35 of 47 cases, with a median ratio of 1.01. On the 44 cases with partial ruptures in all three sets it is 32 with the inferred width and 31 with the same $W/L_\infty$, so that these counts do not distinguish the two; the cycle times do. The number increases with $W/L_\infty$ in the same way (Fig. 1b). It does not increase smoothly but jumps, mostly from 2 to 3 or 4, and most of the cases that disagree are those where one study has jumped and the other has not (Table 4). Our jump is in the published interval at $a/b$ of 0.375, 0.45, 0.6, 0.75 and 0.9, one step earlier at 0.15 and 0.3 (both $b=0.02$), and one step later at 0.225, 0.525, 0.675 and 0.825 (all $b=0.01$).

**Table 4.** Interval of the published $W/L_\infty$ in which the number of earthquakes per cycle first exceeds 2.5 in each series.

| $a/b$ | $b$ | Cattania (2019) | this study, inferred $W$ |
|---|---|---|---|
| 0.15 | 0.02 | 77 to 150 | 37 to 77 |
| 0.225 | 0.01 | 31 to 63 | 63 to 124 |
| 0.3 | 0.02 | 101 to 204 | 51 to 101 |
| 0.375 | 0.01 | 41 to 81 | 41 to 81 |
| 0.45 | 0.02 | 63 to 125 | 63 to 125 |
| 0.525 | 0.01 | 24 to 46 | 46 to 92 |
| 0.6 | 0.02 | 33 to 67 | 33 to 67 |
| 0.675 | 0.01 | 22 to 42 | 42 to 86 |
| 0.75 | 0.02 | 26 to 52 | 26 to 52 |
| 0.825 | 0.01 | 24 to 48 | 48 to 97 |
| 0.9 | 0.02 | 17 to 33 | 17 to 33 |

**Two kinds of difference.** Four cases differ in class, all at the onset. Six series have the jump in another interval. Separately, 12 of the 47 cases with partial ruptures in both studies differ by more than 25 percent in $N$. We repeated the four and one case of each of the six series with one thing changed at a time: cell size, time step, coarser creeping cells as in the original study, matrix compression, starting state, $a$, damping, and the friction and length of the creeping part (appendix A). Only the creeping part moves the transitions by about as much as the differences, but no value or rule that we tried gives the published result in all cases. The clearest open case is $a/b=0.525$, $b=0.01$, $W/L_\infty=46$: about 4 earthquakes per cycle in the figure, 2.0 here with the inferred width, 1.96 with the same $W/L_\infty$ and 1.97 with half the cell size, and between 1 and 2.03 in all other tests.

**Another test of the two codes.** In the community benchmark BP2-QD (Erickson et al., 2020), with $a/b=0.67$, both codes give the same alternation of partial and full ruptures and the same number of earthquakes. There the creeping part, the modulus and the wave speed are prescribed. This speaks against a general difference between the codes. It does not test where the number of earthquakes per cycle jumps: its size is about 23 in $W/L_\infty$ as defined by Cattania (2019), and at $a/b=0.675$ both studies have two earthquakes per cycle at 22.

**Summary of the benchmark.** The two codes agree in the kind of sequence, in how the number of earthquakes per cycle grows with $W/L_\infty$, and in the time between full ruptures. The size of a transition differs by up to one step of the published sizes in some series, and the reason is not known.

![bench_cattania.png](../bench_cattania.png)

**Figure 1.** Aging law, quasi-dynamic: simulations of Cattania (2019) and the same cases computed here, with the inferred width in metres and with the same $W/L_\infty$ in our units. (a) Largest size with full ruptures only to smallest size with partial ruptures; shaded, the estimate of that study. (b) Earthquakes per cycle; line, eq. 7 of that study. Symbols of this study are moved sideways by 4 percent.

The estimate $W/L_\infty=5\pm2$ of Cattania (2019) is the prediction of the energy balance, and its range is the scatter of $L_n/L_\infty$, the width of creep penetration at nucleation; it is not a fit to the onsets. At small $a/b$, outside the range for which it was derived, the onsets of both studies are larger (Fig. 1a).

### 3.2 Wu and Chen (2014)

Wu and Chen (2014) studied a uniform fault in a whole space, loaded by steady slip all around and without a velocity-strengthening part. We approximated it by a fault buried at 50 times its length. Sizes are in units of their $h_c=(2/\pi)\mu d_c/[(b-a)\sigma]$ and $h^*=h_c/(1-a/b)$. Two of their transitions are reproduced within the steps of our grid at $b/a$ of 1.33, 2 and 3: the change from slow to seismic events, and the move of nucleation from the centre to the ends at $W/h^*=5.5$.

The onset of partial ruptures is not. They place it at $W/h^*=33$ and show only full ruptures at $W/h_c=42$ ($b/a=2$, $W/h^*=21$). We find partial ruptures at $W/h_c$ of 31.5, 42 and 63 with cells of $h_c/10$, $h_c/20$ and $h_c/50$ alike. Cell size is therefore not the reason in this range. The buried half-space, the event threshold, the initial state and the length of the runs have not been tested. The difference is open.

### 3.3 Barbot (2019)

The antiplane faults of Barbot (2019) are loaded from both ends, so that half their width corresponds to our $W$. Table 5 gives the results in our units, half width over $L_\infty$, next to our onset at the nearest $a/b$. They agree at $a/b$ of about 0.7 and 0.5; at 0.4 partial ruptures are reported at 12.6, slightly below our interval. The parameters were not rerun, and the creeping region differs from ours.

**Table 5.** Sequences of Barbot (2019) in units of half the width over $L_\infty$, and the aging-law onset found here.

| $a/b$ | full ruptures only | partial ruptures | this study ($a/b$: onset) |
|---|---|---|---|
| 0.714 | 4.3 | 7.5 (sporadic) | 0.75: 5.7 to 6.7 |
| 0.7 |  | 10.5 | 0.625: 8 to 9.5 |
| 0.5 | 10.5 |  | 0.5: 11 to 13.5 |
| 0.4 |  | 12.6 | 0.4: 13.5 to 16 |

## 4 Onset of partial ruptures for three evolution laws

![phase_diagram.png](../phase_diagram.png)

**Figure 2.** Sequences against fault size and $a/b$ for the aging law, the slip law, two state variables matched to the slip law (all quasi-dynamic), and the aging law with fully dynamic ruptures. $b=0.02$, creeping part $a-b=0.005$.

**Table 6.** Onset of partial ruptures from the standard start, $W/L_\infty$, for $b=0.02$ and $a-b=0.005$ in the creeping part. Other starting states: see text. The upper end for the slip law at 0.2 is confirmed with finer cells. Dagger: with the finest cells partial ruptures at 512 only from an alternating starting state.

| $a/b$ | aging QD | slip QD | two-state QD | aging FD |
|---|---|---|---|---|
| 0.1 | 32 to 38 | none to 724 | no match | 45 to 64 |
| 0.2 | 27 to 32 | 362 to 512 | none to 512$^\dagger$ | 64 to 80 |
| 0.3 | 19 to 23 | 256 to 362 | 256 to 362 | 38 to 45 |
| 0.4 | 13.5 to 16 | 181 to 256 | 181 to 256 | 32 to 38 |
| 0.5 | 11 to 13.5 | 181 to 215 | 181 to 256 | 23 to 27 |
| 0.625 | 8 to 9.5 | 128 to 181 | 128 to 181 | 13.5 to 16 |
| 0.75 | 5.7 to 6.7 | 90 to 128 | none to 90 | 9.5 to 11 |
| 0.875 | 8 to 9.5 | none to 23 | no match | 8 to 11 |

**Aging and slip law.** Fig. 2 and Table 6 show the main result. With the slip law partial ruptures do occur, but on wider faults: the ratio of the interval centres (geometric means) of the two laws is 14.6 to 17.5 at the six $a/b$ of 0.2 to 0.75 where both onsets are bracketed. This holds for $a-b=0.005$ in the creeping part (section 4.1). The onset of the aging law decreases with $a/b$ up to 0.75 and is larger again at 0.875. Beyond the onset the sequences look alike: mostly one partial rupture per full one up to the largest slip-law faults, and up to three earthquakes per cycle for the aging law at $W/L_\infty=128$. The coefficient of variation of the times between earthquakes reaches about 0.8 for both.

**Which length.** No single length collapses the onset (Fig. 3). For the aging law it varies by a factor of about 5 in $W/L_\infty$, and is nearly constant, 12 to 17, in $W/L_b$ for $a/b\le0.5$. $W/L_{nuc}$ does best, 5.7 to 12.5 for all $a/b$, as expected if the two nucleation regimes of Rubin and Ampuero (2005) apply. For the slip law no length was found that gives one value.

**Two state variables.** For $a/b$ of 0.3 to 0.625 the onset intervals of the matched two-state law and the slip law overlap, despite the different measured breakdown work. At $a/b=0.5$ they are 181 to 256 and 181 to 215; the two-state law has not been computed at 215. At $a/b=0.2$ the slip law has partial ruptures at $W/L_\infty=512$ and the two-state law, from the same start and with the finest cells, does not; from an alternating state it does. A single quasi-static slider behaves differently with the two laws: with one state variable, sustained oscillations exist only at the critical stiffness, while with two they exist over a range below it, with period doubling and irregular motion near its lower end, about 0.85 of the critical value for $\beta_1=1$, $\beta_2=0.84$, $\rho=0.048$ (Gu et al., 1984; Becker, 2000). In chains of sliders with the two-state law Becker (2000) found the pattern of slip to be set by the interaction of the sliders rather than by the friction law, and expected the same for faults. The overlapping onsets agree with this, but our $\beta_i$ and $\rho$ differ from those of the slider studies, and we have not computed the slider with ours.

**Dependence on $b$.** For the slip law with $b=0.01$ the onset is at 181 to 256 for $a/b=0.3$ and 128 to 181 for $a/b=0.5$, one step below that for $b=0.02$. With $a-b$ of the creeping part fixed at 0.005, its ratio to $b$ also changes.

**Starting state.** For the slip law at $a/b=0.625$, $W/L_\infty=128$, both regular full ruptures and alternating partial and full ruptures are found, depending on the state the run starts from, for all cell sizes tried. The onset is 128 to 181 from the standard start, and 90 to 128 if the alternating start is admitted. The two-state law does the same at $a/b=0.2$, $W/L_\infty=512$: with 30.8 cells per $\min(L_\infty,L_b)$ the standard start gives 120 full ruptures in a row, while an alternating state was followed for five cycles only and had not changed by then. The windows are too different to call both states stable. With 15.4 cells the standard start leads to alternation after 20 full ruptures, so close to the onset the cell size can decide which state is reached. No such range was found at $a/b=0.4$ and 0.5 with the finest cells, nor for the aging law at $a/b=0.5$. Other $a/b$ were not tested.

**Elastodynamics.** With the aging law and fully dynamic ruptures the onset moves to wider faults: the ratio of the interval centres (geometric means), FD to QD, is 1.54, 2.43, 1.98, 2.37, 2.04, 1.69 and 1.65 for $a/b$ from 0.1 to 0.75; at 0.875 it is 1.08 and the intervals overlap. The FD runs are short, with 4 to 22 earthquakes each. At $a/b=0.3$ the onset rests on one partial rupture among 15 earthquakes. In these cases quasi-dynamic models produce partial ruptures on smaller faults than fully dynamic ones, but the pattern with $a/b$ is similar. FD runs were not made for the slip law.

![phase_diagram_compare.png](../phase_diagram_compare.png)

**Figure 3.** Onset intervals of all laws against $W/L_\infty$ and $W/L_b$.

### 4.1 Friction of the creeping region

**Table 7.** Onset of partial ruptures, $W/L_\infty$, for three values of $a-b$ in the creeping part. Quasi-dynamic, $b=0.02$.

| law | $a/b$ | 0.0015 | 0.005 | 0.015 |
|---|---|---|---|---|
| aging | 0.1 | above 54 | 32 to 38 | 19 to 23 |
| aging | 0.2 | above 54 | 27 to 32 | 16 to 19 |
| aging | 0.3 | 45 to 54 | 19 to 23 | 16 to 19 |
| aging | 0.4 | 45 to 54 | 13.5 to 16 | 13.5 to 16 |
| aging | 0.5 | 32 to 38 | 11 to 13.5 | 13.5 to 16 |
| aging | 0.625 | 27 to 32 | 8 to 9.5 | 11 to 13.5 |
| aging | 0.75 | 19 to 23 | 5.7 to 6.7 | 16 to 19 |
| aging | 0.875 | 11 to 13.5 | 8 to 9.5 | 11 to 13.5 |
| slip | 0.5 | 128 to 152 | 181 to 215 | 128 to 152 |

The onset is not a property of the locked part alone (Table 7). At $a/b=0.5$ the intermediate value of the three gives the smallest onset for the aging law and the largest for the slip law. The same change of the creeping part thus moves the two onsets in opposite directions. All series use the same length, so that this does not depend on how $L_\infty$ is defined. The slip-law onset is at 3.4 to 4.8, 13.4 to 19.5 and 8.0 to 11.3 times the size of the aging-law onset for $a-b$ of 0.0015, 0.005 and 0.015, where the ranges follow from the ends of the intervals.

For the aging law a creeping region close to velocity neutral moves the onset to 2 to 4 times larger faults for most $a/b$, and the effect of $a-b$ is not monotonic for $a/b\ge0.5$. The slip law was computed at $a/b=0.5$ only. We have no explanation for either. As the evolution law was changed in both parts of the fault, these runs do not show whether the law acts through the loading by the creeping part or through the weakening of the locked one. Runs with different laws in the two parts could separate this; they have not been made.

It means that $W/L_\infty$, $a/b$ and the evolution law are not sufficient to predict the behaviour of a fault in a model.

## 5 Energy balance

### 5.1 Slip needed for a full rupture

For a stress-free crack from depth $W$ up to depth $EW$ below a free surface, with slip $S$ imposed at and below $W$, the stress intensity at the upper tip is (Cattania, 2019, eq. 12 of the supporting information of)

$$K_L=\frac{\mu S}{\sqrt{\pi W}}\,\frac{\pi}{2\sqrt{E}\,k\,F(k)},\qquad k^2=1-E^2,\qquad(5)$$

where $F$ is the complete elliptic integral of the first kind with modulus $k$. It is smallest at a crack length of $0.66W$, where it is 1.61 times the value for a crack of length $W$ without free surface. With fracture energy $G_c=g\,b\sigma d_c$ and $K_c=(2\mu G_c)^{1/2}$, a rupture can reach the surface if $S$ exceeds

$$\frac{S_c}{d_c}=\phi\left(4\pi g\,\frac{W}{L_b}\right)^{1/2}=0.876\left(2\pi g\,\frac{W}{L_b}\right)^{1/2},\qquad\phi=1/1.61=0.62.\qquad(6)$$

Cattania (2019) gives a smallest ratio of 1.4 at $0.65W$ and $\phi=0.71$. We obtain 1.43 at $0.64W$ ($\phi=0.70$) if $k$ is used in place of $k^2$ as the parameter of the elliptic integral. The curve in Fig. S3 of that study is reproduced in this way within 0.02 at eleven crack lengths from $0.1W$ to $0.95W$; for short cracks it lies below the one without free surface, which the expression with $k^2$ does not. Which convention was used can only be told from the original calculation.

Two different things turn the published estimate $\alpha=0.45\,(W/L_\infty)^{1/2}$ into a coefficient near 0.39, and they must be kept apart. With $\phi=0.62$ in place of 0.71 and everything else fixed, $L_\infty$ included, it is 0.393 and the onset moves from 5 to 6.5. If $\phi$ is kept and only $L_\infty$ is expressed with 30 in place of 40 GPa, the same curve has the coefficient 0.390 and the same onset is at 6.7 in the new unit. The similar numbers do not support either of the two.

### 5.2 Predicted onset

Nucleation needs the slip (Cattania, 2019, eq. 2)

$$\frac{S_n}{d_c}=\pi\left(1-\frac{a}{b}\right)\Lambda\,\frac{L_n}{L_b},\qquad\Lambda=\ln\frac{v_{co}}{v_{pl}},\qquad(7)$$

where $L_n$ is the depth to which creep has entered the locked part when the earthquake starts and $v_{co}=1$ m/s. Setting $S_n=\beta S_c$ gives

$$\frac{W}{L_b}=\frac{1}{2\pi g}\left(\frac{S_n/d_c}{0.876\,\beta}\right)^2 .\qquad(8)$$

The law enters through $g$ and $L_n$. Both were measured: $g$ of the largest run below the onset, and $L_n$ in runs on small faults. In these $L_n$ is nearly the same for both laws, while $g$ is about 365 to 390 for the aging law and 10 to 26 for the slip law. The measured $g$ follow $\ln^2(r)/2$ and $\ln r$, $r=v\theta_i/d_c$, the forms expected for the two laws (Ampuero and Rubin, 2008).

**Table 8.** Onset $W/L_\infty$ calculated from eq. (8) with measured $L_n$ and $g$, and onset in the runs from the standard start.

| law | $a/b$ | $L_n/L_b$ | $g$ | $\beta=1$ | $\beta=1.5$ | runs |
|---|---|---|---|---|---|---|
| aging | 0.2 | 2.1 | 376 | 13 |  | 27 to 32 |
| aging | 0.3 | 2.9 | 374 | 15 |  | 19 to 23 |
| aging | 0.5 | 4.2 | 364 | 8 |  | 11 to 13.5 |
| aging | 0.625 | 7.2 | 365 | 8 |  | 8 to 9.5 |
| aging | 0.75 | 16 | 371 | 7 |  | 5.7 to 6.7 |
| aging | 0.875 | 53 | 390 | 5 |  | 8 to 9.5 |
| slip | 0.2 | 1.9 | 10 | 408 | 181 | 362 to 512 |
| slip | 0.3 | 2.5 | 13 | 321 | 143 | 256 to 362 |
| slip | 0.5 | 5.7 | 17 | 322 | 143 | 181 to 215 |
| slip | 0.625 | 8.1 | 21 | 173 | 77 | 128 to 181 |
| slip | 0.75 | 16 | 24 | 117 | 52 | 90 to 128 |
| slip | 0.875 | 48 | 26 | 59 | 26 | none to 23 |

With $\beta=1$ eq. (8) gives the onset within a factor of about two for both laws (Table 8), and with it most of the difference between them, which is mainly the ratio of the breakdown work. This is a calculation after the fact: $g$ was taken from the largest run below the onset, so the onset was known. For the slip law $\beta=1$ is also below every ratio of plate motion to $S_c$ at which a full rupture was seen (Table 10); with $\beta=1.5$, near the lowest of them, all five bounded onsets are underestimated. The equation contains no property of the creeping part, although the onset depends on it.

A test that does not use the onset is possible at $a/b=0.875$, where the slip law has full ruptures only up to $W/L_\infty=23$, the largest size computed. The two values of $\beta$ give 59 and 26. Runs at 32 and 45, between them, were started on 28 December with these numbers and the rule $N>1.05$ fixed beforehand; they are not finished.

### 5.3 Slip at nucleation: three measures

Eq. (8) mixes quantities that are not the same. $S_n$ is an estimate of local slip next to the locked part from the creep penetration; the plate motion $v_{pl}t$ since the last full rupture is what the threshold below is tested with; and $S_c$ assumes uniform slip at and below $W$. Table 9 gives them for the same first earthquakes after a full rupture, with the slip measured in the uppermost creeping cell, afterslip included.

**Table 9.** First earthquakes after a full rupture on both sides of the onset, medians in $d_c$: plate motion since the full rupture, slip of the uppermost creeping cell in the same time, $S_n$ from eq. 2 of Cattania (2019) with measured $L_n$, and $S_c$. Quasi-dynamic, $b=0.02$, $a-b=0.005$ in the creeping part.

| law | $a/b$ | $W/L_\infty$ | outcome | events | $v_{pl}t$ | slip at $W$ | $S_n$ | $S_c$ |
|---|---|---|---|---|---|---|---|---|
| aging | 0.3 | 19 | full | 22 | 182 | 69 | 132 | 149 |
| aging | 0.3 | 23 | full | 12 | 184 | 67 | 132 | 165 |
| aging | 0.3 | 23 | stops | 6 | 175 | 66 | 132 | 165 |
| aging | 0.5 | 11 | full | 17 | 168 | 82 | 137 | 157 |
| aging | 0.5 | 13.5 | full | 14 | 188 | 86 | 137 | 175 |
| aging | 0.5 | 13.5 | stops | 3 | 185 | 84 | 137 | 175 |
| slip | 0.3 | 256 | full | 167 | 339 | 85 | 114 | 102 |
| slip | 0.3 | 362 | stops | 112 | 115 | 90 | 114 | 125 |
| slip | 0.5 | 181 | full | 159 | 327 | 111 | 186 | 139 |
| slip | 0.5 | 215 | stops | 24 | 132 | 122 | 186 | 158 |

The slip at $W$ hardly changes across the onset and is below $S_n$ in all these cases. The plate motion is 2 to 4 times larger than the slip at $W$ where the fault breaks as a whole, and for the slip law it drops by a factor of 2.5 to 3 where partial ruptures begin, as the first earthquake then comes much earlier. Local slip, plate motion and $S_n$ can therefore not be exchanged for each other, and the agreement for $\beta=1$ does not show that earthquakes nucleate at $S_n$. Part of the difference is slip deficit that the creeping part keeps at $W$; its spatial distribution was not analysed here.

### 5.4 Is there a threshold for full ruptures?

**Table 10.** Plate motion from the end of a full rupture to the next earthquake over $S_c$, for all such earthquakes on faults with $W>9L_b$. Same runs as in the onset maps. Last column: runs with both outcomes, and how many of them have an earthquake that stops at a larger value than one that breaks the fault. For $a-b$ of 0.0015 and 0.015 $S_c$ is interpolated from the runs with 0.005 and was not measured.

| law | runs | full ruptures: number, range |  | stops: number, range | both, reversed |
|---|---|---|---|---|---|
| aging | $a-b$ 0.005 | 545 | 0.87 to 1.61 | 1527, 0.01 to 1.06 | 12, 2 |
| aging | $a-b$ 0.015 | 409 | 0.99 to 1.43 | 1004, 0.04 to 0.67 | 0, 0 |
| aging | $a-b$ 0.0015 | 1216 | 1.05 to 1.98 | 194, 0.58 to 1.18 | 9, 0 |
| slip | $a-b$ 0.005 | 5116 | 1.61 to 7.81 | 772, 0.38 to 2.01 | 1, 1 |
| slip | $b$ 0.01 | 1021 | 2.06 to 6.10 | 573, 0.35 to 1.36 | 0, 0 |
| slip | $a-b$ 0.015 | 138 | 1.42 to 3.00 | 99, 0.92 to 1.60 | 1, 1 |
| slip | $a-b$ 0.0015 | 147 | 1.70 to 4.64 | 60, 1.46 to 1.85 | 2, 2 |
| two-state | $a-b$ 0.005 | 3625 | 2.24 to 7.30 | 104, 0.85 to 1.18 | 0, 0 |

![first_events.png](../first_events.png)

**Figure 4.** Every first earthquake after a full rupture: plate motion since that rupture over $S_c$. Quasi-dynamic, $b=0.02$, $a-b=0.005$ in the creeping part, $W>9L_b$. Triangles: the rupture stops; circles: it breaks the fault. Horizontal line: $S_c$. Points are spread sideways.

We compare the plate motion since the last full rupture with $S_c$, for the first earthquake after it (Fig. 4, Table 10). For the aging law and $a-b$ of 0.005 the two outcomes are separated by a value near $S_c$: a cut at 0.91, the best one for these events, has 99 percent of the full ruptures and 97 percent of those that stop on the right side. The value moves with the creeping part, to 1.12 at $a-b=0.0015$.

For the slip laws full ruptures in general follow more plate motion relative to $S_c$, by a factor of 1.4 or more. This is an observation, not a threshold: nearly all runs have only one of the two outcomes, so that any cut in the wide gap between them separates the runs. In all four slip-law runs that have both, a rupture stops after more plate motion than another one that breaks the fault. At $a/b=0.4$, $W/L_\infty=256$ ruptures stop at up to 2.01 $S_c$ and break the fault from 1.61 $S_c$. No single value of $v_{pl}t/S_c$ can describe these runs. Something else has to enter, such as the stress left by the ruptures before, or how far creep has entered the locked part. Cattania (2019) notes that ruptures can stop at $S>S_{full}$ after a previous partial rupture; here the previous rupture was a full one.

As medians per run and outcome, the best cuts are 0.98 to 1.07 for the aging law (right for 114 of 120), 1.61 for the slip law (92 of 92, 10 of them stop) and 2.42 for the two-state law (65 of 65, 4 of them stop). The medians hide the overlap.

The slip of the uppermost creeping cell at nucleation hardly depends on $W$ for the aging law up to $a/b=0.625$, as in the theory (exponent $-0.04$ to 0.06 for $a-b$ of 0.0015 and 0.005; 0.08 to 0.12 for 0.015 up to $a/b=0.5$).

### 5.5 Forces on the rupture tip

For 63 runs with stored slip and slip rate of all cells, at 58 points in parameter space around the onset, we computed the stress intensity at the tip from three parts: loading, which is plate motion and creep below; the change of friction in the locked part behind the tip; and radiation damping there. The first two are changes since the end of the last full rupture. The need is the work of friction and damping within $3L_b$ behind the tip, as a stress intensity. Table 11 is for tips at depths of 0.2 to 0.5 $W$, for the first earthquakes after a full rupture. Many stopping ruptures end below these depths, so not every run is in the table.

**Table 11.** Parts of the stress intensity at the tip relative to the need, median over runs, for two choices of the end of the last full rupture: at a maximum slip rate of $10^{-2}$ m/s, and after most of the afterslip, about four days later. Damping is the same for both. Last column: the need over $g^{1/2}$ from the surface. The later reference has one more run with full ruptures for the slip law (17).

|  |  |  |  | end at $10^{-2}$ m/s |  | after afterslip |  |  |  |
|---|---|---|---|---|---|---|---|---|---|
| law | rupture | runs | damping | loading | friction | loading | friction | sum | need$/g^{1/2}$ |
| aging | full | 18 | $-0.18$ | 1.04 | 0.20 | 0.61 | 0.58 | 1.04 | 1.02 |
| slip | full | 16 | $-1.39$ | 1.65 | 0.81 | 0.98 | 1.49 | 1.03 | 1.72 |
| slip | stops | 6 | $-0.49$ | 1.44 | 0.19 | 0.37 | 1.00 | 1.04 | 1.47 |
| two-state | full | 4 | $-1.23$ | 1.63 | 0.68 | 1.01 | 1.26 | 1.04 | 1.89 |
| two-state | stops | 3 | $-0.48$ | 1.46 | 0.09 | 0.43 | 1.08 | 1.02 | 1.61 |

Three results do not depend on the reference. The parts add up to the need within about 5 percent in the medians. Damping behind the tip is much larger for the slip laws than for the aging law. The need at the tip is close to the work at the surface, $g^{1/2}$, for the aging law, but 1.7 to 1.9 times $g^{1/2}$ for full ruptures with the slip laws. This last factor is similar to $\beta=1.5$ in the onset rule. We did not test whether one causes the other.

How the driving force is divided between loading and friction does depend on the reference. For the aging law, counted from the end of seismic slip, loading alone is about equal to the need, and friction and damping cancel. This agrees with the assumption of Cattania (2019) that the locked part contributes no net change over a cycle. Counted from after the afterslip, loading gives only 0.6 of the need. For the slip laws the sum of friction and damping changes from $-0.6$ to about zero for full ruptures. The division is therefore no explanation of the difference between the laws.

With zones of $1.5L_b$ and $6L_b$ for the need, loading for the aging law is 1.06 and 1.02 of the need, and for the slip law 1.86 and 1.48. For the slip law at small $a/b$ friction and damping are large and nearly cancel (10.6 and $-11.4$ at $a/b=0.1$, $W/L_\infty=724$), so that their sum is less certain there. Because damping is large for the slip laws, their onsets could be different with full elastodynamics. This is not tested.

## 6 Conclusions

1. The friction of the creeping region moves the onset of partial ruptures by a factor of up to more than three, and at $a/b=0.5$ in opposite directions for the aging and the slip law. Models should state it.
2. The slip law has partial ruptures only on wider faults than the aging law, at $a/b=0.5$ by a factor of 3 to 5, 13 to 20 and 8 to 11 for $a-b$ of 0.0015, 0.005 and 0.015 in the creeping part. A matched second state variable leaves the onset intervals overlapping for $a/b$ of 0.3 to 0.625.
3. In units of $L_\infty$ the onset of the aging law decreases with $a/b$ up to 0.75. $L_{nuc}$ is the better length, but does not collapse it fully.
4. Full elastodynamics moves the aging-law onset to faults 1.5 to 2.4 times wider for $a/b\le0.75$.
5. A reconstruction of the simulations of Cattania (2019) gives the same kind of sequence in 80 of 84 cases, the number of earthquakes per cycle within 25 percent in 35 of 47, and cycle times that agree with the published ones, if the published $L_\infty$ contains a modulus of 40 GPa and the simulations one of 30 GPa. This is inferred from the figures. The remaining differences are not explained. The onset of Wu and Chen (2014) is not reproduced, and the reason is open.
6. The energy balance with measured breakdown work gives most of the difference between the laws. It leaves out the creeping region. For the slip law plate motion over $S_c$ is larger before full ruptures in general, but does not decide single events near the onset.

**For models of fault networks**, partial ruptures begin on the smallest faults with the aging law and quasi-dynamic ruptures, among the cases compared here. A fault below this onset had no partial ruptures in these runs, but its full ruptures are not always periodic. This was tested in 2-D antiplane geometry only.

## 7 Open points

- The effect of the creeping region on the onset, and why it is not monotonic. For the slip law it was tested at $a/b=0.5$ only. Different evolution laws in the locked and the creeping part have not been tried.
- What decides whether a slip-law rupture stops near the onset, and an expression for the damping behind the tip.
- Why the work of friction and damping at the moving tip is 1.7 to 1.9 times the work at the surface ($g$) for full ruptures with the slip laws, as stress intensities, and whether this sets $\beta$.
- The slip law at $a/b=0.875$ (running), the two-state law at $a/b=0.5$, $W/L_\infty=215$ (running), and a longer FD run at $a/b=0.3$, $W/L_\infty=45$ (running).
- The onset of the slip law with full elastodynamics.
- The cause of the differences from Wu and Chen (2014) and, in single cases, from Cattania (2019); for the latter the modulus, the wave speed and the creeping part of each simulation.
- Dependence on the starting state other than at the $a/b$ given above, with equally long runs for both states.
- Two of the largest cases of the benchmark with the inferred width, $a/b=0.75$ at $W/L_\infty=416$ and 0.9 at 66.7 with about 43000 cells, have not been computed.
- Other $\sigma$, $d_c$ and $v_{pl}$ were not varied. In the QD equations $\sigma$ and $\mu/(2c_s)$ enter also through the damping, which does not scale with the lengths used here.

## Data and code

Input generation, scripts and tables are in `strike_slip_networks/antiplane_2d` of `interact`. The values read from Fig. 2a of Cattania (2019) are in `cattania_fig2a.txt`, the comparison in `bench_cattania.txt` and `bench_mu.txt`, single earthquakes and both rules for partial sequences in `first_events.txt`, the forces at the tip in `tip_table.txt`.

## A Tests of the differences from Cattania (2019)

**Size of the differences.** The published sizes are about a factor of two apart. With sizes in between, our jump is at $W/L_\infty$ of 58 to 67 for $a/b=0.15$, 63 to 70 for 0.225, 67 to 77 for 0.3, 60 to 70 for 0.525 and 42 to 48 for 0.675. At 0.225 and 0.675 it therefore begins right above the end of the published interval, while at 0.15, 0.3 and 0.525 the two are apart by a factor of at least 1.14, 1.31 and 1.30. Our onset is at 13 to 15.5 for $a/b=0.15$, at 6.7 to 7.9 for 0.525 and at 5.4 to 6.4 for 0.675. The upper ends are 18, 32 and 40 percent below the lower ends of the published intervals (18.9, 11.6 and 10.7). These are the smallest possible differences; as the onset can be anywhere in its interval, the true ones can be larger than one step of the published sizes.

**Tests of the differences.** We repeated the ten cases that differ, and most of the smaller ones, up to about 3400 cells, with one thing changed at a time (Table 12). For the largest, $a/b=0.825$, $W/L_\infty=47.7$ with about 10000 cells, half cells, damping and a longer creeping part were not tested; the numbers of nine cases below are without it. Not the reason are:

- the definition of an earthquake: the published threshold of 0.1 m/s is also ours, and merging events over 0 s to 1 h changes almost no case;
- the numerics: with half the cell size or a ten times smaller time step tolerance all but two of the nine cases stay as they are. At $a/b=0.225$ half the cell size gives the published value, so this case is close enough to the jump to depend on the discretisation. Cells twice as large in the creeping part, which the original study used and we do not, leave all but two of the nine as they are: $a/b=0.3$, $W/L_\infty=12.5$ becomes full ruptures only, as with every other numerical change, and 0.675 at 41.9 has 3 earthquakes per cycle. At 0.825 the smaller tolerance gives 2.12 and the larger cells 2.09, against 2.15. Over all 69 cases compared, 66 are in the published class with the larger cells, against 65;
- the compressed interaction matrix, used in the main set above about 2000 cells, while the tests have the dense one. With the dense matrix and nothing else changed, $a/b=0.3$, $W/L_\infty=101$ has 3.94 earthquakes per cycle as before, and 0.675 at 41.9 has 2.44 in place of 2.38. The other seven of the nine cases are dense in both. In all eleven cases of 2000 to 3400 cells the class is the same and the number of earthquakes per cycle differs by at most 0.06;
- the starting state, tested with two others for seven of the nine cases: only $a/b=0.3$, $W/L_\infty=12.5$ changes. It has two earthquakes per cycle for the first 7 cycles and full ruptures afterwards, as published. At 0.825 one other state was tested and changes nothing;
- small differences in $a$: $a/b$ larger or smaller by 0.015 at the same $W$, tested for 0.525 and 0.675, leaves both onsets. At 0.675, $W/L_\infty=41.9$, the smaller value gives 3 earthquakes per cycle.

**Table 12.** Earthquakes per cycle with one thing changed at a time, for ten cases selected because they differ from Cattania (2019): the four with another class at the onset, and for each of the six series with the jump in another interval the size at which the two studies fall on different sides of 2.5. The cases are not representative of the comparison. Published values are read from a colour scale and rounded; --: not tested. Ours: inferred $W$, creeping part as stated by Cattania (2019). $a-b$: same value in the creeping part of all cases. $2W$: creeping part twice as long. Damping: ten times stronger and weaker. Ours is with the compressed matrix for $a/b=0.3$, $W/L_\infty=101$ and for 0.675 at 41.9, the row of 0.825 throughout, all else with the dense one.

| $a/b$ | $W/L_\infty$ | publ. | ours | half | tol. | $a-b$ creeping |  |  | $2W$ | damping |  |
|---|---|---|---|---|---|---|---|---|---|---|---|
|  |  |  |  | cells | $10^{-6}$ | 0.005 | 0.01 | 0.02 |  | $\times10$ | $/10$ |
| onset, $b=0.02$ |  |  |  |  |  |  |  |  |  |  |  |
| 0.15 | 18.9 | 1 | 2.07 | 2.00 | 2.07 | 1.00 | 2.00 | 2.00 | 2.00 | 2.00 | 1.93 |
| 0.3 | 12.5 | 1 | 1.16 | 1.00 | 1.00 | 1.00 | 1.91 | 2.00 | 1.00 | 1.00 | 2.00 |
| onset, $b=0.01$ |  |  |  |  |  |  |  |  |  |  |  |
| 0.525 | 11.6 | 1 | 2.00 | 2.00 | 2.00 | 1.28 | 1.92 | 1.00 | 1.00 | 1.00 | 2.00 |
| 0.675 | 10.7 | 1 | 2.00 | 2.00 | 2.00 | 1.92 | 1.00 | 1.00 | 1.54 | 1.00 | 1.69 |
| jump, $b=0.02$ |  |  |  |  |  |  |  |  |  |  |  |
| 0.15 | 76.5 | 2 | 3.97 | 4.03 | 3.97 | 2.00 | 3.04 | 4.03 | 4.00 | 4.03 | 3.04 |
| 0.3 | 101 | 2 | 3.94 | 4.00 | 3.94 | 2.00 | 3.97 | 4.00 | 4.03 | 4.06 | 4.00 |
| jump, $b=0.01$ |  |  |  |  |  |  |  |  |  |  |  |
| 0.225 | 62.8 | 4 | 2.00 | 3.96 | 2.00 | 2.00 | 4.00 | 3.93 | 4.05 | 1.50 | 2.00 |
| 0.525 | 46.1 | 4 | 2.00 | 1.97 | 2.00 | 2.00 | 2.03 | 2.00 | 1.97 | 1.00 | 2.00 |
| 0.675 | 41.9 | 4 | 2.38 | 2.00 | 1.97 | 2.00 | 2.03 | 2.03 | 2.00 | 1.00 | 3.00 |
| 0.825 | 47.7 | 4 | 2.15 | - | 2.12 | 3.87 | 4.48 | 4.00 | - | - | - |

**Damping.** In our equations $b$ acts at given $a/b$ and $W/L_\infty$ only through the radiation damping, whereas the published jumps at $b=0.01$ and 0.02 are further apart than ours. The wave speed is not stated. Damping between 10 and 0.1 times ours does not remove the difference: strong damping gives the published onsets at $b=0.01$ but leaves only full ruptures at $a/b$ of 0.525 and 0.675 where the figure has 4 earthquakes per cycle, and weak damping gives the published value in none of the nine cases.

**Length of the creeping part.** Cattania (2019) reports that the average number of ruptures per cycle does not depend on the extent of the creeping part, tested from 0 to $12W$. In our runs twice the extent changes the class in several cases next to a transition, see below.

**Creeping part.** The friction of the creeping part has the strongest effect. At $b=0.02$ a value of $a-b=0.005$ in all cases, in place of the mirrored one, gives the published result in all four cases that differ; at $b=0.01$ a value of 0.02 does so in four of six. At $a/b=0.825$, $W/L_\infty=47.7$, where the mirrored value is only 0.00175, all three values tried (0.005, 0.01 and 0.02) give about the published 4 earthquakes per cycle. A creeping part with one value of $a$ (0.025) for all simulations would have $a-b$ of 0.005 and 0.015 for the two $b$. We tested this on further cases, chosen before they were computed. At $b=0.02$ it is further from the published value than the mirrored value at $a/b=0.15$, $W/L_\infty=150$ (3.0, published 3.5, mirrored 3.5) and at $a/b=0.9$, $W/L_\infty=8.13$ (1.2, 1.4, 1.5), and at $a/b=0.6$, $W/L_\infty=133$ (3.0, 3.9, 3.5), equal at $a/b=0.3$, $W/L_\infty=204$, and closer at $a/b=0.15$, $W/L_\infty=297$ (4.0, 4.1, 5.0) and at $a/b=0.9$, $W/L_\infty=16.6$ (2.3, 2.4, 2.0), so these six cases do not favour either. At $b=0.01$ it gives 7.9 at $a/b=0.375$, $W/L_\infty=164$ (published 4.0, mirrored 4.0), and over all cases of this $b$ the numbers agree no better: 9 of 14 within 25 percent, against 10 of 14. We therefore do not take it as the explanation. It would also contradict the statement of Cattania (2019) that $a-b$ is mirrored in all simulations. The single value 0.005 for both $b$ agrees better with the published numbers than the mirrored one over the cases computed with both (31 against 28 of 36 within 25 percent, 72 of 74 against 69 of 73 in the same class), but at $b=0.01$ it gives the published result in only one of the six cases that differ, and most of these cases had been seen before it was considered. A creeping part twice as long, with the mirrored $a-b$, gives the published result in three of the nine cases ($a/b=0.225$, $W/L_\infty=62.8$; 0.3 at 12.5; 0.525 at 11.6), but takes away the partial ruptures at $a/b=0.45$, $W/L_\infty=15.6$ and at 0.6, 8.2, where both studies had them. Over all cases computed with both, the agreement is no better: 65 of 69 in the same class against 64 of 68, and 23 of 29 within 25 percent against 24 of 31. The 4 earthquakes per cycle at $a/b=0.525$, $W/L_\infty=46.1$ and at $a/b=0.675$, $W/L_\infty=41.9$ are not reproduced by any of the changes; the most we find is 2 and 3.

## References

Ampuero, J.-P., Rubin, A. M. (2008), Earthquake nucleation on rate and state faults - Aging and slip laws, *J. Geophys. Res.*, 113, B01302, doi:10.1029/2007JB005082.

Barbot, S. (2019), Slow-slip, slow earthquakes, period-two cycles, full and partial ruptures, and deterministic chaos in a single asperity fault, *Tectonophysics*, 768, 228171, doi:10.1016/j.tecto.2019.228171.

Becker, T. W. (2000), Deterministic chaos in two state-variable friction sliders and the effect of elastic interactions, *GeoComplexity and the Physics of Earthquakes*, 120, 5-26, doi:10.1029/GM120p0005.

Cattania, C. (2019), Complex earthquake sequences on simple faults, *Geophys. Res. Lett.*, 46, 10384-10393, doi:10.1029/2019GL083628.

Cattania, C., Segall, P. (2019), Crack models of repeating earthquakes predict observed moment-recurrence scaling, *J. Geophys. Res. Solid Earth*, 124, 476-503, doi:10.1029/2018JB016056.

Erickson, B. A., Jiang, J., Barall, M., Lapusta, N., Dunham, E. M., Harris, R., Abrahams, L. S., Allison, K. L., Ampuero, J.-P., Barbot, S., Cattania, C., Elbanna, A., Fialko, Y., Idini, B., Kozdon, J. E., Lambert, V., Liu, Y., Luo, Y., Ma, X., Best McKay, M., Segall, P., Shi, P., van den Ende, M., Wei, M. (2020), The community code verification exercise for simulating sequences of earthquakes and aseismic slip (SEAS), *Seismol. Res. Lett.*, 91, 874-890, doi:10.1785/0220190248.

Gu, J.-C., Rice, J. R., Ruina, A. L., Tse, S. T. (1984), Slip motion and stability of a single degree of freedom elastic system with rate and state dependent friction, *J. Mech. Phys. Solids*, 32, 167-196, doi:10.1016/0022-5096(84)90007-3.

Hawthorne, J. C., Rubin, A. M. (2013), Laterally propagating slow slip events in a rate and state friction model with a velocity-weakening to velocity-strengthening transition, *J. Geophys. Res. Solid Earth*, 118, 3785-3808, doi:10.1002/jgrb.50261.

Rubin, A. M., Ampuero, J.-P. (2005), Earthquake nucleation on (aging) rate and state faults, *J. Geophys. Res.*, 110, B11312, doi:10.1029/2005JB003686.

Sun, H., Becker, T. W. (2026), Single fault earthquake cycle complexity, *Geophys. J. Int.*, 247, 1-23, doi:10.1093/gji/ggag316.

Wu, Y., Chen, X. (2014), The scale-dependent slip pattern for a uniform fault model obeying the rate- and state-dependent friction law, *J. Geophys. Res. Solid Earth*, 119, 4890-4906, doi:10.1002/2013JB010779.
