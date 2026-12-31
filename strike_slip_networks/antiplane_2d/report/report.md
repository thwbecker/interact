# When does a uniform fault stop breaking as a whole? Partial ruptures on 2-D antiplane faults for the aging, slip and two-state slip laws

Draft for discussion, author list to be added, 30 December 2026

This file is made from report.tex by tex2md.py.

## Abstract

In quasi-dynamic simulations of a uniform antiplane fault, the size at which partial ruptures begin depends on the friction of the adjacent creeping region as well as on the locked part and its evolution law. At $a/b=0.5$ the slip law requires faults about 3 to 5 times wider than the aging law for weak velocity strengthening ($a-b=0.0015$), and 13 to 20 times wider at $a-b=0.005$. With $a-b=0.005$ the onset is at a fault width $W$ of 5.7 to 38 nucleation lengths $L_\infty$ for the aging law and 32 to 512 for the slip law, for $a/b$ of 0.1 to 0.875 and 0.2 to 0.875. Runs with a different law in each part show that at $a/b=0.5$ most of this difference comes from the locked part at $a-b=0.005$, while both parts count at 0.0015. A slip law with two state variables that has the same critical stiffness and the same fracture energy for a velocity step has overlapping onset intervals, although its measured breakdown work is 16 to 21 percent lower for $a/b$ of 0.3 to 0.625. For the aging law with fully dynamic ruptures the onset is at 1.5 to 2.6 times the quasi-dynamic size for $a/b\le0.75$. In a reconstruction of the simulations of Cattania (2019), the kind of sequence agrees in 80 of 84 cases with earthquakes in both studies, and the number of earthquakes per cycle within 25 percent in 35 of 47. The number of earthquakes per cycle still differs by a factor of two in single cases, which we cannot explain. An energy balance with the measured breakdown work gives the right order of the difference between the laws but overestimates it by a factor of 1.6 to 3.1 for $a/b$ of 0.2 to 0.75, and it does not contain the creeping region; and for the slip law the plate motion since the last full rupture does not decide the outcome of single events near the onset. Next to some of the onsets full and partial ruptures are both possible, and the starting state decides which are found; this moves the onset by a factor of up to about 1.4.

## 1 Introduction

Models of seismicity on fault networks combine the interaction between faults with whatever complexity each fault produces by itself. The second part has to be known first. For a single, uniform fault it is set by the size of the fault relative to a length that friction and elasticity provide: small faults break as a whole, large ones produce partial ruptures and clustering (Wu and Chen, 2014; Cattania, 2019; Barbot, 2019).

Cattania (2019) gave a simple explanation. Slip in the creeping region loads the edge of the locked fault. An earthquake nucleates once this slip has reached $S_n$, which depends on the nucleation length but not on $W$. The rupture breaks the whole fault if the slip exceeds $S_{full}$, which grows as $W^{1/2}$. Partial ruptures begin where $S_n=S_{full}$, and the number of earthquakes per cycle, i.e. per full rupture, grows as $\alpha=S_{full}/S_n\propto(W/L_\infty)^{1/2}$. The simulations of that study use the aging law and quasi-dynamic ruptures. The author notes that the slip law has two opposite effects: a smaller nucleation length favours partial ruptures, a smaller fracture energy favours full ones. Yun et al. (2025) compared the two laws in one pair of quasi-dynamic antiplane models with otherwise equal, strongly heterogeneous parameters and found fewer partial ruptures with the slip law. They also show that $W/L_\infty$ alone does not predict how complex a sequence is when friction and stress vary along the fault. Here the fault is uniform, and we ask how far the size of the onset is set by the law and by the region around the fault.

This report has three parts. The first compares our computations with published ones for similar problems (section 3; details are in the appendix). The second maps the onset of partial ruptures for three evolution laws, and for the aging law also with full elastodynamics (section 4). The third asks which parts of the energy balance hold for each law (section 5). The purpose behind it is practical: to know how much of the complexity in models of many faults, for which we use quasi-dynamic ruptures and the aging law, already belongs to the single fault. Results in three dimensions are given by Sun and Becker (2026).

## 2 Model

### 2.1 Geometry, friction and loading

The setup is that of Cattania (2019). A vertical antiplane fault reaches from the free surface to depth $W$ with velocity-weakening friction ($a<b$) and continues to depth $2W$ with velocity strengthening. It is loaded by slip at the plate rate $v_{pl}$ below. The strength is

$$\tau=\sigma\left[f_0+a\ln\frac{v}{v_0}+b\ln\frac{v_0\theta}{d_c}\right],\qquad(1)$$

regularised at low slip rate, with the aging law $\dot\theta=1-v\theta/d_c$ or the slip law $\dot\theta=-(v\theta/d_c)\ln(v\theta/d_c)$. Quasi-dynamic (QD) runs use the radiation damping term $\mu v/(2c_s)$ in place of inertia. Parameters are given in Table 1; Cattania (2019) states $\sigma$, $d_c$, $b$, $v_{pl}$ and the extent of the creeping part, but not $\mu$ and $c_s$, which are our choice; what the figures imply for $\mu$ is discussed in section 3. The evolution law is the same in the locked and in the creeping part, except in the runs of Table 9.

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

The runs use `rsf_solve` of the `interact` package, a boundary element code with adaptive Runge-Kutta time steps. For larger faults the interaction matrix is compressed (relative tolerance $10^{-3}$); dense and compressed matrices gave the same sequences where both were tried. Two community benchmarks for this geometry were computed with the published parameters (Erickson et al., 2020). In BP1-QD, with full ruptures only, the time between earthquakes over 3000 years is 78.3 years for cells of 25 and 50 m; the codes compared there gave about 78.3 to 78.8 years. In BP2-QD, with alternating partial and full ruptures, there are 21 earthquakes in 1200 years for cells of 25, 50 and 100 m, and 103.5 years between the large ones at 25 m, against about 103 to 105 years in the published curves (read from the figure). Two of the codes compared there, one of them that of Cattania (2019), gave 21 at 25 and 50 m, and 21 and 23 at 100 m. Fully dynamic (FD) runs compute the same fault with inertia and wave propagation during ruptures.

The rule of Cattania is cells of at most $\min(L_\infty,L_b)/7.7$. Runs of our own next to all quasi-dynamic onsets have cells of half that size (15.4 per $\min(L_\infty,L_b)$) or less for all laws; the benchmark and part of the FD runs use the rule. The slip law needs the finer cells: with the coarser ones partial ruptures appeared one step in size too early at $a/b$ 0.5 and 0.625. With the aging law in the locked part both sides of 39 of the 40 onsets of Tables 8 and 9 were repeated with 30.8 cells (not at $a/b=0.625$ with $a-b=0.0015$ and the slip law in the creeping part). One onset moves, by one step: that at $a/b=0.75$, $a-b=0.015$ with one law, from 16 to 19 to 13.5 to 16, and 61.6 cells give the same as 30.8. Where no onset was found the largest size was not repeated. With the slip law or two state variables in both parts, both sides of the onsets were repeated as well (27 to 31.9 cells), except for the slip law at $a/b=0.875$ and at 0.1, where the largest size, 724, has full ruptures only. These have 15.4 cells, as have the three onsets with the slip law in the locked part and the aging law in the creeping part (Table 9); whether finer cells change them is not tested. The repetition moved three onsets: at $a/b$ 0.75 the partial ruptures at $W/L_\infty=90$ were numerical, for the slip law and for two state variables, and at $a/b$ 0.2 those of the two-state law at 512 did not occur from the standard start.

An earthquake is slip above 0.1 m/s; events less than one hour apart are merged, and the first quarter of each run is left out. A full rupture is one that slips the surface; between 1 and 10 $d_c$ of surface slip there are no events, so that the limit (5 $d_c$) does not matter. For the FD runs a full rupture is at least $0.9W$ long within the locked part; surface slip gives another class for two events of the FD runs used, one at $a/b=0.2$, $W/L_\infty=80$ and one at 0.3, 45; $N$ stays below or above 1.05 in both. A run covers 30 times a rough estimate of the recurrence time (20 stress drops of $(b-a)\sigma$), or 5 to 12 times for some of the runs with the slip law and with two state variables.

With $N$ the number of earthquakes per full rupture, a sequence has partial ruptures if $N>1.05$. Counting it as partial from the first partial rupture on gives the same onset in every series of this report but one, the FD series at $a/b=0.2$ (section 4), and the same class in all benchmark runs. No run has earthquakes but no full rupture. The onset is given as an interval: the largest size with full ruptures only and the smallest with partial ones, for the standard start, which is steady sliding with a perturbation of 0.1 percent. The interval is a step of the grid, not an error bar. Full ruptures only does not mean equal intervals: for $b=0.02$ the intervals after the first quarter are not all equal (within 1 percent) in 5 of 85 runs with the aging law, 15 of 122 with the slip law and 15 of 92 with two state variables, also on faults far below the onset. All but three of these runs, with two state variables, repeat after 2 to 7 earthquakes; one of the three has only two intervals. The coefficient of variation is up to 0.22.

A rupture that stops can come close to the surface. In two runs next to an onset, with the two-state law at $a/b=0.4$, $W/L_\infty=256$ and with the slip law at $a/b=0.5$, $W/L_\infty=152$ and $a-b=0.0015$ in the creeping part, all ruptures are longer than $0.9W$ if the creeping part is counted, but every second or third one does not reach the surface. These two onsets depend on the definition of a full rupture.

## 3 Comparison with published simulations

### 3.1 Cattania (2019)

This is an independent reconstruction, not a rerun: we do not have the input files. Fig. 2a of Cattania (2019) shows the number of earthquakes per cycle for all simulations of that study. We read $a/b$, $b$, $W/L_\infty$ and, from the colour scale, $N$ of the 88 seismic ones and ran these cases. The widths in metres are inferred, as described below. The axis was set by the three sizes given in the text (3.2, 13 and 415), which are reproduced within 1 percent; the colour scale ends at 10.

In all simulations of that study $a-b$ of the creeping part equals $b-a$ of the locked part (section 6 of the supporting information), and it does so in all runs of this section unless stated. The maps of section 4 have $a-b=0.005$ in the creeping part instead. The two are the same only at $a/b=0.75$, $b=0.02$, so that the maps are a comparison with Fig. 2a only there. The scaling with $L_\infty$ is expected to apply above a value of $a/b$ marked in Fig. 2 of Cattania (2019), about 0.5; the cases at smaller $a/b$ extend the comparison beyond it.

**Which width.** The published $L_\infty$ is larger than ours. For $a/b=0.75$, $b=0.02$ it is 20.5 m from Fig. 1 and the sizes in the text of Cattania (2019), against 15.3 m from eq. 4 with $\mu=30$ GPa and 20.4 m with 40 GPa, and the values in Fig. S2 are 1.31 to 1.34 times those of eq. 4 with $\mu=30$ GPa. This corresponds to a modulus of 40 GPa, which is not stated. We therefore ran two sets, both with $\mu=30$ GPa in the simulations. In the first, "inferred $W$", the width in metres follows from the published $W/L_\infty$ with 40 GPa in $L_\infty$, so that $W/L_\infty$ in our units is $4/3$ of the published value. In the second, "same $W/L_\infty$", the published ratio is used with 30 GPa in $L_\infty$. In a third, smaller set the modulus was 40 GPa in the simulations as well; it mostly gives the same sequences as the second (Table 3), with exceptions near the jumps: 4.04 against 2.00 earthquakes per cycle at $a/b=0.3$, $W/L_\infty=101$, and 3.52 against 2.00 at 0.525, 91.6.

The time between full ruptures distinguishes them (Table 2): with the inferred width it agrees with Fig. S4 of Cattania (2019) at all seven sizes, and in the other two sets it is 16 to 20 percent too short at $W/L_\infty$ of 3.2 and 13. At $W/L_\infty=52$ the two sets have 5.44 and 2.94 years against 4.7 to 5.8 in the figure, but there they also differ in the number of earthquakes per cycle, so that the two smaller sizes are the cleaner test. The simplest reading is that the published simulations have an antiplane modulus of 30 GPa and that 40 GPa is used only in $L_\infty$. A plane strain modulus $\mu/(1-\nu)$ with $\nu=0.25$ would be 40 GPa. This is our inference and needs to be confirmed. Below, $W/L_\infty$ is as published.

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

**Kind of sequence.** With the inferred width 86 of the 88 cases are finished; the other two are among the largest. Two have no earthquakes here, both at $W/L_\infty$ below 1. Of the other 84, 80 fall in the same class (Fig. 1a). The four exceptions ($a/b$ of 0.15, 0.3, 0.525 and 0.675) are at the largest size with full ruptures only in the published set; ours already have partial ones. The onset is in the same interval in 7 of 11 series and one step earlier in the other four, a step being a factor of about two. In one of the four, $a/b=0.3$ at $W/L_\infty=12.5$, the partial ruptures end within the run (appendix); counted over the last half of each run the class agrees in 81 of 84 cases and the interval in 8 of 11 series. On the 82 cases with earthquakes in all three sets the class agrees in 78 with the inferred width and in 76 with the same $W/L_\infty$.

**Earthquakes per cycle.** Where both studies have partial ruptures, the number of earthquakes per cycle agrees within 25 percent in 35 of 47 cases, with a median ratio of 1.01. On the 44 cases with partial ruptures in all three sets it is 32 with the inferred width and 31 with the same $W/L_\infty$, so that these counts do not distinguish the two; the cycle times do. The number increases with $W/L_\infty$ in the same way (Fig. 1b). It does not increase smoothly but jumps, mostly from 2 to 3 or 4, and half of the cases that disagree (6 of 12) are those where one study has jumped and the other has not (Table 4). Our jump is in the published interval at $a/b$ of 0.375, 0.45, 0.6, 0.75 and 0.9, one step earlier at 0.15 and 0.3 (both $b=0.02$), and one step later at 0.225, 0.525, 0.675 and 0.825 (all $b=0.01$).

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

**Two kinds of difference.** Four cases differ in class, all at the onset. Six series have the jump in another interval. Separately, 12 of the 47 cases with partial ruptures in both studies differ by more than 25 percent in $N$. We repeated the four and one case of each of the six series with one thing changed at a time: cell size, time step, coarser creeping cells as in the original study, matrix compression, starting state, $a$, damping, and the friction and length of the creeping part (appendix A). The friction and length of the creeping part and strong damping move the transitions by about as much as the differences; ten times our damping gives the published class in three of the four cases at the onset, but takes away the partial ruptures in two cases where the figure has 4 earthquakes per cycle. No value or rule that we tried gives the published result in all cases. The clearest open case is $a/b=0.525$, $b=0.01$, $W/L_\infty=46$: about 4 earthquakes per cycle in the figure, 2.0 here with the inferred width, 1.96 with the same $W/L_\infty$ and 1.97 with half the cell size, and between 1 and 2.03 in all other tests.

**Another test of the two codes.** In the community benchmark BP2-QD (Erickson et al., 2020), with $a/b=0.67$, both codes give the same alternation of partial and full ruptures and, at cells of 25 and 50 m, the same number of earthquakes. There the creeping part, the modulus and the wave speed are prescribed. This speaks against a general difference between the codes. It does not test where the number of earthquakes per cycle jumps: its size is about 23 in $W/L_\infty$ as defined by Cattania (2019), and at $a/b=0.675$ both studies have two earthquakes per cycle at 22.

**Summary of the benchmark.** The two codes agree in the kind of sequence, in how the number of earthquakes per cycle grows with $W/L_\infty$, and in the time between full ruptures. The size of a transition differs by up to one step of the published sizes in some series, and the reason is not known.

![bench_cattania.png](../bench_cattania.png)

**Figure 1.** Aging law, quasi-dynamic: simulations of Cattania (2019) and the same cases computed here, with the inferred width in metres and with the same $W/L_\infty$ in our units. (a) Largest size with full ruptures only to smallest size with partial ruptures; shaded, the estimate of that study. (b) Earthquakes per cycle; line, eq. 7 of that study. Symbols of this study are moved sideways by 4 percent.

The estimate $W/L_\infty=5\pm2$ of Cattania (2019) is the prediction of the energy balance, and its range is the scatter of $L_n/L_\infty$, the width of creep penetration at nucleation; it is not a fit to the onsets. At small $a/b$, outside the range for which it was derived, the onsets of both studies are larger (Fig. 1a). In the published set those at $a/b$ of 0.525 and 0.675 ($b=0.01$) are above it as well.

### 3.2 Wu and Chen (2014)

Wu and Chen (2014) studied a uniform fault in a whole space, loaded by steady slip all around and without a velocity-strengthening part. We approximated it by a fault buried at 50 times its length. Sizes are in units of their $h_c=(2/\pi)\mu d_c/[(b-a)\sigma]$ and $h^*=h_c/(1-a/b)$. These runs are from November 2026; their tables are kept (`old/comparison.txt`), the runs are not, so that this part was not checked again. Two of their transitions are reproduced within the steps of our grid, factors of about two, at $b/a$ of 1.33, 2 and 3: the change from slow to seismic events (at 3 it is only bounded from above, as the smallest fault is already seismic), and the move of nucleation from the centre to the ends at $W/h^*=5.5$.

The onset of partial ruptures is not. They place it at $W/h^*=33$ and show only full ruptures at $W/h_c=42$ ($b/a=2$, $W/h^*=21$). We find partial ruptures at $W/h_c$ of 31.5, 42 and 63 with cells of $h_c/10$, $h_c/20$ and $h_c/50$ alike. Cell size is therefore not the reason in this range. The buried half-space, the event threshold, the initial state and the length of the runs have not been tested. The difference is open.

### 3.3 Barbot (2019)

The antiplane faults of Barbot (2019) are loaded from both ends, so that half their width corresponds to our $W$. Table 5 gives the results in our units, half width over $L_\infty$, next to our onset at the nearest $a/b$. They are compatible at $a/b$ of about 0.7 and 0.5; at 0.4 partial ruptures are reported at 12.6, slightly below our interval. The conversion is approximate: it assumes a fault that is symmetric about its centre at all times, while single ruptures there can start at one end. The parameters were not rerun, and the creeping region differs from ours.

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

**Table 6.** Onset of partial ruptures from the standard start, $W/L_\infty$, for $b=0.02$ and $a-b=0.005$ in the creeping part. Other starting states: see text. The upper end for the slip law at 0.2 is confirmed with finer cells. Dagger: with the finest cells partial ruptures at 512 only from an alternating starting state. Double dagger: with 15.4 cells per $\min(L_\infty,L_b)$ on both sides, not repeated with finer ones. Section sign: upper end not settled, as a longer run at 64 has had full ruptures only since the first quarter, see text.

| $a/b$ | aging QD | slip QD | two-state QD | aging FD |
|---|---|---|---|---|
| 0.1 | 32 to 38 | none to 724 | no match | 45 to 64$^\S$ |
| 0.2 | 27 to 32 | 362 to 512 | none to 512$^\dagger$ | 54 to 64 |
| 0.3 | 19 to 23 | 256 to 362 | 256 to 362 | 45 to 64 |
| 0.4 | 13.5 to 16 | 181 to 256 | 181 to 256 | 32 to 38 |
| 0.5 | 11 to 13.5 | 181 to 215 | 181 to 215 | 23 to 27 |
| 0.625 | 8 to 9.5 | 128 to 181 | 128 to 181 | 13.5 to 16 |
| 0.75 | 5.7 to 6.7 | 90 to 128 | none to 90 | 9.5 to 11 |
| 0.875 | 8 to 9.5 | 32 to 45$^\ddagger$ | no match | 8 to 11 |

**Aging and slip law.** Fig. 2 and Table 6 show the main result. With the slip law partial ruptures do occur, but on wider faults: the ratio of the interval centres (geometric means) of the two laws is 14.6 to 17.5 at the six $a/b$ of 0.2 to 0.75 where both onsets are bracketed. At $a/b=0.875$ it is only about 4 (3.4 to 5.6 from the ends of the intervals). This holds for $a-b=0.005$ in the creeping part (section 4.1). The onset of the aging law decreases with $a/b$ up to 0.75 and is larger again at 0.875; that of the slip law decreases up to 0.875, except that the intervals at 0.4 and 0.5 overlap. Beyond the onset the sequences look alike: mostly one partial rupture per full one up to the largest slip-law faults, and about three earthquakes per cycle for the aging law from $W/L_\infty=64$ at $a/b$ of 0.625 and 0.75 and from 90 at 0.5. The coefficient of variation of the times between earthquakes reaches about 0.8 for both.

**Which length.** No single length collapses the onset (Fig. 3). For the aging law the interval centres vary by a factor of 5.6 in $W/L_\infty$, and the onset is nearly constant, 12 to 17, in $W/L_b$ for $a/b\le0.5$. $W/L_{nuc}$ does best: the centres are 6.2 to 11.3, a factor of 1.8, for all $a/b$, as expected if the two nucleation regimes of Rubin and Ampuero (2005) apply. For the slip law they are 107 to 182, a factor of 1.7, for $a/b$ of 0.2 to 0.75, against 4.0 in $W/L_\infty$ and 2.9 in $W/L_b$, although the regimes were derived for the aging law only. The onset of the slip law at $a/b=0.875$, 38 in both $W/L_\infty$ and $W/L_{nuc}$, is outside this range, so that no length used here works for the slip law at all $a/b$.

**Two state variables.** For $a/b$ of 0.3 to 0.625 the onset intervals of the matched two-state law and the slip law overlap, despite the different measured breakdown work. At $a/b=0.5$ both are 181 to 215. At $a/b=0.2$ the slip law has partial ruptures at $W/L_\infty=512$ and the two-state law, from the same start and with the finest cells, does not; from an alternating state it does. A single quasi-static slider behaves differently with the two laws: with one state variable, sustained oscillations exist only at the critical stiffness, while with two they exist over a range below it, with period doubling and irregular motion near its lower end, about 0.85 of the critical value for $\beta_1=1$, $\beta_2=0.84$, $\rho=0.048$ (Gu et al., 1984; Becker, 2000). In chains of sliders with the two-state law Becker (2000) found the pattern of slip to be set by the interaction of the sliders rather than by the friction law, and expected the same for faults. The overlapping onsets agree with this, but our $\beta_i$ and $\rho$ differ from those of the slider studies, and we have not computed the slider with ours.

**Length of the runs.** Yun et al. (2025) report a sequence that became periodic only after 23 large earthquakes, so that short runs can mistake a transient for a state. On both sides of every quasi-dynamic onset we therefore counted $N$ separately in the second, third and fourth quarter of the run. Runs with full ruptures only have none that stop in these three quarters (12 to 182 full ruptures), and those with partial ruptures have them up to the end. The first quarter is a transient in some runs: 10 of the 474 runs with full ruptures only have one to three partial ruptures there, all in the first 3 percent of the run, among them the largest full-only sizes of the slip law at $a/b$ of 0.5, 0.625 and 0.75. The weakest case is the aging law at $a/b=0.75$, $W/L_\infty=6.7$, where the only partial rupture is in the last quarter. The runs of the aging law on both sides of the onset were therefore repeated three times as long. All eight onsets stay the same, with 36 to 90 full ruptures in a row on the lower side after the first quarter; at $a/b=0.75$, $W/L_\infty=6.7$ there are now three partial ruptures among 37 earthquakes. At 0.875 there are 41 full ruptures in a row on the lower side and 30 partial ruptures among 61 earthquakes on the upper one. The same was done for the aging law with $a-b$ of 0.0015 and 0.015 in the creeping part (section 4.1), at all $a/b$: no onset changes, with 42 to 100 full ruptures in a row on the lower side and 24 to 43 partial ones on the upper side. The exception is the lower side at $a/b=0.75$, $a-b=0.015$, which was run with 30.8 cells for the standard length only and has 20 full ruptures in a row.

**Dependence on $b$.** For the slip law with $b=0.01$ the onset is at 181 to 256 for $a/b=0.3$ and 128 to 181 for $a/b=0.5$, one step below that for $b=0.02$. With $a-b$ of the creeping part fixed at 0.005, its ratio to $b$ also changes.

**Starting state.** For the slip law at $a/b=0.625$, $W/L_\infty=128$, both regular full ruptures and alternating partial and full ruptures are found, depending on the state the run starts from, with 15.4 and 30.8 cells per $\min(L_\infty,L_b)$. With 30.8 cells both last: 132 full ruptures in a row after the first quarter from the standard start, and 33 cycles of a partial and a full rupture from an alternating one, up to the end of the run. With 7.7 cells only the alternating one was found, and with 61.6 cells only the alternating start was run, for three earthquakes. The onset is 128 to 181 from the standard start, and 90 to 128 if the alternating start is admitted. The two-state law does the same at $a/b=0.2$, $W/L_\infty=512$: with 30.8 cells per $\min(L_\infty,L_b)$ the standard start gives 120 full ruptures in a row, while an alternating state was followed for five cycles only and had not changed by then. The windows are too different to call both states stable. With 15.4 cells the standard start leads to alternation after 20 full ruptures, so close to the onset the cell size can decide which state is reached. For the slip law at $a/b=0.5$, $W/L_\infty=181$ with 15.4 cells an alternating start still alternates after the four cycles that were run, while with 30.8 and 61.6 cells it goes over to full ruptures (one partial rupture and then 84 full ones with 30.8). In the other slip-law cases tested, the largest size with full ruptures only at $a/b$ of 0.2, 0.3 and 0.4 from an alternating state and from full ruptures $W/L_\infty=256$ at $a/b$ of 0.4 and 0.5 and 181 at 0.625 (93 earthquakes, alternating to the end), the onset did not depend on the start. The runs at 256 and the one with 61.6 cells are short, with 5, 6 and 3 earthquakes. For the slip law at $a/b$ of 0.75 and 0.875 there are only runs of 3 to 5 earthquakes from other states, and for $b=0.01$ none.

For the aging law both sides of every onset in Table 8 were started from the state of a fault with the other kind of sequence, and run as long as from the standard start (`start_table.txt`). In 16 of 22 series the onset stays the same. In the other six both sequences exist next to it (Table 7): a run that starts from full ruptures keeps them at the first one or two sizes above the onset. The runs next to the onset from the standard start were repeated with 30.8 cells, with the same result except at $a/b=0.875$, $a-b=0.015$, $W/L_\infty=11$: there an alternating start goes on alternating with 15.4 cells, but with 30.8 it goes over to full ruptures after one partial rupture. Four of the six were also run three times as long, with 60 to 96 full ruptures in a row. At $a/b=0.75$, $a-b=0.015$, $W/L_\infty=16$ the kind of sequence does not follow that of the source: with 30.8 cells the steady start leads to alternation, but the states of both a regular and an alternating sequence lead to full ruptures only. The onset can therefore be given only to within a factor of about 1.4 without the starting state, and differences of this size between single series should not be interpreted. The ratio of the onsets of the two laws at $a/b=0.625$ is 14.9 in place of 17.5 if both start from full ruptures.

**Table 7.** Series with the aging law in the locked part in which the onset of partial ruptures, $W/L_\infty$, depends on the starting state. Other start: state of a fault with full ruptures only, or of one with alternating partial and full ruptures. The size next to the onset from the standard start has 30.8 cells per $\min(L_\infty,L_b)$, the larger ones 15.4 to 30.8. Star: with 15.4 cells only; with 30.8 the sequence is that from the standard start (at 11 full ruptures only for the aging law, at 23 and 27 partial ones for the slip law), so that these two series are not counted. In the series with the slip law at $a-b=0.015$, $a/b=0.3$ the runs at 19 started from alternating sequences and go over to full ruptures; none started from full ones. Two stars: with 30.8 and 61.6 cells; with 15.4 the standard start leads to full ruptures only at 16.

| creeping part | $a-b$ | $a/b$ | standard start | other start |  |
|---|---|---|---|---|---|
| aging | 0.005 | 0.625 | 8 to 9.5 | 9.5 to 11 | full |
| aging | 0.005 | 0.875 | 8 to 9.5 | 9.5 to 11 | full |
| aging | 0.015 | 0.2 | 16 to 19 | 19 to 23 | full |
| aging | 0.015 | 0.4 | 13.5 to 16 | 19 to 23 | full |
| aging | 0.015 | 0.625 | 11 to 13.5 | 16 to 19 | full |
| aging | 0.015 | 0.75 | 13.5 to 16$^{**}$ | 16 to 19 | full |
| aging | 0.015 | 0.875 | 11 to 13.5 | 9.5 to 11$^*$ | alternating |
| slip | 0.005 | 0.1 | 38 to 45 | 45 to 54 | full |
| slip | 0.005 | 0.4 | 19 to 23 | 23 to 27 | full |
| slip | 0.015 | 0.1 | 19 to 23 | 27 to 32$^*$ | full |
| slip | 0.015 | 0.2 | 19 to 23 | 16 to 19 | alternating |
| slip | 0.015 | 0.3 | 13.5 to 16 | 19 to 23 | full |
| slip | 0.015 | 0.4 | 16 to 19 | 19 to 23 | full |
| slip | 0.015 | 0.625 | 13.5 to 16 | 16 to 19 | full |

**Elastodynamics.** With the aging law and fully dynamic ruptures the onset moves to wider faults: the ratio of the interval centres (geometric means), FD to QD, is 1.54, 2.00, 2.57, 2.37, 2.04, 1.69 and 1.65 for $a/b$ from 0.1 to 0.75; at 0.875 it is 1.08 and the intervals overlap. The runs next to the onset at $a/b$ of 0.4 to 0.75 were repeated three times as long and give the same intervals: 16 to 36 full ruptures in a row on the lower side after the first quarter, and 11 to 14 partial ruptures among 24 to 44 earthquakes on the upper one. At 0.3 the longer run moved the onset from 38 to 45 up to 45 to 64, because it had rested on one partial rupture at 45, the twelfth earthquake, which is in the first quarter of the longer run; 47 full ruptures follow, 44 of them after that quarter. At 0.875 the longer runs have 16 full ruptures in a row on the lower side, and one partial rupture after every two full ones up to the end on the upper. At 0.3 the upper side, repeated in the same way, has 22 partial ruptures among 58 earthquakes, six of them in the last quarter.

Two versions of the code were used. In the earlier one the last entry of the record of slip rates from which a dynamic phase starts could belong to a rejected time step. This was corrected on 24 December 2026. The onsets at $a/b\ge0.4$ have the corrected version on both sides. Those at 0.1 and 0.2 have it on the lower side only, and that at 0.3 on neither. The correction can change the order of full and partial ruptures: at $a/b=0.2$, $W/L_\infty=64$ with 7.7 cells per $\min(L_\infty,L_b)$ there are seven partial ruptures between 6 and 16 years with the earlier version, and two, at 6 and 8 years, with the corrected one, followed by 14 full ones. Twenty pairs of finished runs with the same input exist (`fd_versions.txt`). In 14 of them the order of full and partial ruptures is the same as far as both runs go, in six it differs from the 10th to the 33rd earthquake on, and in none does the kind of sequence change (partial ruptures or full ones only, by our limit on $N$). The pairs include the longer runs on the upper side at $a/b$ of 0.4 to 0.75: at 0.625 and 0.75 the order is the same, at 0.5 it differs from the 33rd earthquake on with the same number of partial ruptures, and at 0.4 from the 24th on, with 11 partial ruptures among 44 earthquakes in place of 13 among 42. The three upper sides at 0.1 to 0.3 and the lower one at 0.3 are being repeated with the corrected version and are not finished. At $a/b=0.3$, $W/L_\infty=45$ there are only full ruptures so far, 35 in 57 percent of the run, without the single partial one of the earlier version. At 64 there are three partial ruptures among 13 earthquakes in 16 percent for $a/b=0.3$, one among nine in 12 percent for 0.2, and none among three in 4 percent for 0.1. Until these are done the onsets at 0.1 and 0.2 rest partly, and that at 0.3 entirely, on the earlier version.

Two of the onsets are less certain for other reasons. At $a/b=0.2$ the standard run at $W/L_\infty=64$ had 16 full ruptures in a row after the first quarter, but the longer run has 18 partial ruptures among 56 earthquakes after its first quarter, from 28 years, the 26th earthquake, on, nine of them in the last quarter (earlier version, 15.4 cells). At 54 a longer run with 7.7 cells and the corrected version has two partial ruptures among 45 earthquakes after the first quarter, both between 0.5 and 0.75 of the run ($N=1.047$, just below our limit); counted from the first partial rupture on, the onset would be 45 to 54. The run at 54 with 15.4 cells is not finished; at 32 percent it has one partial rupture among 19 earthquakes, the tenth. At $a/b=0.1$ the lower side has 36 full ruptures in a row, but the upper end rests on a standard run at 64 with two partial ruptures among 17 earthquakes, neither in its last quarter (earlier version). The longer run there is not finished: at 51 percent of its length it has had 18 full ruptures in a row since the last partial one, and no partial one after its first quarter. If this goes on, the onset at 0.1 is between 64 and 90, where there are partial ruptures up to the end of the run, and the ratio to the quasi-dynamic one is 2.2 in place of 1.54. With 7.7 cells and the corrected version there is one partial rupture among 22 earthquakes at 64, the 19th. The longer run at $a/b=0.2$, $W/L_\infty=80$ is not finished either; it has partial ruptures up to the last one computed, at 41 percent.

The upper ends have 15.4 cells per $\min(L_\infty,L_b)$ except at 0.875 (7.7); the lower ends have 7.7 except at 0.3. Above the onset one run goes back to full ruptures: at $a/b=0.75$, $W/L_\infty=16$, three times as long as the standard run, there are two partial ruptures among the first five earthquakes and 33 full ones in a row after them, while there are partial ruptures up to the end at 11 and at 23. Whether another starting state gives partial ruptures at 16 was not tested. This run has the earlier version. The repetition with the corrected one has the same order so far, ten earthquakes in 25 percent of the run. For $a/b\le0.75$ quasi-dynamic models produce partial ruptures on smaller faults than fully dynamic ones, but the pattern with $a/b$ is similar. FD runs were not made for the slip law.

![phase_diagram_compare.png](../phase_diagram_compare.png)

**Figure 3.** Onset intervals of all laws against $W/L_\infty$ and $W/L_b$.

### 4.1 Friction of the creeping region

**Table 8.** Onset of partial ruptures, $W/L_\infty$, for three values of $a-b$ in the creeping part. Quasi-dynamic, $b=0.02$, from the standard start; other starts in Table 7.

| law | $a/b$ | 0.0015 | 0.005 | 0.015 |
|---|---|---|---|---|
| aging | 0.1 | above 54 | 32 to 38 | 19 to 23 |
| aging | 0.2 | above 54 | 27 to 32 | 16 to 19 |
| aging | 0.3 | 45 to 54 | 19 to 23 | 16 to 19 |
| aging | 0.4 | 45 to 54 | 13.5 to 16 | 13.5 to 16 |
| aging | 0.5 | 32 to 38 | 11 to 13.5 | 13.5 to 16 |
| aging | 0.625 | 27 to 32 | 8 to 9.5 | 11 to 13.5 |
| aging | 0.75 | 19 to 23 | 5.7 to 6.7 | 13.5 to 16 |
| aging | 0.875 | 11 to 13.5 | 8 to 9.5 | 11 to 13.5 |
| slip | 0.5 | 128 to 152 | 181 to 215 | 128 to 152 |

The onset is not a property of the locked part alone (Table 8). At $a/b=0.5$ the intermediate value of the three gives the smallest onset for the aging law and the largest for the slip law. From 0.0015 to 0.005 the two onsets move in opposite directions, by a factor of 2.9 down for the aging law and 1.4 up for the slip law. From 0.005 to 0.015 they do so too, but for the aging law by one step of the grid only, which is not more than the starting state can do in other series. All series use the same length, so that this does not depend on how $L_\infty$ is defined. The slip-law onset is at 3.4 to 4.8, 13.4 to 19.5 and 8.0 to 11.3 times the size of the aging-law onset for $a-b$ of 0.0015, 0.005 and 0.015, where the ranges follow from the ends of the intervals.

For the aging law a creeping region close to velocity neutral moves the onset to 2 to 4 times larger faults for most $a/b$, and the effect of $a-b$ is not monotonic for $a/b\ge0.5$ from the standard start, and for $a/b\ge0.4$ from full ruptures. The slip law was computed at $a/b=0.5$ only. We have no explanation for either.

**Table 9.** Onset of partial ruptures, $W/L_\infty$, with different evolution laws in the locked and the creeping part, next to those with one law (Table 8), for three values of $a-b$ in the creeping part. From the standard start; other starts in Table 7. Star: at one of the next larger sizes there are full ruptures only again, see text.

| locked, creeping | $a/b$ | 0.0015 | 0.005 | 0.015 |
|---|---|---|---|---|
| aging, slip | 0.1 | above 54 | 38 to 45 | 19 to 23 |
| aging, slip | 0.2 | above 54 | 38 to 45 | 19 to 23 |
| aging, slip | 0.3 | above 54 | 27 to 32 | 13.5 to 16$^*$ |
| aging, slip | 0.4 | above 54 | 19 to 23 | 16 to 19 |
| aging, slip | 0.5 | above 54 | 13.5 to 16 | 13.5 to 16 |
| aging, slip | 0.625 | 32 to 38 | 11 to 13.5 | 13.5 to 16 |
| aging, slip | 0.75 | 16 to 19$^*$ | 8 to 9.5 | 16 to 19 |
| aging, slip | 0.875 | above 13.5 | 8 to 9.5 | 11 to 13.5 |
| aging, aging | 0.5 | 32 to 38 | 11 to 13.5 | 13.5 to 16 |
| slip, aging | 0.5 | 64 to 90 | 152 to 181 | 90 to 128 |
| slip, slip | 0.5 | 128 to 152 | 181 to 215 | 128 to 152 |

**Which part of the fault makes the difference between the laws.** So far the evolution law was the same in both parts. In a further set of runs only one part has the slip law (Table 9). With $a-b$ of 0.005 and 0.015 most of the difference between the laws comes from the locked part. At $a/b=0.5$ the slip law in the locked part alone moves the onset to 14 and 7 times larger faults (interval centres), and in both parts to 16 and 9.5 times larger ones. The slip law in the creeping part alone moves it by a factor of 1.0 to 1.4 for $a-b=0.005$ at all $a/b$. With $a-b=0.0015$ both parts count at $a/b=0.5$: the slip law in the locked part gives a factor of 2.2 out of 4.0, and in the creeping part it moves the onset from 32 to 38 to above 54, the largest size computed. For the law in the creeping part alone there is no such increase with smaller $a-b$ at $a/b$ of 0.625 and 0.75: the factor is 1.2 and 0.8 at 0.0015, against 1.4 and 1.4 at 0.005.

For the slip law in the creeping part alone the runs on both sides of all onsets, and the largest ones where there is none, were repeated three times as long. No onset changes: after the first quarter there are 43 to 95 full ruptures in a row on the lower side and 14 to 49 partial ones, up to the end of the run, on the upper side.

In two series the kind of sequence does not change only once with size from the standard start. With $a-b=0.0015$ and $a/b=0.75$ there is one partial rupture for every two full ones at 19, full ruptures only at 27, and partial ones again at 32. This is the same with 30.8 cells per $\min(L_\infty,L_b)$ and in longer runs, and the sizes with full ruptures only return to them from an alternating state. At 23 the cell size decides: with 15.4 cells one partial rupture at the start is followed by 92 full ones in a row, with 30.8 and 61.6 cells every fourth earthquake is partial, up to the end of the run. The finer runs are taken as right, so that only 27 lies out of order. With $a-b=0.015$ and $a/b=0.3$ the ruptures alternate at 16, are full only at 19 and alternate at 23, also with 30.8 cells. Here the return to full ruptures is a matter of the start: from full ruptures 16 has full ruptures only, and the sequence changes once, between 19 and 23.

With two laws the onset depends on the starting state in 6 of 17 series (Table 7); in a seventh it does so with 15.4 cells, but not with 30.8. The factors of 1.0 to 1.4 for the slip law in the creeping part at $a-b=0.005$ become 0.85 to 1.7 if all runs start from full ruptures. For either start the factor is above one at seven of the eight $a/b$, so that the direction is systematic, but its size at a single $a/b$ is not larger than the effect of the starting state.

The creeping part does not act through the breakdown work. Measured at the surface in the same runs, $g$ differs between the three values of $a-b$ by 3 percent in the median and at most 6 percent for the aging law at $W/L_\infty\ge6.7$ (more on smaller faults, where nucleation takes up much of the fault), and by 2 to 8 percent for the slip law (`creep_work.txt`). $S_c$ changes by half of that, while the onset moves by a factor of up to more than three. What changes may be the slip at which earthquakes nucleate, or the state of stress they run into; neither was tested.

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

The law enters through $g$ and $L_n$. Both were measured in the runs with full ruptures only, $g$ in the largest one below the onset and $L_n$ in the largest one for which slip was stored in all cells. $g$ is about 365 to 390 for the aging law and 10 to 26 for the slip law; the values follow $\ln^2(r)/2$ and $\ln r$, $r=v\theta_i/d_c$, the forms expected for the two laws (Ampuero and Rubin, 2008).

$L_n$ is less certain. It depends on the slip rate from which a cell counts as creeping; Table 10 gives it for $v_{pl}/10$ and $v_{pl}/100$. In the theory it does not depend on $W$. For the aging law this holds within about 20 percent of the middle value up to $a/b=0.75$ (largest over smallest up to 1.4). For the slip law it does not: $L_n$ grows from 3.9-5.6 to 6.8-7.5$\,L_b$ between $W/L_\infty$ of 90 and 256 at $a/b=0.5$, with 6.3-7.3$\,L_b$ at 362, and by a factor of more than two between 32 and 181 at 0.625 for the first limit (`nucleation_length.txt`). Values from small faults would therefore give too small an onset. As the onset goes with $L_n^2$, an uncertainty of 20 percent in $L_n$ is one of 40 percent in the onset.

**Table 10.** Onset $W/L_\infty$ calculated from eq. (8) with $\beta=1$ and measured $L_n$ and $g$, the $\beta$ that would give the centre of the observed interval, and the onset in the runs from the standard start. $L_n$ is from the run at $W/L_\infty=X$; ranges are for cells faster than $v_{pl}/10$ and $v_{pl}/100$.

| law | $a/b$ | $X$ | $L_n/L_b$ | $g$ | onset, $\beta=1$ | $\beta$ needed | runs |
|---|---|---|---|---|---|---|---|
| aging | 0.1 | 32 | 1.8 | 378 | 16 | 0.7 | 32 to 38 |
| aging | 0.2 | 23 | 2.1 to 2.2 | 377 | 13 to 14 | 0.7 | 27 to 32 |
| aging | 0.3 | 16 | 2.4 to 2.9 | 374 | 10 to 15 | 0.7 to 0.8 | 19 to 23 |
| aging | 0.4 | 11 | 2.9 to 3.5 | 370 | 8 to 12 | 0.7 to 0.9 | 13.5 to 16 |
| aging | 0.5 | 11 | 4.1 to 4.2 | 364 | 8 | 0.8 | 11 to 13.5 |
| aging | 0.625 | 8 | 7.1 to 7.5 | 366 | 8 | 0.9 to 1.0 | 8 to 9.5 |
| aging | 0.75 | 5.7 | 14.9 to 16.5 | 370 | 6 to 8 | 1.0 to 1.1 | 5.7 to 6.7 |
| aging | 0.875 | 8 | 58.8 to 80.1 | 391 | 6 to 11 | 0.8 to 1.1 | 8 to 9.5 |
| slip | 0.2 | 64 | 1.8 to 2.4 | 10 | 366 to 651 | 0.9 to 1.2 | 362 to 512 |
| slip | 0.3 | 256 | 2.9 to 3.6 | 13 | 432 to 666 | 1.2 to 1.5 | 256 to 362 |
| slip | 0.4 | 181 | 4.1 to 4.6 | 15 | 393 to 495 | 1.4 to 1.5 | 181 to 256 |
| slip | 0.5 | 181 | 6.0 to 6.5 | 17 | 357 to 419 | 1.4 to 1.5 | 181 to 215 |
| slip | 0.625 | 128 | 9.8 to 10.5 | 21 | 253 to 291 | 1.3 to 1.4 | 128 to 181 |
| slip | 0.75 | 64 | 20.5 to 21.2 | 24 | 192 to 205 | 1.3 to 1.4 | 90 to 128 |
| slip | 0.875 | 5.7 | 32.6 to 48.7 | 26 | 27 to 60 | 0.8 to 1.3 | 32 to 45 |

With $\beta=1$ eq. (8) gives the onset within a factor of about two for both laws, and the right order of the difference between them, which is mainly the ratio of the breakdown work (Table 10). It underestimates the onset of the aging law at $a/b\le0.5$, where $L_\infty$ is not the nucleation length, and overestimates that of the slip law at $a/b$ of 0.3 to 0.75; at 0.2 and 0.875 the calculated range overlaps the onset interval. The calculated ratio of the two onsets, for the centres of the ranges, is 28 to 47 for $a/b$ of 0.2 to 0.75, against 14.6 to 17.5 in the runs, too large by a factor of 1.6 to 3.1. At 0.875 it is about 5, against 4.4 in the runs. The $\beta$ needed is 0.7 to 0.9 for the aging law at $a/b\le0.5$ and 0.8 to 1.1 above, and 1.3 to 1.5 for the slip law at $a/b$ of 0.4 to 0.75. One rule with the same $\beta$ for both laws is therefore not enough. All of this is a calculation after the fact, because $g$ and $L_n$ were taken from runs next to the onset. The equation contains no property of the creeping part, although the onset depends on it.

One onset was calculated before it was computed, that of the slip law at $a/b=0.875$: 59 for $\beta=1$ and 26 for $\beta=1.5$, with $L_n$ from a small fault. It is at 32 to 45, between the two. With the range of $L_n$ now known the calculation gives 27 to 60 for $\beta=1$, so that this is no sharp test. The $\beta$ needed is 0.8 to 1.4 if the ends of the onset interval are used, which overlaps with that at $a/b$ of 0.4 to 0.75 (1.2 to 1.7 in the same way). $L_n$ is from a small fault here and was not measured near the onset.

### 5.3 Slip at nucleation: three measures

Eq. (8) mixes quantities that are not the same. $S_n$ is an estimate of local slip next to the locked part from the creep penetration; the plate motion $v_{pl}t$ since the last full rupture is what the threshold below is tested with; and $S_c$ assumes uniform slip at and below $W$. Table 11 gives them for the same first earthquakes after a full rupture, with the slip measured in the uppermost creeping cell, afterslip included.

**Table 11.** First earthquakes after a full rupture on both sides of the onset, medians in $d_c$: plate motion since the full rupture, slip of the uppermost creeping cell in the same time, $S_n$ from eq. 2 of Cattania (2019) with the range of $L_n$ in Table 10, and $S_c$. Quasi-dynamic, $b=0.02$, $a-b=0.005$ in the creeping part.

| law | $a/b$ | $W/L_\infty$ | outcome | events | $v_{pl}t$ | slip at $W$ | $S_n$ | $S_c$ |
|---|---|---|---|---|---|---|---|---|
| aging | 0.3 | 19 | full | 22 | 182 | 68 | 109-132 | 149 |
| aging | 0.3 | 23 | full | 12 | 183 | 67 | 109-132 | 165 |
| aging | 0.3 | 23 | stops | 6 | 175 | 65 | 109-132 | 165 |
| aging | 0.5 | 11 | full | 16 | 170 | 81 | 133-137 | 157 |
| aging | 0.5 | 13.5 | full | 14 | 188 | 85 | 133-137 | 175 |
| aging | 0.5 | 13.5 | stops | 3 | 185 | 84 | 133-137 | 175 |
| slip | 0.3 | 256 | full | 67 | 343 | 85 | 132-164 | 102 |
| slip | 0.3 | 362 | stops | 45 | 75 | 84 | 132-164 | 125 |
| slip | 0.5 | 181 | full | 63 | 327 | 112 | 195-212 | 139 |
| slip | 0.5 | 215 | stops | 24 | 132 | 122 | 195-212 | 158 |

The table shows two values of $a/b$; `first_events.txt` has all. The slip at $W$ changes little across the onset for these, and is below $S_n$ at all $a/b$ but 0.875 (for the slip law at 0.1 only for the lower limit of slip rate, as $L_n$ is zero for the other), where it is within or just below the range of $S_n$ for the aging law and above it for the slip law. Where the fault breaks as a whole the plate motion is larger than the slip at $W$ by a factor that falls from 4.4 at $a/b=0.1$ to 1.5 at 0.875 for the slip law; for the aging law it is 1.3 at 0.875. For the slip law it drops by a factor of 2.5 to 4.6 where partial ruptures begin ($a/b$ of 0.2 to 0.75), as the first earthquake then comes much earlier; at $a/b=0.4$, where the first earthquake can also break the fault, by 1.4 in that case. At 0.875 it hardly drops: 582 $d_c$ at $W/L_\infty=32$, and at 45 478 before full ruptures and 552 before those that stop. The plate motion before a rupture that stops can depend on the cells: at $a/b=0.3$, $W/L_\infty=362$ it is 75 $d_c$ with 30.8 and 115 $d_c$ with 15.4 cells, with $N=2$ in both. Local slip, plate motion and $S_n$ can therefore not be exchanged for each other, and the rough agreement for $\beta=1$ does not show that earthquakes nucleate at $S_n$. Part of the difference is slip deficit that the creeping part keeps at $W$; its spatial distribution was not analysed here.

### 5.4 Is there a threshold for full ruptures?

**Table 12.** Plate motion from the end of a full rupture to the next earthquake over $S_c$, for all such earthquakes on faults with $W>9L_b$. Same runs as in the onset maps. Last column: runs with both outcomes, and how many of them have an earthquake that stops at a larger value than one that breaks the fault. For $a-b$ of 0.0015 and 0.015 $S_c$ is interpolated from the runs with 0.005; the values of $g$ measured in the runs themselves, which differ by a few percent (section 4.1), were not used.

| law | runs | full ruptures: number, range |  | stops: number, range | both, reversed |
|---|---|---|---|---|---|
| aging | $a-b$ 0.005 | 543 | 0.87 to 1.65 | 1527, 0.01 to 1.07 | 12, 2 |
| aging | $a-b$ 0.015 | 393 | 0.60 to 1.43 | 1015, 0.04 to 0.87 | 1, 1 |
| aging | $a-b$ 0.0015 | 1217 | 1.05 to 1.98 | 194, 0.58 to 1.18 | 9, 0 |
| slip | $a-b$ 0.005 | 4714 | 1.27 to 7.81 | 670, 0.38 to 2.01 | 2, 2 |
| slip | $b$ 0.01 | 938 | 2.06 to 6.10 | 573, 0.35 to 1.36 | 0, 0 |
| slip | $a-b$ 0.015 | 137 | 1.42 to 3.00 | 99, 0.92 to 1.60 | 1, 1 |
| slip | $a-b$ 0.0015 | 147 | 1.70 to 4.64 | 60, 1.46 to 1.85 | 2, 2 |
| two-state | $a-b$ 0.005 | 3266 | 2.24 to 7.30 | 126, 0.85 to 1.18 | 0, 0 |

![first_events.png](../first_events.png)

**Figure 4.** Every first earthquake after a full rupture: plate motion since that rupture over $S_c$. Quasi-dynamic, $b=0.02$, $a-b=0.005$ in the creeping part, $W>9L_b$. Triangles: the rupture stops; circles: it breaks the fault. Horizontal line: $S_c$. Points are spread sideways.

We compare the plate motion since the last full rupture with $S_c$, for the first earthquake after it (Fig. 4, Table 12). For the aging law and $a-b$ of 0.005 the two outcomes are separated by a value near $S_c$: a cut at 0.91 has 99 percent of the full ruptures and 97 percent of those that stop on the right side; a cut at 0.975 has 96 and 99 percent and the most right in total. The value moves with the creeping part, to 1.12 at $a-b=0.0015$. At $a-b=0.015$ it is 1.02, but in one run ($a/b=0.5$, $W/L_\infty=16$) a rupture breaks the fault at 0.60 $S_c$ and another one stops at 0.87 $S_c$.

For the slip laws full ruptures in general follow more plate motion relative to $S_c$, by a factor of 1.4 or more in all runs but one, where it is 1.27 or more. This is an observation, not a threshold: nearly all runs have only one of the two outcomes, so that any cut in the wide gap between them separates the runs. In all five slip-law runs that have both, a rupture stops after more plate motion than another one that breaks the fault. At $a/b=0.4$, $W/L_\infty=256$ ruptures stop at up to 2.01 $S_c$ and break the fault from 1.61 $S_c$. At $a/b=0.875$, $W/L_\infty=45$ they stop at up to 1.62 $S_c$ and break the fault from 1.27 $S_c$. In the five runs the largest value of a rupture that stops is 4 to 28 percent above the smallest of one that breaks the fault. The sequences are repeating cycles, so that the many earthquakes of a run are not independent samples: the evidence is five runs, not the number of events. No single value of $v_{pl}t/S_c$ can describe these runs. Something else has to enter, such as the stress left by the ruptures before, or how far creep has entered the locked part. Cattania (2019) notes that ruptures can stop at $S>S_{full}$ after a previous partial rupture; here the previous rupture was a full one.

As medians per run and outcome, the best cuts are 0.98 to 1.07 for the aging law (right for 114 of 120), 1.40 for the slip law (94 of 95, 11 of them stop) and 2.42 for the two-state law (66 of 66, 5 of them stop). The medians hide the overlap.

The slip of the uppermost creeping cell at nucleation hardly depends on $W$ for the aging law up to $a/b=0.5$, as in the theory (exponent $-0.04$ to 0.06 up to $a/b=0.5$ for $a-b$ of 0.0015 and 0.005, 0.09 to 0.14 for 0.015; at $a/b=0.625$ it is 0.01 for $a-b=0.0015$, 0.19 for 0.005 and 0.40 for 0.015; `first_events.txt`).

### 5.5 Forces on the rupture tip

For 63 runs with stored slip and slip rate of all cells, at 57 points in parameter space around the onset, we computed the stress intensity at the tip from three parts: loading, which is plate motion and creep below; the change of friction in the locked part behind the tip; and radiation damping there. The first two are changes since the end of the last full rupture. The need is the work of friction and damping within $3L_b$ behind the tip, as a stress intensity. Table 13 is for tips at depths of 0.2 to 0.5 $W$, for the first earthquakes after a full rupture. Many stopping ruptures end below these depths, so not every run is in the table.

**Table 13.** Parts of the stress intensity at the tip relative to the need, median over runs, for two choices of the end of the last full rupture: at a maximum slip rate of $10^{-2}$ m/s, and after most of the afterslip, 3.7 to 4.0 days later. Damping is the same for both. Last column: the need over $g^{1/2}$ from the surface. The later reference has one more run with full ruptures for the slip law (17).

|  |  |  |  | end at $10^{-2}$ m/s |  | after afterslip |  |  |  |
|---|---|---|---|---|---|---|---|---|---|
| law | rupture | runs | damping | loading | friction | loading | friction | sum | need$/g^{1/2}$ |
| aging | full | 18 | $-0.18$ | 1.04 | 0.20 | 0.61 | 0.58 | 1.04 | 1.02 |
| slip | full | 16 | $-1.39$ | 1.65 | 0.81 | 0.98 | 1.49 | 1.03 | 1.72 |
| slip | stops | 6 | $-0.49$ | 1.44 | 0.19 | 0.37 | 1.00 | 1.04 | 1.47 |
| two-state | full | 4 | $-1.23$ | 1.63 | 0.68 | 1.01 | 1.26 | 1.04 | 1.89 |
| two-state | stops | 2 | $-0.67$ | 1.47 | 0.22 | 0.41 | 1.30 | 1.02 | 1.64 |

Three results do not depend on the reference. The parts add up to the need within about 5 percent in the medians; about 2 percent of that is numerical, as the computed stress intensities are 2.2 percent larger than closed-form solutions. Damping behind the tip is much larger for the slip laws than for the aging law. The need at the tip is close to the work at the surface, $g^{1/2}$, for the aging law, but 1.7 to 1.9 times $g^{1/2}$ for full ruptures with the slip laws. This factor depends on the length of the zone in which the work is counted: for 1.5, 3 and $6L_b$ it is 1.54, 1.72 and 1.94 with the slip law, 1.71, 1.89 and 2.11 with two state variables, and 1.00, 1.02 and 0.99 with the aging law. The excess for the slip laws is therefore certain, its size is not, and it can not be equated with a value of $\beta$ in the onset rule.

How the driving force is divided between loading and friction does depend on the reference. For the aging law, counted from the end of seismic slip, loading alone is about equal to the need, and friction and damping cancel. This agrees with the assumption of Cattania (2019) that the locked part contributes no net change over a cycle. Counted from after the afterslip, loading gives only 0.6 of the need. For the slip laws the sum of friction and damping changes from $-0.6$ to about zero for full ruptures. The division is therefore no explanation of the difference between the laws.

With zones of $1.5L_b$ and $6L_b$ for the need, loading for the aging law is 1.06 and 1.02 of the need, and for the slip law 1.86 and 1.48. For the slip law at small $a/b$ friction and damping are large and nearly cancel (10.6 and $-11.4$ at $a/b=0.1$, $W/L_\infty=724$), so that their sum is less certain there. Because damping is large for the slip laws, their onsets could be different with full elastodynamics. This is not tested.

## 6 Conclusions

1. The friction of the creeping region moves the onset of partial ruptures by a factor of up to more than three, and at $a/b=0.5$, between $a-b$ of 0.0015 and 0.005, in opposite directions for the aging and the slip law. Models should state it.
2. The slip law has partial ruptures only on wider faults than the aging law, at $a/b=0.5$ by a factor of 3 to 5, 13 to 20 and 8 to 11 for $a-b$ of 0.0015, 0.005 and 0.015 in the creeping part, but at $a/b=0.875$ by 3 to 6 only. At $a/b=0.5$ most of it comes from the law in the locked part, except for $a-b=0.0015$, where both parts count. A matched second state variable leaves the onset intervals overlapping for $a/b$ of 0.3 to 0.625.
3. In units of $L_\infty$ the onset of the aging law decreases with $a/b$ up to 0.75. $L_{nuc}$ is the better length for the aging law, and for the slip law at $a/b$ of 0.2 to 0.75; a factor of 1.8 between the interval centres remains for the aging law, and 1.7 for the slip law at $a/b$ of 0.2 to 0.75. At 0.875 the slip law departs from it.
4. The onset is not always a single size. In 6 of 22 series with the aging law, and for the slip law at $a/b=0.625$, regular full ruptures and sequences with partial ones both exist at the same size, depending on the starting state. The onset moves by a factor of up to about 1.4.
5. Full elastodynamics moves the aging-law onset to faults 1.5 to 2.6 times wider for $a/b\le0.75$.
6. A reconstruction of the simulations of Cattania (2019) gives the same kind of sequence in 80 of 84 cases (81 if the last half of each run is used), the number of earthquakes per cycle within 25 percent in 35 of 47, and cycle times that agree with the published ones, if the published $L_\infty$ contains a modulus of 40 GPa and the simulations one of 30 GPa. This is inferred from the figures. The remaining differences are not explained. The onset of Wu and Chen (2014) is not reproduced, and the reason is open.
7. The energy balance with measured breakdown work gives the right order of the difference between the laws, and overestimates it by a factor of 1.6 to 3.1 for $a/b$ of 0.2 to 0.75. It leaves out the creeping region, and the slip at which earthquakes nucleate is known to a factor of two only. For the slip law plate motion over $S_c$ is larger before full ruptures in general, but does not decide single events near the onset.

**For models of fault networks**, partial ruptures begin on the smallest faults with the aging law and quasi-dynamic ruptures, among the cases compared here for $a/b\le0.75$; at 0.875 the quasi-dynamic and fully dynamic onsets overlap. A fault below this onset had no partial ruptures after the first quarter of these runs, but its full ruptures are not always equally spaced. This was tested in 2-D antiplane geometry only.

## 7 Open points

- The effect of the creeping region on the onset, and why it is not monotonic. For the slip law it was tested at $a/b=0.5$ only, with one and with two laws.
- What decides whether a slip-law rupture stops near the onset, and an expression for the damping behind the tip.
- Why the work of friction and damping at the moving tip is larger than the work at the surface ($g$) for full ruptures with the slip laws, 1.5 to 2.1 times as stress intensities, depending on the zone, and whether this affects the onset.
- The onset of the slip law at $a/b=0.875$ with finer cells, and why it is so much closer to that of the aging law there than at smaller $a/b$.
- With full elastodynamics, the onset at $a/b=0.1$ (64 or 90), that at 0.2 with finer cells on the lower side, and the runs at 0.1 to 0.3 that so far are finished only with the earlier version of the code (section 4).
- The onset of the slip law with full elastodynamics.
- The cause of the differences from Wu and Chen (2014) and, in single cases, from Cattania (2019); for the latter the modulus, the wave speed and the creeping part of each simulation.
- How far the two kinds of sequence coexist for the slip law, where the other start was tried at few sizes, and with full elastodynamics, where only one starting state was used.
- Two of the largest cases of the benchmark with the inferred width, $a/b=0.75$ at $W/L_\infty=416$ and 0.9 at 66.7 with about 43000 cells, have not been computed.
- Other $\sigma$, $d_c$ and $v_{pl}$ were not varied. In the QD equations $\sigma$ and $\mu/(2c_s)$ enter also through the damping, which does not scale with the lengths used here.

## Data and code

Input generation, scripts and tables are in `strike_slip_networks/antiplane_2d` of `interact`. The values read from Fig. 2a of Cattania (2019) are in `cattania_fig2a.txt`, the comparison in `bench_cattania.txt` and `bench_mu.txt`, single earthquakes and both rules for partial sequences in `first_events.txt`, the forces at the tip in `tip_table.txt`, the runs from other starting states in `start_table.txt`, and the fully dynamic runs in `fd_runs.txt` and, with both versions of the code, `fd_versions.txt`.

## A Tests of the differences from Cattania (2019)

**Size of the differences.** The published sizes are about a factor of two apart. With sizes in between, our jump is at $W/L_\infty$ of 58 to 67 for $a/b=0.15$, 63 to 70 for 0.225, 67 to 77 for 0.3, 60 to 70 for 0.525 and 42 to 48 for 0.675. At 0.225 and 0.675 it therefore begins right above the end of the published interval, while at 0.15, 0.3 and 0.525 the two are apart by a factor of at least 1.14, 1.31 and 1.30. Our onset is at 13 to 15.5 for $a/b=0.15$, at 6.7 to 7.9 for 0.525 and at 5.4 to 6.4 for 0.675. The upper ends are 18, 32 and 40 percent below the lower ends of the published intervals (18.9, 11.6 and 10.7). These are the smallest possible differences; as the onset can be anywhere in its interval, the true ones can be larger than one step of the published sizes.

**Tests of the differences.** We repeated the ten cases that differ, and most of the smaller ones, up to about 3400 cells, with one thing changed at a time (Table 14). For the largest, $a/b=0.825$, $W/L_\infty=47.7$ with about 10000 cells, half cells, damping and a longer creeping part were not tested; the numbers of nine cases below are without it. Not the reason are:

- the definition of an earthquake: the published threshold of 0.1 m/s is also ours. Events less than one hour apart are merged here. No merging, one minute and one day change the number of earthquakes per cycle in 6, 4 and 11 of 85 runs, but in none of them the class or the side of 2.5 on which it falls (`report_checks.txt`). Merging within one day takes most of the 11 further away from the published number; $a/b=0.15$ at $W/L_\infty=76.5$ and 0.3 at 101 become 2.97 and 2.94 in place of 3.97 and 3.94, against 2 published;
- the numerics: with half the cell size or a ten times smaller time step tolerance all but two of the nine cases stay as they are. At $a/b=0.225$ half the cell size gives the published value, so this case is close enough to the jump to depend on the discretisation. Cells twice as large in the creeping part, which the original study used and we do not, leave all but two of the nine as they are: $a/b=0.3$, $W/L_\infty=12.5$ becomes full ruptures only, as with every other numerical change, and 0.675 at 41.9 has 3 earthquakes per cycle. At 0.825 the smaller tolerance gives 2.12 and the larger cells 2.09, against 2.15. Over all 69 cases compared, 66 are in the published class with the larger cells, against 65;
- the compressed interaction matrix, used in the main set above about 2000 cells, while the tests have the dense one. With the dense matrix and nothing else changed, $a/b=0.3$, $W/L_\infty=101$ has 3.94 earthquakes per cycle as before, and 0.675 at 41.9 has 2.44 in place of 2.38. The other seven of the nine cases are dense in both. In all eleven cases of 2000 to 3400 cells the class is the same and the number of earthquakes per cycle differs by at most 0.06;
- the starting state, tested with two others for seven of the nine cases: only $a/b=0.3$, $W/L_\infty=12.5$ changes. It has two earthquakes per cycle for the first 7 cycles and full ruptures afterwards, as published. At 0.825 one other state was tested and changes nothing;
- small differences in $a$: $a/b$ larger or smaller by 0.015 at the same $W$, tested for 0.525 and 0.675, leaves both onsets. At 0.675, $W/L_\infty=41.9$, the smaller value gives 3 earthquakes per cycle.

**Table 14.** Earthquakes per cycle with one thing changed at a time, for ten cases selected because they differ from Cattania (2019): the four with another class at the onset, and for each of the six series with the jump in another interval the size at which the two studies fall on different sides of 2.5. The cases are not representative of the comparison. Published values are read from a colour scale and rounded; --: not tested. Ours: inferred $W$, creeping part as stated by Cattania (2019). $a-b$: same value in the creeping part of all cases. $2W$: creeping part twice as long. Damping: ten times stronger and weaker. Ours is with the compressed matrix for $a/b=0.3$, $W/L_\infty=101$ and for 0.675 at 41.9, the row of 0.825 throughout, all else with the dense one.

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

**Creeping part.** The friction of the creeping part has the strongest effect. At $b=0.02$ a value of $a-b=0.005$ in all cases, in place of the mirrored one, gives the published result in all four cases that differ; at $b=0.01$ a value of 0.02 does so in four of six. At $a/b=0.825$, $W/L_\infty=47.7$, where the mirrored value is only 0.00175, all three values tried (0.005, 0.01 and 0.02) give about the published 4 earthquakes per cycle. A creeping part with one value of $a$ (0.025) for all simulations would have $a-b$ of 0.005 and 0.015 for the two $b$. We tested this on further cases, chosen before they were computed. At $b=0.02$ it is further from the published value than the mirrored value at $a/b=0.15$, $W/L_\infty=150$ (3.0, published 3.5, mirrored 3.5) and at $a/b=0.9$, $W/L_\infty=8.13$ (1.2, 1.4, 1.5), and at $a/b=0.6$, $W/L_\infty=133$ (3.0, 3.9, 3.5), equal at $a/b=0.3$, $W/L_\infty=204$, and closer at $a/b=0.15$, $W/L_\infty=297$ (4.0, 4.1, 5.0) and at $a/b=0.9$, $W/L_\infty=16.6$ (2.3, 2.4, 2.0), so these six cases do not favour either. At $b=0.01$ it gives 7.9 at $a/b=0.375$, $W/L_\infty=164$ (published 4.0, mirrored 4.0), and over all cases of this $b$ the result is mixed: 9 of 14 numbers within 25 percent, against 10 of 14 for the mirrored value, but 32 of 32 cases in the same class against 30 of 32, and an rms difference of $\ln N$ of 0.36 against 0.40. We therefore do not take it as the explanation. It would also contradict the statement of Cattania (2019) that $a-b$ is mirrored in all simulations. The single value 0.005 for both $b$ agrees better with the published numbers than the mirrored one over the cases computed with both (31 against 28 of 36 within 25 percent, 72 of 74 against 69 of 73 in the same class), but at $b=0.01$ it gives the published result in only one of the six cases that differ, and most of these cases had been seen before it was considered. A creeping part twice as long, with the mirrored $a-b$, gives the published result in three of the nine cases ($a/b=0.225$, $W/L_\infty=62.8$; 0.3 at 12.5; 0.525 at 11.6), but takes away the partial ruptures at $a/b=0.45$, $W/L_\infty=15.6$ and at 0.6, 8.2, where both studies had them. Over all cases computed with both, the agreement is no better: 65 of 69 in the same class against 64 of 68, and 23 of 29 within 25 percent against 24 of 31. The 4 earthquakes per cycle at $a/b=0.525$, $W/L_\infty=46.1$ and at $a/b=0.675$, $W/L_\infty=41.9$ are not reproduced by any of the changes; the most we find is 2 and 3.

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

Yun, J., Gabriel, A.-A., May, D. A., Fialko, Y. (2025), Effects of stress and friction heterogeneity on spatiotemporal complexity of seismic and aseismic slip on strike-slip faults, *J. Geophys. Res. Solid Earth*, 130}, number={12, e2025JB031270, doi:10.1029/2025JB031270.
