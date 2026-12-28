# When does a uniform fault stop breaking as a whole? Partial ruptures on 2-D antiplane faults for the aging, slip and two-state slip laws

Draft for discussion, author list to be added, 27 December 2026

This file is made from report.tex by tex2md.py.

## Abstract

A uniform velocity-weakening fault next to a creeping region breaks in periodic full ruptures if it is small, and in sequences of partial and full ruptures if it is large. Cattania (2019) explained the change for the aging law by an energy balance and found it at a fault width $W$ of about $5\pm2$ nucleation lengths $L_\infty$. We repeat her quasi-dynamic simulations one to one with an independent code, and then map where partial ruptures begin over $a/b$ of 0.1 to 0.875 for the aging law, the slip law, and a slip law with two state variables. With the aging law, full ruptures only or partial and full ruptures occur in the same cases as in hers in 80 of 84 finished ones; the others are at the onset, where the two studies differ by at most one step (a factor of about two) in fault size. The number of earthquakes per cycle agrees within 25 percent in 35 of 47 cases and grows in the same way with fault size. The slip law needs faults about 10 to 20 times wider than the aging law, $W/L_\infty$ of 90 to 512, and the two-state law, matched to it in critical stiffness and fracture energy, begins in the same intervals for $a/b$ of 0.3 to 0.625. For the aging law with fully dynamic ruptures the onset is at 1.4 to 2.4 times the quasi-dynamic size for $a/b\le0.75$. Neither $a/b$ and the evolution law alone nor a single nucleation length fix the onset: the friction of the creeping region shifts it by a factor of more than three. For the aging law the rupture is driven by loading alone, as Cattania assumes; for the slip laws radiation damping behind the rupture tip takes away part of the driving force, and full ruptures need about 1.5 times the slip of the energy balance. The energy balance with the measured fracture energy of each law gives the right order of the onset for both laws, but not its dependence on $a/b$ for the aging law, nor that on the creeping region.

## 1 Introduction

Models of seismicity on fault networks combine the interaction between faults with whatever complexity each fault produces by itself. The second part has to be known first. For a single, uniform fault it is set by the size of the fault relative to a length that friction and elasticity provide: small faults break as a whole and periodically, large ones produce partial ruptures and clustering (Wu and Chen, 2014; Cattania, 2019; Barbot, 2019).

Cattania (2019) gave a simple explanation. Slip in the creeping region loads the edge of the locked fault. An earthquake nucleates once this slip has reached $S_n$, which depends on the nucleation length but not on $W$. The rupture breaks the whole fault if the slip exceeds $S_{full}$, which grows as $W^{1/2}$. Partial ruptures begin where $S_n=S_{full}$, and the number of earthquakes per cycle, i.e. per full rupture, grows as $\alpha=S_{full}/S_n\propto(W/L_\infty)^{1/2}$. Her simulations use the aging law and quasi-dynamic ruptures. She notes that the slip law has two opposite effects: a smaller nucleation length favours partial ruptures, a smaller fracture energy favours full ones.

This report has three parts. The first documents how our computations compare with published ones for the same problem (section 3). The second maps the onset of partial ruptures for three evolution laws, and for the aging law also with full elastodynamics (section 4). The third asks which parts of the energy balance hold for each law (section 5). The purpose behind it is practical: to know how much of the complexity in models of many faults, for which we use quasi-dynamic ruptures and the aging law, already belongs to the single fault. Results in three dimensions are given by Sun and Becker (2026).

## 2 Model

### 2.1 Geometry, friction and loading

The setup is that of Cattania (2019). A vertical antiplane fault reaches from the free surface to depth $W$ with velocity-weakening friction ($a<b$) and continues to depth $2W$ with velocity strengthening. It is loaded by slip at the plate rate $v_{pl}$ below. The strength is

$$\tau=\sigma\left[f_0+a\ln\frac{v}{v_0}+b\ln\frac{v_0\theta}{d_c}\right],\qquad(1)$$

regularised at low slip rate, with the aging law $\dot\theta=1-v\theta/d_c$ or the slip law $\dot\theta=-(v\theta/d_c)\ln(v\theta/d_c)$. Quasi-dynamic (QD) runs use the radiation damping term $\mu v/(2c_s)$ in place of inertia. Parameters are given in Table 1; Cattania states $\sigma$, $d_c$, $b$ and $v_{pl}$, but not $\mu$ and $c_s$, which are our choice; what her figures imply for $\mu$ is discussed in section 3.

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

For two state variables with the slip law (Gu et al., 1984) the state term is the sum of two, with $b_1+b_2=b$ and $d_{c1}/d_{c2}=0.2$. The ratio $b_2/b_1$ and $d_{c1}$ are chosen so that both the critical stiffness and the fracture energy are those of the slip law with one state variable. The critical stiffness of a spring slider with this law is, from eq. 12b of Gu et al. (1984) in the scaling of Becker (2000),

$$\frac{k_{cr}d_{c1}}{a\sigma}=\frac{\beta_1-1+\rho\left[2\beta_1+(\beta_2-1)(2+\rho)\right]+\left\{4\rho^2(\beta_1+\beta_2-1)+\left[\beta_1-1+\rho^2(\beta_2-1)\right]^2\right\}^{1/2}}{2(1+\rho)},\qquad(2)$$

with $\beta_i=b_i/a$ and $\rho=d_{c1}/d_{c2}$. In eq. 10 of Becker (2000) the plus sign before the square root is missing in print; the value given there, 0.08028 for $\beta_1=1$, $\beta_2=0.84$, $\rho=0.048$, is that of eq. 2. The eigenvalues of the linearised slider equations give the same critical stiffness for all runs used here. The matching is possible only for $a/b$ between about 0.17 and 0.83.

### 2.2 Lengths

We use $L_b=\mu d_c/(b\sigma)$ and the nucleation half-length for the aging law at $a/b$ above about 0.5 (Rubin and Ampuero, 2005),

$$L_\infty=\frac{L_b}{\pi(1-a/b)^2}.\qquad(3)$$

Rubin and Ampuero (2005) find two regimes. For $a/b<0.3781$ the state variable has no time to heal or to reach steady state while slip runs away ($v\theta/d_c\gg1$); slip then accelerates on a patch of fixed half-length $1.3774\,L_b$, whatever the value of $a$. For larger $a/b$ the patch expands towards $L_\infty$, which is a good approximation above about 0.5. For small $a/b$, $L_\infty$ is shorter than $1.3774\,L_b$ and is not the nucleation length. We call the larger of the two $L_{nuc}$; it changes from one to the other at $a/b=0.52$, which is a simplification of the transition. For the slip law these are reference lengths only: its nucleation zone is smaller and shrinks as slip accelerates (Ampuero and Rubin, 2008).

### 2.3 Numerical method and definitions

The runs use `rsf_solve` of the `interact` package, a boundary element code with adaptive Runge-Kutta time steps. For larger faults the interaction matrix is compressed (relative tolerance $10^{-3}$); dense and compressed matrices gave the same sequences where both were tried. Two community benchmarks for this geometry were computed with the published parameters (Erickson et al., 2020). In BP1-QD, with full ruptures only, the time between earthquakes over 3000 years is 78.3 years for cells of 25 and 50 m; the codes compared there gave about 78.3 to 78.8 years. In BP2-QD, with alternating partial and full ruptures, there are 21 earthquakes in 1200 years for cells of 25, 50 and 100 m, and 103.5 years between the large ones at 25 m. Two of the codes compared there, one of them that of Cattania (2019), gave 21 at 25 and 50 m, and 21 and 23 at 100 m. Fully dynamic (FD) runs compute the same fault with inertia and wave propagation during ruptures.

Cells are at most $\min(L_\infty,L_b)/7.7$ for the aging law, the rule of Cattania, and half of that for the slip law. The slip law needs the finer cells: with the coarser ones partial ruptures appeared one step in size too early at $a/b$ 0.5 and 0.625. The smallest sizes with partial ruptures were then repeated with cells half as large again. This moved two onsets: at $a/b$ 0.75 the partial ruptures of the slip law at $W/L_\infty=90$ were numerical, and at $a/b$ 0.2 those of the two-state law at 512 did not occur from the standard start.

An earthquake is slip above 0.1 m/s; events less than one hour apart are merged. A full rupture is one that slips the surface; between 1 and 10 $d_c$ of surface slip there are no events, so that the limit (5 $d_c$) does not matter. For the FD runs a full rupture is at least $0.9W$ long. The first quarter of each run is left out, and a run covers 30 times a rough estimate of the recurrence time (20 stress drops of $(b-a)\sigma$), or 8 to 12 times for some of the slip-law runs near the onset. The onset is given as an interval: the largest size with full ruptures only and the smallest with partial ones. It is a step of the grid, not an error bar.

## 3 Comparison with published simulations

### 3.1 Cattania (2019)

Fig. 2a of Cattania (2019) shows the number of earthquakes per cycle for all her simulations. We read $a/b$, $b$, $W/L_\infty$ and the number of earthquakes per cycle of the 88 seismic ones from the published figure and ran the same cases. The axis was set by the three sizes given in her text (3.2, 13 and 415), which are reproduced within 0.6 percent; the colour scale ends at 10.

In all her simulations $a-b$ of the creeping part equals $b-a$ of the locked part (section 6 of her supporting information), and it does so in all runs of this section. The maps of section 4 have $a-b=0.005$ in the creeping part instead. The two are the same only at $a/b=0.75$, $b=0.02$, so that the maps are a comparison with her Fig. 2a only there.

**Which length.** Her $L_\infty$ is larger than ours. For $a/b=0.75$, $b=0.02$ it is 20.5 m from her Fig. 1 and the sizes in her text, and the values in her Fig. S2 are 1.31 to 1.34 times those of eq. 3 with $\mu=30$ GPa. This corresponds to a modulus of 40 GPa, which she does not state. We therefore ran two sets. In the first the faults have her width in metres and $\mu=30$ GPa, so that $W/L_\infty$ in our units is $4/3$ of hers. In the second $W/L_\infty$ in our units equals hers. In a third, smaller set the modulus was 40 GPa in the simulations as well; it gives almost the same sequences as the second (Table 3).

The time between full ruptures distinguishes them (Table 2): with her width in metres it agrees with her Fig. S4 at all seven sizes, and in the other two sets it is 16 to 20 percent too short at $W/L_\infty$ of 3.2 and 13. The simplest reading is that her simulations have an antiplane modulus of 30 GPa and that 40 GPa is used only in $L_\infty$. A plane strain modulus $\mu/(1-\nu)$ with $\nu=0.25$ would be 40 GPa. This is our inference and needs to be confirmed. Below, $W/L_\infty$ is as she gives it.

**Table 2.** Aging law, $a/b=0.75$, $b=0.02$: median time between full ruptures in years. Cattania: range of the symbols in her Fig. S4.

| $W/L_\infty$ (hers) | Cattania (2019) | same $W$, 30 GPa | same $W/L_\infty$, 30 GPa | 40 GPa |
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
| same $W$, 30 GPa | 2 | 53 of 57 | 18 of 21 |
| same, $c_s=3000$ m/s | 2 | 54 of 57 | 18 of 21 |
| same, $c_s=1732$ m/s | 2 | 53 of 57 | 17 of 20 |
| same $W/L_\infty$, 30 GPa | 4 | 49 of 55 | 15 of 18 |
| same $W/L_\infty$, 40 GPa | 5 | 48 of 54 | 15 of 18 |

**Kind of sequence.** With her width in metres 86 of the 88 cases are finished; the other two are among the largest. Two have no earthquakes here, both at $W/L_\infty$ below 1. Of the other 84, 80 fall in the same class (Fig. 1a). The four exceptions ($a/b$ of 0.15, 0.3, 0.525 and 0.675) are at the largest size at which she has full ruptures only; ours already have partial ones. The onset is in the same interval in 7 of 11 series and one step earlier in the other four, a step being a factor of about two. With equal $W/L_\infty$ the class is the same in 76 of 82 of these cases.

**Earthquakes per cycle.** Where both studies have partial ruptures, the number of earthquakes per cycle agrees within 25 percent in 35 of 47 cases, with a median ratio of 1.01, and it increases with $W/L_\infty$ in the same way (Fig. 1b). It does not increase smoothly but jumps, mostly from 2 to 3 or 4, and most of the cases that disagree are those where one study has jumped and the other has not (Table 4). Our jump is in her interval at $a/b$ of 0.375, 0.45, 0.6, 0.75 and 0.9, one step earlier at 0.15 and 0.3 (both $b=0.02$), and one step later at 0.225, 0.525, 0.675 and 0.825 (all $b=0.01$).

**Table 4.** Interval of $W/L_\infty$ (hers) in which the number of earthquakes per cycle first exceeds 2.5 in each series.

| $a/b$ | $b$ | Cattania (2019) | this study, same $W$ |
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

**Size of the differences.** Her sizes are about a factor of two apart. With sizes in between, our jump is at $W/L_\infty$ of 58 to 67 for $a/b=0.15$, 63 to 70 for 0.225, 67 to 77 for 0.3, 60 to 70 for 0.525 and 42 to 48 for 0.675. At 0.225 and 0.675 it therefore begins right above the end of her interval, while at 0.15, 0.3 and 0.525 the two are apart by at least 14, 31 and 30 percent. Our onset is at 13 to 15.5 for $a/b=0.15$, at 6.7 to 7.9 for 0.525 and at 5.4 to 6.4 for 0.675, at least 22, 47 and 67 percent below hers.

**Tests of the differences.** We repeated the ten cases that differ, and most of the smaller ones, up to about 3400 cells, with one thing changed at a time (Table 5). For the largest, $a/b=0.825$, $W/L_\infty=47.7$ with about 10000 cells, half cells, damping and a longer creeping part were not tested; the numbers of nine cases below are without it. Not the reason are:

- the definition of an earthquake: her threshold of 0.1 m/s is also ours, and merging events over 0 s to 1 h changes almost no case;
- the numerics: with half the cell size or a ten times smaller time step tolerance all but two of the nine cases stay as they are. At $a/b=0.225$ half the cell size gives her value, so this case is close enough to the jump to depend on the discretisation. Cells twice as large in the creeping part, which she used and we do not, leave all but two of the nine as they are: $a/b=0.3$, $W/L_\infty=12.5$ becomes full ruptures only, as with every other numerical change, and 0.675 at 41.9 has 3 earthquakes per cycle. At 0.825 the smaller tolerance gives 2.12 and the larger cells 2.09, against 2.15. Over all 69 cases compared, 66 are in her class with the larger cells, against 65;
- the compressed interaction matrix, used in the main set above about 2000 cells, while the tests have the dense one. With the dense matrix and nothing else changed, $a/b=0.3$, $W/L_\infty=101$ has 3.94 earthquakes per cycle as before, and 0.675 at 41.9 has 2.44 in place of 2.38. The other seven of the nine cases are dense in both. In all eleven cases of 2000 to 3400 cells the class is the same and the number of earthquakes per cycle differs by at most 0.06;
- the starting state, tested with two others for seven of the nine cases: only $a/b=0.3$, $W/L_\infty=12.5$ changes. It has two earthquakes per cycle for the first 7 cycles and full ruptures afterwards, as hers. At 0.825 one other state was tested and changes nothing;
- small differences in $a$: $a/b$ larger or smaller by 0.015 at the same $W$, tested for 0.525 and 0.675, leaves both onsets. At 0.675, $W/L_\infty=41.9$, the smaller value gives 3 earthquakes per cycle.

**Table 5.** Earthquakes per cycle in the ten cases that differ from Cattania (2019), with one thing changed at a time; --: not tested. Ours: creeping part as she states it. $a-b$: same value in the creeping part of all cases. $2W$: creeping part twice as long. Damping: ten times stronger and weaker. Ours is with the compressed matrix for $a/b=0.3$, $W/L_\infty=101$ and for 0.675 at 41.9, the row of 0.825 throughout, all else with the dense one.

| $a/b$ | $W/L_\infty$ | hers | ours | half | tol. | $a-b$ creeping |  |  | $2W$ | damping |  |
|---|---|---|---|---|---|---|---|---|---|---|---|
|  |  |  |  | cells | $10^{-6}$ | 0.005 | 0.01 | 0.02 |  | $\times10$ | $/10$ |
| onset, $b=0.02$ |  |  |  |  |  |  |  |  |  |  |  |
| 0.15 | 18.9 | 1.00 | 2.07 | 2.00 | 2.07 | 1.00 | 2.00 | 2.00 | 2.00 | 2.00 | 1.93 |
| 0.3 | 12.5 | 1.00 | 1.16 | 1.00 | 1.00 | 1.00 | 1.91 | 2.00 | 1.00 | 1.00 | 2.00 |
| onset, $b=0.01$ |  |  |  |  |  |  |  |  |  |  |  |
| 0.525 | 11.6 | 1.00 | 2.00 | 2.00 | 2.00 | 1.28 | 1.92 | 1.00 | 1.00 | 1.00 | 2.00 |
| 0.675 | 10.7 | 1.00 | 2.00 | 2.00 | 2.00 | 1.92 | 1.00 | 1.00 | 1.54 | 1.00 | 1.69 |
| jump, $b=0.02$ |  |  |  |  |  |  |  |  |  |  |  |
| 0.15 | 76.5 | 1.99 | 3.97 | 4.03 | 3.97 | 2.00 | 3.04 | 4.03 | 4.00 | 4.03 | 3.04 |
| 0.3 | 101 | 1.99 | 3.94 | 4.00 | 3.94 | 2.00 | 3.97 | 4.00 | 4.03 | 4.06 | 4.00 |
| jump, $b=0.01$ |  |  |  |  |  |  |  |  |  |  |  |
| 0.225 | 62.8 | 3.91 | 2.00 | 3.96 | 2.00 | 2.00 | 4.00 | 3.93 | 4.05 | 1.50 | 2.00 |
| 0.525 | 46.1 | 4.04 | 2.00 | 1.97 | 2.00 | 2.00 | 2.03 | 2.00 | 1.97 | 1.00 | 2.00 |
| 0.675 | 41.9 | 4.04 | 2.38 | 2.00 | 1.97 | 2.00 | 2.03 | 2.03 | 2.00 | 1.00 | 3.00 |
| 0.825 | 47.7 | 4.02 | 2.15 | - | 2.12 | 3.87 | 4.48 | 4.00 | - | - | - |

**Damping.** In our equations $b$ acts at given $a/b$ and $W/L_\infty$ only through the radiation damping, whereas her jumps at $b=0.01$ and 0.02 are further apart than ours. She does not state the wave speed. Damping between 10 and 0.1 times ours does not remove the difference: strong damping gives her onsets at $b=0.01$ but leaves only full ruptures at $a/b$ of 0.525 and 0.675 where she has 4 earthquakes per cycle, and weak damping gives her value in none of the nine cases.

**Creeping part.** The friction of the creeping part has the strongest effect. At $b=0.02$ a value of $a-b=0.005$ in all cases, in place of the mirrored one, gives hers in all four cases that differ; at $b=0.01$ a value of 0.02 does so in four of six. At $a/b=0.825$, $W/L_\infty=47.7$, where the mirrored value is only 0.00175, all three values tried (0.005, 0.01 and 0.02) give about her 4 earthquakes per cycle. A creeping part with one value of $a$ (0.025) for all simulations would have $a-b$ of 0.005 and 0.015 for the two $b$. We tested this on further cases, chosen before they were computed. At $b=0.02$ it is further from hers than the mirrored value at $a/b=0.15$, $W/L_\infty=150$ (2.97, hers 3.53, mirrored 3.51) and at $a/b=0.9$, $W/L_\infty=8.13$ (1.20, 1.43, 1.46), and at $a/b=0.6$, $W/L_\infty=133$ (3.00, 3.91, 3.46), equal at $a/b=0.3$, $W/L_\infty=204$, and closer at $a/b=0.15$, $W/L_\infty=297$ (3.96, 4.14, 5.00) and at $a/b=0.9$, $W/L_\infty=16.6$ (2.29, 2.40, 2.00), so these six cases do not favour either. At $b=0.01$ it gives 7.85 at $a/b=0.375$, $W/L_\infty=164$ (hers 4.02, mirrored 4.00), and over all cases of this $b$ the numbers agree no better: 9 of 14 within 25 percent, against 10 of 14. We therefore do not take it as the explanation. It would also contradict her statement that $a-b$ is mirrored in all simulations. The single value 0.005 for both $b$ agrees better with hers than the mirrored one over the cases computed with both (31 against 28 of 36 within 25 percent, 72 of 74 against 69 of 73 in the same class), but at $b=0.01$ it gives hers in only one of the six cases that differ, and most of these cases had been seen before it was considered. A creeping part twice as long, with the mirrored $a-b$, gives hers in three of the nine cases ($a/b=0.225$, $W/L_\infty=62.8$; 0.3 at 12.5; 0.525 at 11.6), but takes away the partial ruptures at $a/b=0.45$, $W/L_\infty=15.6$ and at 0.6, 8.2, where both studies had them. Over all cases computed with both, the agreement is no better: 65 of 69 in the same class against 64 of 68, and 23 of 29 within 25 percent against 24 of 31. Her 4 earthquakes per cycle at $a/b=0.525$, $W/L_\infty=46.1$ and at $a/b=0.675$, $W/L_\infty=41.9$ are not reproduced by any of the changes; the most we find is 2 and 3.

**Another test of the two codes.** In the community benchmark BP2-QD (Erickson et al., 2020), with $a/b=0.67$, both codes give the same alternation of partial and full ruptures and the same number of earthquakes. There the creeping part, the modulus and the wave speed are prescribed. This speaks against a general difference between the codes. It does not test where the number of earthquakes per cycle jumps: its size is about 23 in $W/L_\infty$ of Cattania, and at $a/b=0.675$ both studies have two earthquakes per cycle at 22.

**Summary of the benchmark.** The two codes agree in the kind of sequence, in how the number of earthquakes per cycle grows with $W/L_\infty$, and in the time between full ruptures. The exact size of a transition agrees to within a factor of two but not better for some series, and the reason is not known. Changes of the creeping part that leave the locked part as it is move the transitions by a similar amount.

![bench_cattania.png](../bench_cattania.png)

**Figure 1.** Aging law, quasi-dynamic: simulations of Cattania (2019) and the same cases computed here, with her fault width in metres and with her $W/L_\infty$ in our units. (a) Largest size with full ruptures only to smallest size with partial ruptures; shaded, her estimate. (b) Earthquakes per cycle; line, her eq. 7. Symbols of this study are moved sideways by 4 percent.

Her summary value for the onset, $W/L_\infty=5\pm2$, is the prediction of the energy balance. The onsets of her simulations are larger at small $a/b$, and ours show the same (Fig. 1a).

### 3.2 Wu and Chen (2014)

Wu and Chen (2014) studied a uniform fault in a whole space, loaded by steady slip all around and without a velocity-strengthening part. We approximated it by a fault buried at 50 times its length. Sizes are in units of their $h_c=(2/\pi)\mu d_c/[(b-a)\sigma]$ and $h^*=h_c/(1-a/b)$. Two of their transitions are reproduced within the steps of our grid at $b/a$ of 1.33, 2 and 3: the change from slow to seismic events, and the move of nucleation from the centre to the ends at $W/h^*=5.5$.

The onset of partial ruptures is not. They place it at $W/h^*=33$ and show only full ruptures at $W/h_c=42$ ($b/a=2$, $W/h^*=21$). We find partial ruptures at $W/h_c$ of 31.5, 42 and 63 with cells of $h_c/10$, $h_c/20$ and $h_c/50$ alike. Cell size is therefore not the reason in this range. The buried half-space, the event threshold, the initial state and the length of the runs have not been tested. The difference is open.

### 3.3 Barbot (2019)

The antiplane faults of Barbot (2019) are loaded from both ends, so that half their width corresponds to our $W$. Table 6 gives his results in our units, half width over $L_\infty$, next to our onset at the nearest $a/b$. They agree at $a/b$ of about 0.7 and 0.5; at 0.4 he has partial ruptures at 12.6, slightly below our interval. His parameters were not rerun, and his creeping region differs from ours.

**Table 6.** Sequences of Barbot (2019) in units of half the width over $L_\infty$, and the aging-law onset found here.

| $a/b$ | full ruptures only | partial ruptures | this study ($a/b$: onset) |
|---|---|---|---|
| 0.714 | 4.3 | 7.5 (sporadic) | 0.75: 5.7 to 6.7 |
| 0.7 |  | 10.5 | 0.625: 8 to 9.5 |
| 0.5 | 10.5 |  | 0.5: 11 to 13.5 |
| 0.4 |  | 12.6 | 0.4: 13.5 to 16 |

## 4 Onset of partial ruptures for three evolution laws

![phase_diagram.png](../phase_diagram.png)

**Figure 2.** Sequences against fault size and $a/b$ for the aging law, the slip law, two state variables matched to the slip law (all quasi-dynamic), and the aging law with fully dynamic ruptures. $b=0.02$, creeping part $a-b=0.005$.

**Table 7.** Onset of partial ruptures, $W/L_\infty$, for $b=0.02$ and $a-b=0.005$ in the creeping part. The upper end for the slip law at 0.2 is confirmed with finer cells. Dagger: with the finest cells partial ruptures at 512 only from an alternating starting state.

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

**Aging and slip law.** Fig. 2 and Table 7 show the main result. With the slip law partial ruptures do occur, but on faults 10 to 20 times wider than with the aging law. The smaller fracture energy of the slip law thus outweighs its smaller nucleation zone. Beyond the onset the sequences look alike: mostly one partial rupture per full one up to the largest slip-law faults, and up to three earthquakes per cycle for the aging law at $W/L_\infty=128$. The coefficient of variation of the times between earthquakes reaches about 0.8 for both.

**Which length.** No single length collapses the onset (Fig. 3). For the aging law it varies by a factor of about 5 in $W/L_\infty$, and is nearly constant, 12 to 17, in $W/L_b$ for $a/b\le0.5$. $W/L_{nuc}$ does best, 5.7 to 12.5 for all $a/b$, as expected if the two nucleation regimes of Rubin and Ampuero (2005) apply. For the slip law no length was found that gives one value.

**Two state variables.** Once matched in critical stiffness and fracture energy, the second state variable makes no difference to the onset at the resolution of the grid for $a/b$ of 0.3 to 0.625. At $a/b=0.2$ the slip law has partial ruptures at $W/L_\infty=512$ and the two-state law, from the same start and with the finest cells, does not; from an alternating state it does. A single quasi-static slider behaves differently with the two laws: with one state variable, sustained oscillations exist only at the critical stiffness, while with two they exist over a range below it, with period doubling and irregular motion near its lower end, about 0.85 of the critical value for $\beta_1=1$, $\beta_2=0.84$, $\rho=0.048$ (Gu et al., 1984; Becker, 2000). In chains of sliders with the two-state law Becker (2000) found the pattern of slip to be set by the interaction of the sliders rather than by the friction law, and expected the same for faults. That the second state variable leaves the onset where it is agrees with this, but our $\beta_i$ and $\rho$ differ from those of the slider studies, and we have not computed the slider with ours.

**Dependence on $b$.** For the slip law with $b=0.01$ the onset is at 181 to 256 for $a/b=0.3$ and 128 to 181 for $a/b=0.5$, one step below that for $b=0.02$. With $a-b$ of the creeping part fixed at 0.005, its ratio to $b$ also changes.

**Starting state.** For the slip law at $a/b=0.625$, $W/L_\infty=128$, both regular full ruptures and alternating partial and full ruptures persist, depending on the state the run starts from, for all cell sizes tried. The onset is then a range that begins between 90 and 128. The two-state law does the same at $a/b=0.2$, $W/L_\infty=512$: with 30.8 cells per $\min(L_\infty,L_b)$ the standard start gives 120 full ruptures in a row, while an alternating state persists for the five cycles computed. With 15.4 cells the standard start leads to alternation after 20 full ruptures, so close to the onset the cell size can decide which state is reached. No such range was found at $a/b=0.4$ and 0.5 with the finest cells, nor for the aging law at $a/b=0.5$. Other $a/b$ were not tested.

**Elastodynamics.** With the aging law and fully dynamic ruptures the onset moves to faults 1.4 to 2.4 times wider for $a/b$ up to 0.75; at 0.875 the intervals overlap. Quasi-dynamic models therefore produce partial ruptures too early, but the pattern with $a/b$ is similar. FD runs were not made for the slip law.

![phase_diagram_compare.png](../phase_diagram_compare.png)

**Figure 3.** Onset intervals of all laws against $W/L_\infty$ and $W/L_b$.

### 4.1 Friction of the creeping region

**Table 8.** Onset of partial ruptures, $W/L_\infty$, for three values of $a-b$ in the creeping part. Quasi-dynamic, $b=0.02$.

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

The onset is not a property of the locked part alone (Table 8). A creeping region close to velocity neutral moves the aging-law onset to 2 to 4 times larger faults for most $a/b$. The effect is not monotonic: for the aging law at $a/b\ge0.5$ the onset is lowest for 0.005, and for the slip law at $a/b=0.5$ it is highest there. We have no explanation for this. The contrast between the laws depends on the creeping region as well: at $a/b=0.5$ the slip-law onset is at 3 to 5, 13 to 20 and 8 to 11 times the size of the aging-law onset for the three values.

It means that $W/L_\infty$ and $a/b$ are not sufficient to predict the behaviour of a fault in a model.

## 5 Energy balance

### 5.1 Slip needed for a full rupture

For a stress-free crack from depth $W$ up to depth $EW$ below a free surface, with slip $S$ imposed at and below $W$, the stress intensity at the upper tip is (Cattania, 2019, eq. 12 of the supporting information of)

$$K_L=\frac{\mu S}{\sqrt{\pi W}}\,\frac{\pi}{2\sqrt{E}\,k\,F(k)},\qquad k^2=1-E^2,\qquad(4)$$

where $F$ is the complete elliptic integral of the first kind with modulus $k$. It is smallest at a crack length of $0.66W$, where it is 1.61 times the value for a crack of length $W$ without free surface. With fracture energy $G_c=g\,b\sigma d_c$ and $K_c=(2\mu G_c)^{1/2}$, a rupture can reach the surface if $S$ exceeds

$$\frac{S_c}{d_c}=\phi\left(4\pi g\,\frac{W}{L_b}\right)^{1/2}=0.876\left(2\pi g\,\frac{W}{L_b}\right)^{1/2},\qquad\phi=1/1.61=0.62.\qquad(5)$$

Cattania (2019) gives a smallest ratio of 1.4 at $0.65W$ and $\phi=0.71$. We obtain 1.43 at $0.64W$ if $k$ is used in place of $k^2$ as the parameter of the elliptic integral. The curve in her Fig. S3 is reproduced in this way within 0.02 at eleven crack lengths from $0.1W$ to $0.95W$; for short cracks it lies below the one without free surface, which the correct expression does not. With $\phi=0.62$ her estimate $\alpha=0.45\,(W/L_\infty)^{1/2}$ becomes $0.39\,(W/L_\infty)^{1/2}$, and the predicted onset moves from 5 to 6.5.

### 5.2 Predicted onset

Nucleation needs the slip (Cattania, 2019, eq. 2)

$$\frac{S_n}{d_c}=\pi\left(1-\frac{a}{b}\right)\Lambda\,\frac{L_n}{L_b},\qquad\Lambda=\ln\frac{v_{co}}{v_{pl}},\qquad(6)$$

where $L_n$ is the depth to which creep has entered the locked part when the earthquake starts and $v_{co}=1$ m/s. Setting $S_n=\beta S_c$ gives

$$\frac{W}{L_b}=\frac{1}{2\pi g}\left(\frac{S_n/d_c}{0.876\,\beta}\right)^2 .\qquad(7)$$

The law enters through $g$ and $L_n$. Both were measured: $g$ of the largest run below the onset, and $L_n$ in runs on small faults. In these $L_n$ is nearly the same for both laws, while $g$ is about 365 to 390 for the aging law and 10 to 26 for the slip law. The measured $g$ follow $\ln^2(r)/2$ and $\ln r$, $r=v\theta_i/d_c$, the forms expected for the two laws (Ampuero and Rubin, 2008).

**Table 9.** Onset $W/L_\infty$ predicted from eq. (7) with measured $L_n$ and $g$, and onset in the runs.

| law | $a/b$ | $L_n/L_b$ | $g$ | predicted, $\beta=1$ | runs |
|---|---|---|---|---|---|
| aging | 0.2 | 2.1 | 376 | 13 | 27 to 32 |
| aging | 0.3 | 2.9 | 374 | 15 | 19 to 23 |
| aging | 0.5 | 4.2 | 364 | 8 | 11 to 13.5 |
| aging | 0.625 | 7.2 | 365 | 8 | 8 to 9.5 |
| aging | 0.75 | 16 | 371 | 7 | 5.7 to 6.7 |
| aging | 0.875 | 53 | 390 | 5 | 8 to 9.5 |
| slip | 0.2 | 1.9 | 10 | 408 | 362 to 512 |
| slip | 0.3 | 2.5 | 13 | 321 | 256 to 362 |
| slip | 0.5 | 5.7 | 17 | 322 | 181 to 215 |
| slip | 0.625 | 8.1 | 21 | 173 | 128 to 181 |
| slip | 0.75 | 16 | 24 | 117 | 90 to 128 |
| slip | 0.875 | 48 | 26 | 59 | none to 23 |

Without a fitted constant, eq. (7) gives the onset within a factor of about two for both laws (Table 9), and with it the factor of 10 to 20 between them: it is mainly the ratio of the fracture energies. This was worked out after the runs. The slip law at $a/b=0.875$, with 59 predicted and no run beyond 23, is a test that has not been made.

The agreement must not be read as proof. The equation contains no property of the creeping part, although the onset depends on it. And for the slip law $\beta=1$ contradicts the measured threshold below; with $\beta=1.5$ the predicted sizes are smaller by a factor of 2.25 and mostly too small. The slip at which earthquakes nucleate must then be larger than $S_n$ as well, and the two errors partly cancel.

### 5.3 Test of the threshold for full ruptures

We compare the plate motion $v_{pl}t$ since the last full rupture with $S_c$, for the next earthquake (Table 10). Most earthquakes break the whole fault, so the ones that stop are the real test and are counted separately.

**Table 10.** Threshold of $v_{pl}t/S_c$ that separates ruptures that stop from full ruptures. Cases are medians per run, separately for full and stopping ruptures; the threshold was fitted to the first set of each law only.

| law | runs | threshold | full ruptures right | stopping right |
|---|---|---|---|---|
| aging | $a-b$ 0.005 | 0.97 (fitted) | 167 of 174 together |  |
| aging | $a-b$ 0.015 | 0.97 | 59 of 59 | 53 of 53 |
| aging | $a-b$ 0.0015 | 0.97 | 105 of 105 | 10 of 16 |
| slip | $a-b$ 0.005 | 1.45 to 1.61 (fitted) | 122 of 122 | 8 of 8 |
| slip | $b$ 0.01 | 1.45 | 15 of 15 | 5 of 5 |
| slip | $a-b$ 0.015 | 1.45 | 3 of 3 | 3 of 3 |
| slip | $a-b$ 0.0015 | 1.45 | 5 of 5 | 0 of 3 |
| two-state | $a-b$ 0.005 | 1.89 (fitted) | 90 of 90 | 5 of 5 |

For the aging law the threshold is $S_c$ itself. The slip law needs about 1.5 times $S_c$. Neither value holds for a creeping region close to velocity neutral, where ruptures stop at up to 1.18 $S_c$ (aging) and 1.85 $S_c$ (slip). The slip at the top of the creeping region, afterslip included, is a worse measure: for the aging law its threshold changes from 0.24 to 0.75 $S_c$ with the friction of that region.

As in the theory, this local slip at nucleation hardly depends on $W$ for the aging law up to $a/b=0.625$ (exponent $-0.04$ to 0.06 for $a-b$ of 0.0015 and 0.005; 0.08 to 0.12 for 0.015 up to $a/b=0.5$).

### 5.4 Forces on the rupture tip

In 55 runs near the onset we computed the stress intensity at the tip from its parts: loading from below, stress change within the locked part since the end of the last full rupture, and radiation damping behind the tip. The need is the work of friction and damping close to the tip (within $3L_b$), as a stress intensity.

**Table 11.** Parts of the stress intensity relative to the need, full ruptures, median and quartiles over runs.

| law | runs | loading | stress change and damping behind the tip |
|---|---|---|---|
| aging | 20 | 1.03 (0.97 to 1.08) | 0.02 ($-0.03$ to 0.08) |
| slip | 14 | 1.65 (1.56 to 1.81) | $-0.60$ ($-0.83$ to $-0.52$) |
| two-state | 4 | 1.62 (1.58 to 1.68) | $-0.56$ ($-0.63$ to $-0.53$) |

For the aging law the net stress change over a cycle does not contribute, and loading alone meets the need (Table 11). This is the assumption of Cattania (2019), here tested directly. For the slip laws it fails: damping behind the tip holds the rupture back, the drop in friction does not make up for it, and loading has to supply about 1.6 times the need. This is the likely origin of the factor of 1.5 in the threshold. We measured this drag; we do not have an expression for it. Because it comes from radiation damping, it could be different with full elastodynamics, and the slip-law onsets here may not carry over.

## 6 Conclusions

1. With the aging law our quasi-dynamic sequences reproduce those of Cattania (2019): 80 of 84 finished cases are of the same kind, the other four are at the onset, the number of earthquakes per cycle agrees within 25 percent in 35 of 47 cases, and the cycle times agree. This holds if her $L_\infty$ contains a modulus of 40 GPa and her simulations one of 30 GPa, which we infer from her figures. The onset of Wu and Chen (2014) is not reproduced, and the reason is open.
2. The onset increases with decreasing $a/b$ in units of $L_\infty$. For the aging law $L_{nuc}$ is the better length, but does not collapse it fully.
3. The slip law has partial ruptures only on faults 10 to 20 times wider than the aging law. A second state variable with the same stiffness and fracture energy changes nothing at the resolution of our grid for $a/b$ of 0.3 to 0.625.
4. Full elastodynamics moves the aging-law onset to faults 1.4 to 2.4 times wider for $a/b\le0.75$.
5. The friction of the creeping region moves the aging-law onset by a factor of more than three at some $a/b$. Models should state it.
6. The energy balance with measured fracture energies explains most of the difference between the laws. Its assumption of no net stress change holds for the aging law, not for the slip laws.

**For models of fault networks**, the aging law with quasi-dynamic ruptures is the most complex of the cases tested, i.e. partial ruptures begin on the smallest faults. A single fault stays regular if it is below the aging-law onset for its $a/b$ and its creeping surroundings. This was tested in 2-D antiplane geometry only.

## 7 Open points

- An expression for the drag behind the tip with the slip laws, and with it a threshold without fitting.
- The effect of the creeping region on the onset, and why it is not monotonic. For the slip law it was tested at $a/b=0.5$ only.
- The onset of the slip law with full elastodynamics.
- The cause of the difference from Wu and Chen (2014).
- Dependence on the starting state other than at the $a/b$ given above.
- The reason why the onset and the jump from 2 to more earthquakes per cycle are at a different size in some series than in Cattania (2019), and what she used for the modulus, the shear wave speed and the creeping part in each simulation.
- Two of the largest cases of the benchmark with her width in metres, $a/b=0.75$ at $W/L_\infty=416$ and 0.9 at 66.7 with about 43000 cells, have not been computed.
- Other $\sigma$, $d_c$ and $v_{pl}$ were not varied. In the QD equations $\sigma$ and $\mu/(2c_s)$ enter also through the damping, which does not scale with the lengths used here.

## Data and code

Input generation, scripts and tables are in `strike_slip_networks/antiplane_2d` of `interact`. The values read from Fig. 2a of Cattania (2019) are in `cattania_fig2a.txt`, the comparison in `bench_cattania.txt` and `bench_mu.txt`.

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
