# When does a uniform fault stop breaking as a whole? Partial ruptures on 2-D antiplane faults for the aging, slip and two-state slip laws

Draft for discussion, author list to be added, 26 December 2026

This file is made from report.tex by tex2md.py.

## Abstract

A uniform velocity-weakening fault next to a creeping region breaks in periodic full ruptures if it is small, and in sequences of partial and full ruptures if it is large. Cattania (2019) explained the change for the aging law by an energy balance and found it at a fault width $W$ of about $5\pm2$ nucleation lengths $L_\infty$. We repeat her quasi-dynamic simulations one to one with an independent code, and then map where partial ruptures begin over $a/b$ of 0.1 to 0.875 for the aging law, the slip law, and a slip law with two state variables. With the aging law, full ruptures only or partial and full ruptures occur in the same cases as in hers, except next to the onset, where the two studies differ by at most one step (a factor of two) in fault size; the number of earthquakes per cycle grows in the same way, but exceeds two on larger faults in ours in some of the cases. The slip law needs faults about 10 to 20 times wider than the aging law, $W/L_\infty$ of 90 to 512, and the two-state law, matched to it in critical stiffness and fracture energy, begins in the same intervals for $a/b$ of 0.3 to 0.625. For the aging law with fully dynamic ruptures the onset is at 1.4 to 2.4 times the quasi-dynamic size for $a/b\le0.75$. Neither $a/b$ and the evolution law alone nor a single nucleation length fix the onset: the friction of the creeping region shifts it by a factor of more than three. For the aging law the rupture is driven by loading alone, as Cattania assumes; for the slip laws radiation damping behind the rupture tip takes away part of the driving force, and full ruptures need about 1.5 times the slip of the energy balance. The energy balance with the measured fracture energy of each law gives the right order of the onset for both laws, but not its dependence on $a/b$ for the aging law, nor that on the creeping region.

## 1 Introduction

Models of seismicity on fault networks combine the interaction between faults with whatever complexity each fault produces by itself. The second part has to be known first. For a single, uniform fault it is set by the size of the fault relative to a length that friction and elasticity provide: small faults break as a whole and periodically, large ones produce partial ruptures and clustering (Wu and Chen, 2014; Cattania, 2019; Barbot, 2019).

Cattania (2019) gave a simple explanation. Slip in the creeping region loads the edge of the locked fault. An earthquake nucleates once this slip has reached $S_n$, which depends on the nucleation length but not on $W$. The rupture breaks the whole fault if the slip exceeds $S_{full}$, which grows as $W^{1/2}$. Partial ruptures begin where $S_n=S_{full}$, and the number of earthquakes per cycle, i.e. per full rupture, grows as $\alpha=S_{full}/S_n\propto(W/L_\infty)^{1/2}$. Her simulations use the aging law and quasi-dynamic ruptures. She notes that the slip law has two opposite effects: a smaller nucleation length favours partial ruptures, a smaller fracture energy favours full ones.

This report has three parts. The first documents how our computations compare with published ones for the same problem (section 3). The second maps the onset of partial ruptures for three evolution laws, and for the aging law also with full elastodynamics (section 4). The third asks which parts of the energy balance hold for each law (section 5). The purpose behind it is practical: to know how much of the complexity in models of many faults, for which we use quasi-dynamic ruptures and the aging law, already belongs to the single fault. Results in three dimensions are given by Sun and Becker (2026).

## 2 Model

### 2.1 Geometry, friction and loading

The setup is that of Cattania (2019). A vertical antiplane fault reaches from the free surface to depth $W$ with velocity-weakening friction ($a<b$) and continues to depth $2W$ with velocity strengthening. It is loaded by slip at the plate rate $v_{pl}$ below. The strength is

$$\tau=\sigma\left[f_0+a\ln\frac{v}{v_0}+b\ln\frac{v_0\theta}{d_c}\right],\qquad(1)$$

regularised at low slip rate, with the aging law $\dot\theta=1-v\theta/d_c$ or the slip law $\dot\theta=-(v\theta/d_c)\ln(v\theta/d_c)$. Quasi-dynamic (QD) runs use the radiation damping term $\mu v/(2c_s)$ in place of inertia. Parameters are given in Table 1; Cattania states $\sigma$, $d_c$, $b$ and $v_{pl}$, but not $\mu$ and $c_s$, which are our choice.

**Table 1.** Parameters.

| quantity | value |
|---|---|
| shear modulus $\mu$, shear wave speed $c_s$ | 30 GPa, 3464 m/s |
| normal stress $\sigma$ | 50 MPa |
| $d_c$ | 0.1 mm |
| $b$ | 0.02 (0.01 where stated) |
| $a/b$ of the locked part | 0.1 to 0.9 |
| $a-b$ of the creeping part | 0.005 (other values in sections 3 and 4.1) |
| $v_{pl}=v_0$, $f_0$ | $10^{-9}$ m/s, 0.6 |
| event threshold | 0.1 m/s |

For two state variables with the slip law the state term is the sum of two, with $b_1+b_2=b$ and $d_{c1}/d_{c2}=0.2$. The ratio $b_2/b_1$ and $d_{c1}$ are chosen so that both the critical stiffness and the fracture energy are those of the slip law with one state variable. This is possible only for $a/b$ between about 0.17 and 0.83.

### 2.2 Lengths

We use $L_b=\mu d_c/(b\sigma)$ and the nucleation half-length for the aging law at $a/b$ above about 0.5 (Rubin and Ampuero, 2005),

$$L_\infty=\frac{L_b}{\pi(1-a/b)^2}.\qquad(2)$$

For small $a/b$ the half-length is $1.3774\,L_b$ instead. Their maximum is called $L_{nuc}$. For the slip law these are reference lengths only: its nucleation zone is smaller and shrinks as slip accelerates (Ampuero and Rubin, 2008).

### 2.3 Numerical method and definitions

The runs use `rsf_solve` of the `interact` package, a boundary element code with adaptive Runge-Kutta time steps. For larger faults the interaction matrix is compressed (relative tolerance $10^{-3}$); dense and compressed matrices gave the same sequences where both were tried. In an independent test, the community benchmark BP1-QD, the recurrence time converges to 78.2 years. Fully dynamic (FD) runs compute the same fault with inertia and wave propagation during ruptures.

Cells are at most $\min(L_\infty,L_b)/7.7$ for the aging law, the rule of Cattania, and half of that for the slip law. The slip law needs the finer cells: with the coarser ones partial ruptures appeared one step in size too early at $a/b$ 0.5 and 0.625. The smallest sizes with partial ruptures were then repeated with cells half as large again. This moved two onsets: at $a/b$ 0.75 the partial ruptures of the slip law at $W/L_\infty=90$ were numerical, and at $a/b$ 0.2 those of the two-state law at 512 did not occur from the standard start.

An earthquake is slip above 0.1 m/s; events less than one hour apart are merged. A full rupture is one that slips the surface; between 1 and 10 $d_c$ of surface slip there are no events, so that the limit (5 $d_c$) does not matter. For the FD runs a full rupture is at least $0.9W$ long. The first quarter of each run is left out, and a run covers 30 times a rough estimate of the recurrence time (20 stress drops of $(b-a)\sigma$), or 8 to 12 times for some of the slip-law runs near the onset. The onset is given as an interval: the largest size with full ruptures only and the smallest with partial ones. It is a step of the grid, not an error bar.

## 3 Comparison with published simulations

### 3.1 Cattania (2019)

Fig. 2a of Cattania (2019) shows the number of earthquakes per cycle for all her simulations. We read $a/b$, $b$, $W/L_\infty$ and the number of earthquakes per cycle of the 88 seismic ones from the published figure and ran the same cases. The axis was set by the three sizes given in her text (3.2, 13 and 415), which are reproduced within 0.6 percent; the colour scale ends at 10.

One property of her setup is not clear to us. She gives $a-b=\pm0.005$ in the two parts for $a/b=0.75$, $b=0.02$. For other $a/b$ the creeping part may have had the same 0.005 or the value $b-a$ of the locked part. We ran both.

**Kind of sequence.** With 0.005 in the creeping part 86 of the 88 cases are finished; two of the largest ($a/b=0.75$ at 416, 0.9 at 67) are still computing. Five have no earthquakes here, all at $W/L_\infty$ below 1.2. Of the other 81, 75 fall in the same class, full ruptures only or partial and full (Fig. 1a). With the value $b-a$ of the locked part it is 75 of 81 (85 finished). All exceptions are next to the onset: the two onset intervals coincide or are neighbours, and neither study is consistently the earlier one.

**Earthquakes per cycle.** Where both studies have partial ruptures, the number of earthquakes per cycle agrees within 25 percent in 30 of 43 cases (30 of 43 with $b-a$), median ratio 0.92 (0.99), and increases with $W/L_\infty$ in the same way (Fig. 1b). Most of the others are cases where she has about 4 and we have 2 or 3. In four of them, with $b=0.01$, we looked for the reason (Table 2). Our sequences also change from 2 to 3 or 4 earthquakes per cycle, but on larger faults.

**Table 2.** Interval of $W/L_\infty$ in which the number of earthquakes per cycle first exceeds 2, $b=0.01$, and the number it changes to.

| $a/b$ | Cattania (2019) | $a-b=0.05$ in the creeping part | $a-b=0.005$ |
|---|---|---|---|
| 0.225 | 31 to 63 (4) | 31 to 63 (4) | 90 to 105 (3) |
| 0.375 | 41 to 81 (4) | 41 to 81 (4) | 81 to 95 (4) |
| 0.525 | 24 to 46 (4) | 55 to 65 (4) | 78 to 92 (3) |
| 0.675 | 22 to 42 (4) | 50 to 60 (4) | 60 to 70 (4) |

At her sizes the number stays at 2 with two other starting states, with cells half and twice as large, with a tolerance of the time steps ten times smaller and larger, with a creeping part twice as long, with $b=0.02$ in both parts, and with $b$ of 0.002 or 0.02 in the creeping part only. It does depend on $a-b$ of the creeping part: with 0.03 to 0.15 it becomes 4 at $a/b$ of 0.225 and 0.375, but not at 0.525 and 0.675. Such a value does not improve the comparison as a whole. Of the 50 cases finished in all three sets, 43 are in her class with 0.05, 45 with 0.005 and 44 with $b-a$, and with 0.05 the case $a/b=0.75$, $W/L_\infty=13$ has full ruptures only, where she finds two earthquakes per cycle with 0.005. The difference is therefore not explained. The friction of the creeping part in her runs with $b=0.01$ would be the first thing to compare. Her time stepping, and other values of $\mu$ and $c_s$, were not tested.

![bench_cattania.png](../bench_cattania.png)

**Figure 1.** Aging law, quasi-dynamic: simulations of Cattania (2019) and the same cases computed here, with two readings of the friction of the creeping part. (a) Largest size with full ruptures only to smallest size with partial ruptures; shaded, her estimate. (b) Earthquakes per cycle; line, her eq. 7. Symbols of this study are moved sideways by 4 percent.

Her summary value for the onset, $W/L_\infty=5\pm2$, is the prediction of the energy balance. The onsets of her simulations are larger at small $a/b$, and ours show the same: the onset increases from about 6 at $a/b=0.75$ to more than 30 at 0.1.

### 3.2 Wu and Chen (2014)

Wu and Chen (2014) studied a uniform fault in a whole space, loaded by steady slip all around and without a velocity-strengthening part. We approximated it by a fault buried at 50 times its length. Sizes are in units of their $h_c=(2/\pi)\mu d_c/[(b-a)\sigma]$ and $h^*=h_c/(1-a/b)$. Two of their transitions are reproduced within the steps of our grid at $b/a$ of 1.33, 2 and 3: the change from slow to seismic events, and the move of nucleation from the centre to the ends at $W/h^*=5.5$.

The onset of partial ruptures is not. They place it at $W/h^*=33$ and show only full ruptures at $W/h_c=42$ ($b/a=2$, $W/h^*=21$). We find partial ruptures at $W/h_c$ of 31.5, 42 and 63 with cells of $h_c/10$, $h_c/20$ and $h_c/50$ alike. Cell size is therefore not the reason in this range. The buried half-space, the event threshold, the initial state and the length of the runs have not been tested. The difference is open.

### 3.3 Barbot (2019)

The antiplane faults of Barbot (2019) are loaded from both ends, so that half their width corresponds to our $W$. Table 3 gives his results in our units, half width over $L_\infty$, next to our onset at the nearest $a/b$. They agree at $a/b$ of about 0.7 and 0.5; at 0.4 he has partial ruptures at 12.6, slightly below our interval. His parameters were not rerun, and his creeping region differs from ours.

**Table 3.** Sequences of Barbot (2019) in units of half the width over $L_\infty$, and the aging-law onset found here.

| $a/b$ | full ruptures only | partial ruptures | this study ($a/b$: onset) |
|---|---|---|---|
| 0.714 | 4.3 | 7.5 (sporadic) | 0.75: 5.7 to 6.7 |
| 0.7 |  | 10.5 | 0.625: 8 to 9.5 |
| 0.5 | 10.5 |  | 0.5: 11 to 13.5 |
| 0.4 |  | 12.6 | 0.4: 13.5 to 16 |

## 4 Onset of partial ruptures for three evolution laws

![phase_diagram.png](../phase_diagram.png)

**Figure 2.** Sequences against fault size and $a/b$ for the aging law, the slip law, two state variables matched to the slip law (all quasi-dynamic), and the aging law with fully dynamic ruptures. $b=0.02$, creeping part $a-b=0.005$.

**Table 4.** Onset of partial ruptures, $W/L_\infty$, for $b=0.02$ and $a-b=0.005$ in the creeping part. Asterisk: the upper end comes from a run that has not finished but already has partial ruptures. Dagger: with the finest cells partial ruptures at 512 only from an alternating starting state.

| $a/b$ | aging QD | slip QD | two-state QD | aging FD |
|---|---|---|---|---|
| 0.1 | 32 to 38 | none to 724 | no match | 45 to 64 |
| 0.2 | 27 to 32 | 362 to 512 | none to 512$^\dagger$ | 64 to 80* |
| 0.3 | 19 to 23 | 256 to 362 | 256 to 362 | 38 to 45 |
| 0.4 | 13.5 to 16 | 181 to 256 | 181 to 256 | 32 to 38 |
| 0.5 | 11 to 13.5 | 181 to 215 | 181 to 256 | 23 to 27 |
| 0.625 | 8 to 9.5 | 128 to 181 | 128 to 181 | 13.5 to 16 |
| 0.75 | 5.7 to 6.7 | 90 to 128 | none to 90 | 9.5 to 11 |
| 0.875 | 8 to 9.5 | none to 23 | no match | 8 to 11 |

**Aging and slip law.** Fig. 2 and Table 4 show the main result. With the slip law partial ruptures do occur, but on faults 10 to 20 times wider than with the aging law. The smaller fracture energy of the slip law thus outweighs its smaller nucleation zone. Beyond the onset the sequences look alike: mostly one partial rupture per full one up to the largest slip-law faults, and up to three earthquakes per cycle for the aging law at $W/L_\infty=128$. The coefficient of variation of the times between earthquakes reaches about 0.8 for both.

**Which length.** No single length collapses the onset (Fig. 3). For the aging law it varies by a factor of about 5 in $W/L_\infty$, and is nearly constant, 12 to 17, in $W/L_b$ for $a/b\le0.5$. $W/L_{nuc}$ does best, 5.7 to 12.5 for all $a/b$, as expected if the two nucleation regimes of Rubin and Ampuero (2005) apply. For the slip law no length was found that gives one value.

**Two state variables.** Once matched in critical stiffness and fracture energy, the second state variable makes no difference to the onset at the resolution of the grid for $a/b$ of 0.3 to 0.625. At $a/b=0.2$ the slip law has partial ruptures at $W/L_\infty=512$ and the two-state law, from the same start and with the finest cells, does not; from an alternating state it does.

**Dependence on $b$.** For the slip law with $b=0.01$ the onset is at 181 to 256 for $a/b=0.3$ and 128 to 181 for $a/b=0.5$, one step below that for $b=0.02$. With $a-b$ of the creeping part fixed at 0.005, its ratio to $b$ also changes.

**Starting state.** For the slip law at $a/b=0.625$, $W/L_\infty=128$, both regular full ruptures and alternating partial and full ruptures persist, depending on the state the run starts from, for all cell sizes tried. The onset is then a range that begins between 90 and 128. The two-state law does the same at $a/b=0.2$, $W/L_\infty=512$: with 30.8 cells per $\min(L_\infty,L_b)$ the standard start gives 120 full ruptures in a row, while an alternating state persists for the five cycles computed. With 15.4 cells the standard start leads to alternation after 20 full ruptures, so close to the onset the cell size can decide which state is reached. No such range was found at $a/b=0.4$ and 0.5 with the finest cells, nor for the aging law at $a/b=0.5$. Other $a/b$ were not tested.

**Elastodynamics.** With the aging law and fully dynamic ruptures the onset moves to faults 1.4 to 2.4 times wider for $a/b$ up to 0.75; at 0.875 the intervals overlap. Quasi-dynamic models therefore produce partial ruptures too early, but the pattern with $a/b$ is similar. FD runs were not made for the slip law.

![phase_diagram_compare.png](../phase_diagram_compare.png)

**Figure 3.** Onset intervals of all laws against $W/L_\infty$ and $W/L_b$.

### 4.1 Friction of the creeping region

**Table 5.** Onset of partial ruptures, $W/L_\infty$, for three values of $a-b$ in the creeping part. Quasi-dynamic, $b=0.02$.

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

The onset is not a property of the locked part alone (Table 5). A creeping region close to velocity neutral moves the aging-law onset to 2 to 4 times larger faults for most $a/b$. The effect is not monotonic: for the aging law at $a/b\ge0.5$ the onset is lowest for 0.005, and for the slip law at $a/b=0.5$ it is highest there. We have no explanation for this. The contrast between the laws depends on the creeping region as well: at $a/b=0.5$ the slip-law onset is at 3 to 5, 13 to 20 and 8 to 11 times the size of the aging-law onset for the three values.

This matters for the comparison in section 3, and it means that $W/L_\infty$ and $a/b$ are not sufficient to predict the behaviour of a fault in a model.

## 5 Energy balance

### 5.1 Slip needed for a full rupture

For a stress-free crack from depth $W$ up to depth $EW$ below a free surface, with slip $S$ imposed at and below $W$, the stress intensity at the upper tip is (Cattania, 2019, eq. 12 of the supporting information of)

$$K_L=\frac{\mu S}{\sqrt{\pi W}}\,\frac{\pi}{2\sqrt{E}\,k\,F(k)},\qquad k^2=1-E^2,\qquad(3)$$

where $F$ is the complete elliptic integral of the first kind with modulus $k$. It is smallest at a crack length of $0.66W$, where it is 1.61 times the value for a crack of length $W$ without free surface. With fracture energy $G_c=g\,b\sigma d_c$ and $K_c=(2\mu G_c)^{1/2}$, a rupture can reach the surface if $S$ exceeds

$$\frac{S_c}{d_c}=\phi\left(4\pi g\,\frac{W}{L_b}\right)^{1/2}=0.876\left(2\pi g\,\frac{W}{L_b}\right)^{1/2},\qquad\phi=1/1.61=0.62.\qquad(4)$$

Cattania (2019) gives a smallest ratio of 1.4 at $0.65W$ and $\phi=0.71$. We obtain 1.43 at $0.64W$ if $k$ is used in place of $k^2$ as the parameter of the elliptic integral, which may be the reason for the difference. With $\phi=0.62$ her estimate $\alpha=0.45\,(W/L_\infty)^{1/2}$ becomes $0.39\,(W/L_\infty)^{1/2}$, and the predicted onset moves from 5 to 6.5.

### 5.2 Predicted onset

Nucleation needs the slip (Cattania, 2019, eq. 2)

$$\frac{S_n}{d_c}=\pi\left(1-\frac{a}{b}\right)\Lambda\,\frac{L_n}{L_b},\qquad\Lambda=\ln\frac{v_{co}}{v_{pl}},\qquad(5)$$

where $L_n$ is the depth to which creep has entered the locked part when the earthquake starts and $v_{co}=1$ m/s. Setting $S_n=\beta S_c$ gives

$$\frac{W}{L_b}=\frac{1}{2\pi g}\left(\frac{S_n/d_c}{0.876\,\beta}\right)^2 .\qquad(6)$$

The law enters through $g$ and $L_n$. Both were measured: $g$ of the largest run below the onset, and $L_n$ in runs on small faults. In these $L_n$ is nearly the same for both laws, while $g$ is about 365 to 390 for the aging law and 10 to 26 for the slip law. The measured $g$ follow $\ln^2(r)/2$ and $\ln r$, $r=v\theta_i/d_c$, the forms expected for the two laws (Ampuero and Rubin, 2008).

**Table 6.** Onset $W/L_\infty$ predicted from eq. (6) with measured $L_n$ and $g$, and onset in the runs.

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

Without a fitted constant, eq. (6) gives the onset within a factor of about two for both laws (Table 6), and with it the factor of 10 to 20 between them: it is mainly the ratio of the fracture energies. This was worked out after the runs. The slip law at $a/b=0.875$, with 59 predicted and no run beyond 23, is a test that has not been made.

The agreement must not be read as proof. The equation contains no property of the creeping part, although the onset depends on it. And for the slip law $\beta=1$ contradicts the measured threshold below; with $\beta=1.5$ the predicted sizes are smaller by a factor of 2.25 and mostly too small. The slip at which earthquakes nucleate must then be larger than $S_n$ as well, and the two errors partly cancel.

### 5.3 Test of the threshold for full ruptures

We compare the plate motion $v_{pl}t$ since the last full rupture with $S_c$, for the next earthquake (Table 7). Most earthquakes break the whole fault, so the ones that stop are the real test and are counted separately.

**Table 7.** Threshold of $v_{pl}t/S_c$ that separates ruptures that stop from full ruptures. Cases are medians per run, separately for full and stopping ruptures; the threshold was fitted to the first set of each law only.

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

**Table 8.** Parts of the stress intensity relative to the need, full ruptures, median and quartiles over runs.

| law | runs | loading | stress change and damping behind the tip |
|---|---|---|---|
| aging | 20 | 1.03 (0.97 to 1.08) | 0.02 ($-0.03$ to 0.08) |
| slip | 14 | 1.65 (1.56 to 1.81) | $-0.60$ ($-0.83$ to $-0.52$) |
| two-state | 4 | 1.62 (1.58 to 1.68) | $-0.56$ ($-0.63$ to $-0.53$) |

For the aging law the net stress change over a cycle does not contribute, and loading alone meets the need (Table 8). This is the assumption of Cattania (2019), here tested directly. For the slip laws it fails: damping behind the tip holds the rupture back, the drop in friction does not make up for it, and loading has to supply about 1.6 times the need. This is the likely origin of the factor of 1.5 in the threshold. We measured this drag; we do not have an expression for it. Because it comes from radiation damping, it could be different with full elastodynamics, and the slip-law onsets here may not carry over.

## 6 Conclusions

1. With the aging law our quasi-dynamic sequences have partial ruptures in the same cases as those of Cattania (2019), except within one step in size of the onset. The number of earthquakes per cycle agrees within 25 percent in about two thirds of the cases with partial ruptures; in most of the others ours is lower, and the reason is open. The onset of Wu and Chen (2014) is not reproduced, and the reason is open.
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
- The cause of the difference from Cattania (2019) in the number of earthquakes per cycle at $b=0.01$.
- The largest cases of the benchmark, and the fully dynamic run marked in Table 4, are still computing, as is the finer-cell run of the slip law at $a/b=0.2$ (two thirds done, alternating partial and full ruptures).
- Other $\sigma$, $d_c$ and $v_{pl}$ were not varied. In the QD equations $\sigma$ and $\mu/(2c_s)$ enter also through the damping, which does not scale with the lengths used here.

## Data and code

Input generation, scripts and tables are in `strike_slip_networks/antiplane_2d` of `interact`. The values read from Fig. 2a of Cattania (2019) are in `cattania_fig2a.txt`, the comparison in `bench_cattania.txt`.

## References

Ampuero, J.-P., Rubin, A. M. (2008), Earthquake nucleation on rate and state faults - Aging and slip laws, *J. Geophys. Res.*, 113, B01302, doi:10.1029/2007JB005082.

Barbot, S. (2019), Slow-slip, slow earthquakes, period-two cycles, full and partial ruptures, and deterministic chaos in a single asperity fault, *Tectonophysics*, 768, 228171, doi:10.1016/j.tecto.2019.228171.

Cattania, C. (2019), Complex earthquake sequences on simple faults, *Geophys. Res. Lett.*, 46, 10384-10393, doi:10.1029/2019GL083628.

Cattania, C., Segall, P. (2019), Crack models of repeating earthquakes predict observed moment-recurrence scaling, *J. Geophys. Res. Solid Earth*, 124, 476-503, doi:10.1029/2018JB016056.

Hawthorne, J. C., Rubin, A. M. (2013), Laterally propagating slow slip events in a rate and state friction model with a velocity-weakening to velocity-strengthening transition, *J. Geophys. Res. Solid Earth*, 118, 3785-3808, doi:10.1002/jgrb.50261.

Rubin, A. M., Ampuero, J.-P. (2005), Earthquake nucleation on (aging) rate and state faults, *J. Geophys. Res.*, 110, B11312, doi:10.1029/2005JB003686.

Sun, H., Becker, T. W. (2026), Single fault earthquake cycle complexity, *Geophys. J. Int.*, 247, 1-23, doi:10.1093/gji/ggag316.

Wu, Y., Chen, X. (2014), The scale-dependent slip pattern for a uniform fault model obeying the rate- and state-dependent friction law, *J. Geophys. Res. Solid Earth*, 119, 4890-4906, doi:10.1002/2013JB010779.
