# Testing a finite-time explanation of the $D\to\pi$ discrepancy

**The two published ensembles answer different questions.** On the FNAL/MILC ensemble a large change in the spatial-to-scalar quotient tracks the Euclidean time between the current and the $D$ interpolator. On ETMC D20.48 the scalar, temporal and spatial time series taken together still admit quite different ground amplitudes, even with a Ward constraint. A second separation would directly test the alternatives. Different actions, interpolators, momenta and pion masses preclude copying a correction between these ensembles.

## 1. Which leg carries the time dependence?

The [multiple-separation extraction](../multit/README.md) uses [FNAL/MILC Fig. 39, Eqs. (4.4)–(4.15) and Appendix A](https://arxiv.org/pdf/2212.12648v2). Let $t$ denote the pion time and $u=T/a-t$ the $D$ time in lattice units. Define $Q=R_\perp/R_0$ in the plotted units. $R_0$ uses the **scalar density**. $R_\parallel$ uses the temporal current. Only the former shares the full two-point denominator with $R_\perp$.

![The same observations against pion and D propagation times](../multit/legs.png)

The clearest comparison starts at $(t,u)=(6,6)$. Moving to $(6,10)$ increases $Q$ by **30.11%**, while moving to $(10,6)$ changes it by **−0.03%**. These central values extend one propagation time by about 0.485 fm. The two final ratios have the same source–sink separation. Varying each plotted input separately by twice its displayed error gives endpoints of approximately 1.276298926 and 1.327220637 for the ratio of the final values. Rounding outward gives $[1.276,1.328]$. All legs stay even, and separations 12 and 16 both have the adjacent successors used for averaging. These are averaged correlators. Adjacent times and separations are correlated.

### A simultaneous check with no functional fit

For each plotted spatial and scalar pair $(v\pm e,s\pm f)$, the attainable quotient interval when expanding all error bars by a factor $h$ is

$$
I(h)=\left[\frac{v-he}{s+hf},\frac{v+he}{s-hf}\right]
$$

as long as the inputs stay positive. A curve depending on $u$ alone can match every plotted point within these boxes exactly when the intervals intersect separately for each $u$. Reverse the grouping to test a dependence on $t$ alone. Each group gets one unconstrained value. No smoothness, monotonicity, single exponential or posterior normalization is imposed. [leg_test.py](leg_test.py) computes the first common intersection. [validate.py](validate.py) solves all pairwise contact quadratics independently.

| Minimum $t,u$ | Separations | Points | Required $h$ for $Q(u)$ | Required $h$ for $Q(t)$ |
|---:|---|---:|---:|---:|
| 4 | 12, 13, 14, 16, 17 | 37 | 0.731 | 51.38 |
| 5 | all five | 27 | 0.598 | 39.21 |
| 6 | all five | 17 | 0.364 | 28.36 |
| 7 | all five | 8 | 0.225 | 17.20 |
| 4 | 12, 16 only | 14 | 0.104 | 50.67 |

The tabulated multipliers are rounded to the nearest displayed digit. They measure feasibility in marginal error boxes and have no Gaussian significance interpretation. Adding 0.0005 in plotted units to each interval half-width changes the first row to 0.317 and 51.13. [legs.json](legs.json) gives the binding pairs and an explicit common value in every group. A small multiplier permits a residual pion-time effect. In particular, time dependence common to numerator and denominator could cancel in $Q$.

### Why extrapolating the quotient itself can fail

Suppose $Q$ depends only on $u$, approaches the plotted band ratio $L$, and its deficit has the special form $L-Q(u)=\int e^{-\lambda u}d\nu(\lambda)$ with $d\nu\ge0$. For the even labels $(8,4),(4,8),(4,12)$ write $A,B,C$ for the quotients in that order. By Cauchy–Schwarz the deficits must be log convex, so

$$
(L-B)^2\le (L-A)(L-C).
$$

At two displayed errors the most accommodating choices are the lower endpoints for $A,C$ and upper endpoint for $B$. Their approximate values in time order are 1.021805, 1.533160 and 1.784191. Since $A<B<C$ and $2B>A+C$, the condition requires

$$
L\ge B+\frac{(B-A)(C-B)}{2B-A-C}\simeq 2.026261.
$$

The independently expanded plotted posterior bands give $L\le2.001828$. First contact for this necessary condition occurs at $h=2.2041$. An additional absolute margin of 0.0005 per plotted input leaves a shortfall of 0.01143. About 0.000956 would close it. The posterior and points need not be independent for the interval argument.

This excludes that **specific positive-mixture model of the quotient** inside the stated boxes. Ratios of correlators have no such general positivity property. For example, a common exponential in the numerator and denominator gives the explicit curve

$$
Q(u)=\frac{1.92963367+1.89156981\,e^{-0.34003364u}}
{1+5.22277061\,e^{-0.34003364u}}.
$$

Using the unrounded band ratio in [quotient.json](quotient.json), it passes through all 37 quotient boxes with $h<1.496$. The signed displacement for each pair is $(v-Qs)/(e+Q f)$. This existence example describes quotients alone. It supplies neither a simultaneous spectral fit to both original correlators nor a measured excitation energy. Oscillating states and the adjacent-time average also matter. The physical lesson is to preserve the numerator and denominator in a spectral analysis.

## 2. Does adding the other ETMC currents remove the ambiguity?

![Joint examples in three current channels](currents.png)

We use [ETMC Fig. 1, Tables 1–3, Eqs. (15)–(25), (35) and (42)–(45)](https://arxiv.org/pdf/1706.03017v4), including the [vector-path extraction](../plateau.csv). [Salerno's thesis, Chapter 3](https://arcadia.sba.uniroma3.it/handle/2307/40932?locale=en) describes the same time window. The two halves of Fig. 1 are reflected copies. There are seven distinct offsets $k=|t/a-13|$ in each of three panels. Only the central three offsets were used for the published plateau.

Work in lattice units. With the positive $D$ twist take $U=-V_{\rm sp}>0$, $V=V_0$ and $S$ the bare scalar matrix element. Here $S$ always means the scalar density, distinct from the spatial contribution in the parent continuum decomposition. Define

$$
\mu=0.17-0.002,\quad q_i=\frac{4\pi(0.212)}{48},\quad r=3q_i,\quad
q=a(E_D-E_\pi),\quad h_4=q^4+3q_i^4 .
$$

Using $a=0.0619$ fm, $M_D\simeq1.933$ GeV and $M_\pi\simeq0.254$ GeV in continuum dispersion gives $q=0.51522$ and $h_4=0.07049$. The figure caption gives nominal masses. Table 1 warns that its charm masses were interpolated. The exact energy at the plotted bare mass is needed for a precision Ward test.

### Assumptions and construction

For a single excitation on one leg, strip the ground propagation and suppose that the two reflected amplitudes for current $j$ at the displayed separation are $G_j-A_j e^{\pm dk}$, with $d=\Delta a/(\hbar c)$, $A_j\ge0$ and both amplitudes positive. Use time-independent denominators in the normalization of the plotted matrix elements. The product is symmetric in which leg was excited. Its exact positive square root in this model is

$$
Y_j(k)=\sqrt{(G_j-A_j)^2-2 G_j A_j[\cosh(dk)-1]} .
$$

This is distinct from truncating the time dependence to a cosh after taking the square root. The underlying ETMC ratios include elastic three-point denominators in the vector channels, two-point denominators in the scalar channel, and momentum improvement. The example assumes that parity-related matrix elements agree after taking their prescribed signs and that the remaining denominator factors allow a common Ward normalization. It cannot reconstruct unknown individual correlators from their products.

Impose the two relations

$$
\mu G_S=q G_V+r G_U+Hh_4,\qquad
\mu A_S=(q+\eta d)A_V+r A_U .
$$

The first permits ground-state Ward violation of the form used in ETMC. The second sets the additional transition Ward residual to zero. $\eta=+1$ excites the $D$ and $\eta=-1$ excites the pion. The opposite signs follow from the energy difference in the divergence. $H$ is a **sensitivity parameter**, with no independent D20.48 determination here. We use the same $H$ for both hypotheses within each row pair.

Let $P=0.0411741$ denote the displayed spatial plateau magnitude. Compare $G_U/P=1.100$ with 1.491385. The latter is a scale taken from the [opposite-momentum form-factor difference](../excited_states.md) at the nominal momentum transfer, not a physical prediction on this ensemble. At $H=-0.20$ the following two $D$-leg examples describe all 21 displayed marginal values.

| $G_U/P$ | $\Delta$ (GeV) | $(G_S,G_V,G_U)$ | $(A_S,A_V,A_U)$ | Maximum residual in bars |
|---:|---:|---|---|---:|
| 1.100 | 0.8685 | (2.08210, 0.69165, 0.04529) | (0.06404, 0.01272, 0.00446) | 0.567 |
| 1.491 | 0.4193 | (2.23940, 0.73773, 0.06141) | (0.23664, 0.05642, 0.01962) | 0.409 |

At $T/a=34$, holding the matrix elements and overlaps fixed, multiply each $A_j$ by $e^{-4d}$. The spatial midpoint increases by 7.26% or 19.22%. The spatial-to-scalar midpoint quotient increases by 5.04% or 13.72%. These are predictions conditional on the examples. [ward.json](ward.json) also gives examples at $H=-0.15$ and **pion** excitations at $H=-0.45$ that satisfy the same one-bar checks. The minimization just finds explicit parameter values. The absence of the time covariance prevents a statistical goodness-of-fit conclusion.

### A one-sided constraint on a pion-only interpretation

There is an independent necessary inequality that avoids fitting an energy gap. Write the positive forward and reverse amplitudes at any offset as $S_\pm,V_\pm,U_\pm$ and the geometric means as $Y_j$. Assume suppressive pion-only terms with nonnegative temporal weights and no additional transition residual of the unfavorable sign. More precisely, require

$$
\mu S_\pm\ge Z_\pm+R,\qquad Z_\pm=q V_\pm+rU_\pm,\quad R=Hh_4.
$$

Indeed, each pion excitation with the transition identity above contributes $+d A_V e^{\pm dk}$ to the difference on the two sides. Also require the arithmetic means of $V_\pm,U_\pm$ to be bounded above by their corresponding midpoints, as for any sum of suppressive exponentials.

Let $l_{j,k},u_{j,k}$ be bounds on $Y_j(k)$ and put $x=\mu u_{S,k}$, $z=q l_{V,k}+r l_{U,k}$. The half-difference $D=(Z_+-Z_-)/2$ obeys

$$
|D|\le D_{\max}=q\sqrt{u_{V,0}^2-l_{V,k}^2}+r\sqrt{u_{U,0}^2-l_{U,k}^2}
$$

for $k>0$, and $D=0$ at zero. This follows by subtracting the squared geometric mean from the squared arithmetic mean. Cauchy–Schwarz gives $\sqrt{Z_+Z_-}\ge z$, hence $\bar Z\ge\sqrt{z^2+D^2}$. If $R>\sqrt{x^2+D^2}-\sqrt{z^2+D^2}$, both $Z_\pm+R$ are positive and multiplying the Ward inequalities gives $\mu^2 S_+S_->x^2$, a contradiction. The bound is maximized at either zero or $D_{\max}$. Take the smaller cap across offsets.

At nominal kinematics and one displayed error, the active offset $k=6$ gives a cap of approximately $-0.190893681$. Rounding the upper bound toward positive infinity gives **$H\le -0.1908$**. With the same outward rounding, two errors give $H\le -0.0709$. At one error, allowing a 0.5% unknown multiplicative conversion per displayed magnitude gives $H\le -0.1452$, while reducing $q$ alone by 0.010 gives $H\le -0.1132$. Thus a hypothetical $H=-0.15$ fails the nominal one-error pion-only condition, yet is not robustly excluded once these uncertainties enter. This explains why a Ward test needs the actual energies, current normalizations, elastic denominators and transition systematics. No physical direction is ruled out for ETMC by the figures alone.

## 3. How to discriminate the examples

The [separation bound](separation.md) extends the two numerical predictions to families of spectra and quantifies where the separation fails. The [unequal-component momentum test](../hypercubic/README.md) separately measures the direct cubic spatial artifact at the same momentum transfer. The two diagnostics test different effects.

### Reproduction

Run `python leg_test.py`, `python ward.py`, `python separation.py`, `python validate.py` and `python plot.py` in this directory after the parent analysis. The [work log](log.md) and saved JSON/CSV files record the numerical checks. The calculations use ordinary floating-point arithmetic. Rounded summaries refer to the unrounded machine-readable results.
