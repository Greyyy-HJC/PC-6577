# PC-6577 · Which side of the current carries the time dependence?

**A test on an actual five-separation lattice ensemble.** At a source–sink separation of 1.58 fm, extend only the $D$ side of the current by 0.485 fm. The spatial-to-scalar ratio rises **24.0% or 29.9%**, depending on which of the two central insertion times is held. Extending only the pion side by the same amount changes the plotted centers by **less than 0.1%**. Reflection averaging hides the direction, leaving a **15.2%** midpoint increase. These numbers measure finite-time effects in the published FNAL/MILC ratios. They give no direct correction for ETMC.

![Spatial-to-scalar ratio across time separations, plotted against the two leg lengths and at reflected midpoints](legs.png)

The first two panels use the same points, each with both legs at least $4a$ long. The curves nearly coincide at fixed $D$ leg. Colors denote $T/a$. The dashed level in the third panel is a comparison of two continuum calculations, shown only to set the scale.

## Data, times and cancellation

Use [FNAL/MILC, Fig. 39, Eqs. (4.4)–(4.12), Tables I and X](https://arxiv.org/pdf/2212.12648v2). This is the physical-pion $48^3\times64$ ensemble with $a\simeq0.17177/1.4168=0.12124$ fm, $D$ at rest and $\boldsymbol n=(1,0,0)$. In lattice units let $t$ run from the pion interpolator to the current, $u$ from the current to the $D$ interpolator, and $N=t+u=T/a$. Here $N\in\{12,13,14,16,17\}$. Although the physical decay runs from $D$ to $\pi$, the paper places the pion interpolator at the earlier Euclidean time.

In the spatial and scalar channels the source and sink are both pseudoscalar. Both ratios divide by the same square root involving the two-point functions and $e^{-E_\pi t-M_D u}$ in lattice units. The quotient therefore obeys

$$
Q(t,u)=\frac{R_\perp(t,N)}{R_0(t,N)}
=\frac{M_D^2-M_\pi^2}{p^i\sqrt{2 M_D}\,(m_h-m_l)}
\frac{\overline C_3^{V^i}(t,N)}{\overline C_3^S(t,N)} .
$$

Here $R_0$ uses the **scalar** density. The temporal current gives $R_\parallel$ and uses a different spin-taste choice. The residual prefactor, blinding and any time-independent relative normalization cancel when comparing $Q$ at two times with fixed momentum. The cancellation is algebraic for the ratios as defined. Graphical central values approximate them. Adjacent-slice averaging inside each barred correlator remains. Appendix A describes such averaging across nearby insertions and separations, so these are comparisons of the *plotted time labels*. They cannot reproduce a single unsmeared three-point function or a refit at one raw separation.

## Two ways to extend a measurement

For a step $k$ compare $G_D=Q(t,u+k)/Q(t,u)$ and $G_\pi=Q(t+k,u)/Q(t,u)$. Both new points occur at the same $N+k$. Their quotient $C=Q(t,u+k)/Q(t+k,u)$ cancels the starting point exactly. The table covers all available even steps from the nearest midpoint. They preserve the parity of each leg and of the separation. Bracketed intervals in this section are rounded outward from the serialized inputs. Central values and contact multipliers are rounded to the nearest displayed digit.

| Start $(t,u)$ | $N\to N+k$ | $G_D$ | $G_\pi$ | $C$ | $C$ at two displayed bars | $h$ to reach $C=1$ |
|---|---|---:|---:|---:|---:|---:|
| (6,6) | 12→14 | 1.1701 | 1.0006 | 1.1694 | [1.151, 1.188] | 20.1 |
| (6,6) | 12→16 | 1.3011 | 0.9997 | 1.3015 | [1.276, 1.328] | 26.7 |
| (6,7) | 13→17 | 1.2405 | 0.9991 | 1.2415 | [1.213, 1.271] | 18.5 |
| (7,6) | 13→17 | 1.2987 | 0.9999 | 1.2987 | [1.272, 1.326] | 25.7 |
| (7,7) | 14→16 | 1.1385 | 0.9996 | 1.1390 | [1.117, 1.161] | 13.7 |

**Check away from averaging boundaries.** Eq. (A3) uses $N$ and $N+1$. Table I lists no successor for 14 or 17, so the averaging convention at those labels cannot be reconstructed from these sources alone. For the even step **12→16** both successors (13 and 17) are listed. The contrast uses $(6,6)$, $(6,10)$ and $(10,6)$, giving **+30.11%** on the $D$ side and **−0.03%** on the pion side. One can also compare 13→16, where both successors are listed but parity changes. The directional quotients then give 1.196 and 1.240.

For example $(6,7)$ under the 13→17 comparison uses $N=13$ at $t=6$ and $N=17$ at $t=6,10$. For $(7,6)$ the corresponding final insertions are $t=7,11$. At two displayed bars $G_D$ lies in [1.213, 1.269] and [1.274, 1.324], respectively, and $G_\pi$ in [0.983, 1.015] and [0.986, 1.014]. The small pion-side central changes are compatible with zero.

**Window check.** Extend all 11 starting pairs with $t,u\ge4$ at $N=12,13$ by $k=4$. Central $G_D$ ranges from 1.155 to 1.479 and $G_\pi$ from 0.9986 to 1.0021. Every $C$ remains above 1.122 at two displayed bars. A shift by an even number of sites preserves staggered oscillation signs, but leaves changing amplitudes from both parities. The pattern localizes dependence on a time coordinate. It does not isolate a particular state or exclude contributions involving both legs.

**What the error bounds mean.** If $C=xy/(vw)>1$ and each center $z$ moves by at most $h e_z$, its minimum on the positive box is $(x-he_x)(y-he_y)/[(v+he_v)(w+he_w)]$. The first positive root at which this equals one gives the last column. The upper endpoint reverses the signs. The code uses the four unique plotted coordinates after cancellation. The box requires no assumption of statistical independence. The multipliers are neither significance levels nor a treatment of systematic errors. The input bars and their correlations with the posterior bands cannot replace configuration-level covariance.

## What a midpoint or a maximum would show

Define $Q_{\rm mid}(N)=\sqrt{Q(a,b)Q(b,a)}$ for $a=\lfloor N/2\rfloor$, $b=N-a$ in this formula alone. Even $N$ repeats exactly one data point. This is a reflection diagnostic on two ratios with identical external interpolators. ETMC uses a different double ratio with forward and reverse three-point functions and elastic denominators. The two constructions cannot be equated.

| $N$ | $T$ (fm) | $Q_{\rm mid}$ | Relative to 13 | Relative to posterior ratio |
|---:|---:|---:|---:|---:|
| 12 | 1.455 | 1.2987 | 0.9563 | 0.6730 |
| 13 | 1.576 | 1.3580 | 1.0000 | 0.7038 |
| 14 | 1.697 | 1.4140 | 1.0412 | 0.7328 |
| 16 | 1.940 | 1.5194 | 1.1189 | 0.7874 |
| 17 | 2.061 | 1.5647 | 1.1522 | 0.8109 |

The 13→17 change spans **+13.27% to +17.20%** at two displayed bars. The final column uses the central fit bands $2.0999/1.0882$ without assigning independent errors to them. At $N=13$ the spatial maximum, the proxy of Eq. (D1), is 1.6661 or 79.3% of its band. The reflected spatial midpoint is only 56.9%. The corresponding scalar percentages are 89.0% and 80.9%. Maxima occur at different insertions, so ratios of maxima cannot serve as the same-time $Q$.

**Scale of the effect.** The nominal momentum is 0.213 GeV. With the [parent analysis](../README.md) masses, $q^2\simeq2.555$ GeV$^2$. At that recoil the reconstructed ETMC/FNAL ratios are 0.764 for the spatial coefficient $S$ and 0.940 for $f_0$. Their quotient is **0.814**. At fixed kinematics $S$ is proportional to $f_\perp$. Thus the observed finite-time suppression of $Q$ can be as large as the continuum difference in this combination. The numerical proximity at $N=17$ is not a fit. The calculated effect varies with the chosen insertion, action, masses, current, kinematics and correlator construction. FNAL/MILC fits multiple separations and states. These plots alone cannot attribute the continuum tension to either calculation.

A direct test on [ETMC's ensemble](../excited_states.md) should retain the two transition directions and the elastic normalizations separately. Hold one leg fixed while stepping the other and compare the spatial-to-scalar ratio before reflection. Testing the same contrast across lattice spacings and momenta would help distinguish excited states from cutoff effects.

## Reproduction

Run `python -B diagnostic.py` and `python -B plot.py` here with the parent dependencies. [ratios.json](ratios.json) stores each central value and graphical half-width. [ratios.csv](ratios.csv) exposes the 72 insertion coordinates across the five series and three channels. [results.json](results.json) includes all eligible steps, including odd ones.

Optional `python -B extract.py` requires PyMuPDF. It reads six SHA-256 checked PDF members of [the versioned arXiv source](https://arxiv.org/src/2212.12648v2), or a local archive given as an argument. Tick positions set the coordinate transforms. The code checks error-bar centers and all 15 maxima against the right-hand panels of Fig. 39. All points and errors at $N=17$ and the fitted bands are checked against the independently laid out momentum panels of Figs. 10 and 42. These are internal transcription checks on repeated data. Extra digits in the files allow numerical replication. See the [research log and search scope](log.md).
