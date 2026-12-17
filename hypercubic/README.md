# A same-recoil test for cubic terms in the spatial current

[ETMC, arXiv:1706.03017v4](https://arxiv.org/pdf/1706.03017v4) used momenta with equal spatial components. At opposite momenta this makes the continuum-like and hypercubic contributions to the spatial current indistinguishable at a single kinematic point. **One additional pair of opposite momenta in a 3∶1∶1 direction separates them within ETMC's order-$a^2$ basis.** For the larger [D20.48 benchmark](../excited_states.md), a direct hypercubic correction would require a component splitting equal to 107% of the diagonal current ratio. This prediction tests Eq. (35) at leading order. Higher-order, finite-volume or other orientation-dependent terms can change it. No such component-resolved measurement is supplied in the paper's [source bundle](https://arxiv.org/src/1706.03017v4).

![Paired ETMC points and hypothetical unequal-component signal](directions.png)

## A projection at precisely the same momentum transfer

Write $s=q^2$, $q=p_D-p_\pi$, $P=p_D+p_\pi$ and $f_-=(M_D^2-M_\pi^2)(f_0-f_+)/s$. For a fixed opposite-momentum pair, $P_i=0$ for every spatial component. In ETMC Eqs. (33)–(36), all terms with $H_2,H_3,H_4$ vanish in the spatial current, regardless of their coefficients. Thus for $q_i\ne 0$

$$
R_i=\frac{V_i}{q_i}=f_-(s,a^2)+(a q_i)^2 H_1(s).
$$

A comparison within one momentum pair keeps both energies and $s$ identical, even if the measured dispersion relation differs from its continuum form. Preserve the three separate current components before any averaging. For twists $\boldsymbol\theta_D=-\boldsymbol\theta_\pi=0.212\sqrt{3/11}\,(3,1,1)$, the diagonal-equivalent component is $q_d=|\boldsymbol q|/\sqrt 3$. The large and small squared components are respectively $27/11$ and $3/11$ times $q_d^2$. Let $R_L$ denote the large-component ratio and $R_S$ the mean of the two small-component ratios. Then

$$
 f_-(s,a^2)=\frac{9R_S-R_L}{8},\qquad
 h\equiv(aq_d)^2H_1=\frac{11}{24}(R_L-R_S),\qquad
 R_d=f_-+h=\frac{R_L+2R_S}{3}.
$$

The fractional correction can therefore be estimated as $h/R_d$ from the new measurements alone. In particular, if $|R_L-R_S|/|R_d|\le\epsilon$, the direct contribution satisfies $|h/R_d|\le11\epsilon/24$. For example, a 5% upper bound on this splitting would imply a 2.3% upper bound on the direct artifact. A statistical limit needs the joint covariance, including correlations with $R_d$. A comparison back to the old diagonal data should match measured $s$ and masses, retuning twists or interpolating if dispersion effects matter.

A different endpoint check follows directly from Eq. (35). At $D$ rest, $q_i=-p_{\pi i}$ and $P_i=p_{\pi i}$, so

$$
 \frac{V_i^{\rm hyp}}{p_{\pi i}}
 = a^2 p_{\pi i}^2(-H_1+H_2-H_3+H_4)\longrightarrow0
$$

for bounded $H_i$ as pion recoil tends to zero. This statement concerns the explicit spatial cubic term only. The scalar and temporal currents, symmetry-preserving discretization errors in $f_-$, excited states, and the extrapolation of a fit using nonzero momenta remain possible sources of shifts.

## How large a signal would a direct explanation require?

Use the parent analysis's [Fig. 1 plateau](../plateau.json) and [benchmark](../spectrum.json). D20.48 has $a=0.0619$ fm, $L/a=48$ and $\theta=0.212$. We interpret the plotted spatial and temporal amplitudes as lattice units, $|a V_i|=0.04117$ and $|a V_0|=0.67970$. With $a q_d=4\pi\theta/48=0.05550$, the former gives $|R_d|=0.7419$. At the nominal $s=2.60365$ GeV$^2$, let removal of the spatial artifact increase the magnitude by a fraction $t$ without a sign flip. Then $|H_1|=t|aV_i|/(a q_d)^3$, and the component splitting is $(24/11)t$ in units of $|R_d|$. The fractional predictions are independent of the common amplitude unit.

| Fraction $t$ | Required magnitude of $H_1$ | $R_L/R_d$ | $R_S/R_d$ | Splitting relative to diagonal | Temporal $H_1$ term relative to data |
|---|---:|---:|---:|---:|---:|
| 0.1000 | 24.08 | 0.855 | 1.073 | 0.218 | 4.85 |
| 0.4914 | 118.34 | 0.285 | 1.357 | 1.072 | 23.81 |

For the last column use $|(a q_0)^3 H_1|/|aV_0|$ with $a q_0\simeq0.5152$. The temporal term may cancel against other contributions. In the reference fit with $H_2=H_4=0$, the net temporal hypercubic amplitude is proportional to $H_1+(P_0/q_0)^2H_3$. Full cancellation requires $H_3/H_1\simeq-0.5397$. If the total temporal correction must be below 10% of the plotted temporal amplitude, the residual relative to the $H_1$ term must be below 2.06% or 0.420%, respectively. This is a conditional requirement. Neither the 10% temporal tolerance nor either spatial benchmark is a measured bound. The larger benchmark comes from the two **physical** fits at this recoil and cannot be assumed to apply on D20.48.

For orientation choice alone, suppose equal independent errors on the three $V_i$ at fixed $|\boldsymbol q|$. With $x_i=q_i^2/q_d^2$ and $\sum x_i=3$, the information for $h$ after fitting $f_-$ is proportional to

$$
 J=\sum_i x_i^3-\frac{(\sum_i x_i^2)^2}{3}.
$$

At an interior stationary point, all $x_i$ solve the same quadratic $3x_i^2-\tfrac43(\sum_j x_j^2)x_i=\lambda$. Up to a permutation, use $x=(A,(3-A)/2,(3-A)/2)$, giving $J=3A(3-A)(A-1)^2/4$. Its maximum occurs at $A=(11+\sqrt{73})/8$ and exceeds the boundary maximum $27/16$. The resulting momentum ratio is 2.962∶1∶1. The integer ratio 3∶1∶1 retains 99.97% of that information. Different errors and correlations change the design optimum. The component projection itself requires no such error assumption.

## What the public figure pairs show

[ETMC Figs. 2 and 6](https://arxiv.org/pdf/1706.03017v4) plot the same A60.24 form factors before and after the global hypercubic subtraction. The [paired data](paired.csv) contain 23 distinct vector and 25 scalar points. Repeated points at zero pion momentum were collapsed. The source figures distinguish pion momentum, and we identify parent momenta by checking the recoil from Table 1 masses and Table 3 twists with continuum dispersion. The quoted digits serve reproducibility and do not imply extra measurement precision.

* **Nearby frames.** At $s_1=2.59606$ GeV$^2$ with the pion at rest and $|\boldsymbol p_D|\simeq656$ MeV, the plotted $f_+$ changes from 1.2354 to 1.4398. At $s_2=2.60171$ GeV$^2$ with both momenta approximately 151 MeV and parallel, it remains 1.5556 at graphical resolution. The split drops from 0.3202 to 0.1158. The two recoils differ by 0.00565 GeV$^2$.
* **Opposite momenta.** At $|\boldsymbol p_D|=|\boldsymbol p_\pi|\simeq151$ MeV, $s\simeq2.5101$ GeV$^2$, $f_+$ goes from 1.4374 to 1.5012 and $f_0$ from 1.0507 to 1.1168. Individually these increase by 4.44% and 6.29%. Their difference in magnitude **decreases by about 0.60%**. The corresponding projected $f_-$ goes from −0.6069 to −0.6032. Dividing its before-minus-after shift by $(4\pi\,0.150/24)^2$ gives an effective coefficient near −0.59. ETMC fits three matrix elements to two form factors in Eqs. (28)–(30). Its projected difference need not equal the raw $V_i/q_i$ shift. The joint before/after covariance is unavailable and the small residual involves cancellation. This number supplies a scale comparison only.
* **A finer ensemble.** In Fig. 7 the four D30.48 scalar points with $D$ at rest increase by 3.0–4.6%. At the simulated endpoint $s\simeq2.658$ GeV$^2$, $f_0$ goes from 1.0643 to 1.1130. D30.48 and A60.24 differ in pion mass, volume and lattice spacing. These observations cannot determine a continuum slope in $a^2$ or bound the D20.48 correction.

A conditional lower bound quantifies the nearby-frame observation. Suppose a common curve has derivative at most $L$ in magnitude and each point can move by $k$ displayed errors. The minimum extra displacement required in the larger of the two adjustments is

$$
 \frac12\max\{0,|y_2-y_1|-k(e_1+e_2)-L|s_2-s_1|\}.
$$

The triangle inequality gives necessity and moving the two points toward one another until a line segment fits gives sufficiency. For illustration use $L=2$ GeV$^{-2}$, above the local secants of approximately 0.835 and 1.737 for the two [physical curves](../comparison.csv) from 2.59 to 2.61 GeV$^2$. This is an explicit sensitivity assumption on the unphysical ensemble. At $k=1$ the lower bound is 0.09495 before subtraction and zero afterward. Padding each plotted $s$ by 0.0005 GeV$^2$ and each ordinate and error by 0.0003 still gives 0.09335 before subtraction. Those paddings are numerical stress tests. No independence of the plotted errors is used and no probability level is implied.

## Reproduce

After the parent scripts have produced `plateau.json` and `spectrum.json`, run `python -B hypercubic.py` and `python -B plot.py` here. For the optional source refresh, install PyMuPDF and run `python -B extract.py` with the path to the arXiv source tarball or with no argument to download it. The extractor checks SHA-256 hashes for all five PDFs, calibrates the axes with the long tick marks, and reads the centers and half-lengths of the vertical error bars. It verifies the open/filled order in Fig. 7. See [the output](results.json) and [research log](log.md).
