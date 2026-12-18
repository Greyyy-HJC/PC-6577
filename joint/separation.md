# Bounding the benefit of another source–sink separation

A concrete target is the D20.48 setup of [ETMC Fig. 1](https://arxiv.org/pdf/1706.03017v4), with $T/a=26$, $a\simeq0.0619$ fm and opposite twists of magnitude 0.212 per spatial component. Keep the operator, smearing and momentum fixed. Let $P$ be the horizontal spatial plateau magnitude in that figure. Test a **small** underlying amplitude $G\le1.10 P$ versus a **large** amplitude $G\ge1.491385 P$. These are prespecified benchmarks from the [single-separation exercise](../excited_states.md). They are not confidence limits on $G$.

## Prediction for the change of the spatial midpoint

The entries are fractional increases over the old midpoint. The table rounds small-case upper bounds up and large-case lower bounds down to 0.01 percentage point using the [numerical results](separation.csv). They are outer bounds for families of models and use the original marginal intervals. The default lower bound on the total gap in the large case is 0.40 GeV. It is an illustrative assumption to be checked with two-point and three-point data. No such lower bound is needed for the small case.

| New $T/a$ | Old half-width | Maximum fraction excited on both legs | Allowed normalization drift | Small upper | Large lower | Separated by these bounds? |
|---|---:|---:|---:|---:|---:|---|
| 32 | 1 bar | 0 | 0 | 8.10% | 11.58% | Yes |
| 34 | 1 bar | 0 | 0 | 9.58% | 14.57% | Yes |
| 34 | 1 bar | 25% | 0 | 11.13% | 14.57% | Yes |
| 34 | 1 bar | 100% | 0 | 14.04% | 14.57% | Barely |
| 34 | 1 bar | 0 | 1% | 10.73% | 13.42% | Yes |
| 34 | 1 bar | 25% | 1% | 12.28% | 13.42% | Yes |
| 34 | 2 bars | 0 | 0 | 13.66% | 11.64% | Inconclusive |
| 34 | 2 bars | 25% | 1% | 17.68% | 10.53% | Inconclusive |

At 34 using only offsets inside the original plateau window, the default upper bound weakens to 11.74% after rounding upward. For the full window and one bar, the small and large bounds first separate at a gap floor of approximately 0.2391 GeV. For two bars this becomes approximately 0.4949 GeV. Nonoverlap is conditional on the model and the chosen input boxes. Overlap of outer bounds need not imply existence of spectra attaining those bounds. The calculations have no assigned frequentist coverage.

The observable is $Y_{34}(0)/Y_{26}(0)-1$, with $Y$ the **spatial magnitude**. It differs from the [FNAL/MILC spatial-to-scalar quotient](../multit/README.md) and from a change in the reported plateau fit. For a new measurement report the correlated uncertainty on the ratio, using common configuration blocks at both separations. The default separation between the bounds is about five percentage points. A measurement error of 1.5 percentage points would be substantially smaller than this gap, before accounting for the assumptions above. The wider error boxes and mixed transitions deserve explicit stress tests.

## Derivation for a spectrum of transitions

Suppose the forward and reflected positive amplitudes, in a common ground normalization, are

$$
F_\pm(k)=G-\sum_i A_i e^{\pm k(d_{D,i}-d_{\pi,i})},
\qquad A_i\ge0,\qquad d_{h,i}=\frac{a\Delta_{h,i}}{\hbar c}\ge0.
$$

An excited state on only one leg has either $d_D=0$ or $d_\pi=0$. Assume fixed overlaps when increasing the separation by $n$ lattice steps, so the new midpoint replaces $A_i$ by $A_i e^{-n(d_{D,i}+d_{\pi,i})/2}$. Sums may be integrals over positive measures. These are assumptions about the stripped three-point amplitudes. Signed terms, wraparound effects or changing operators can invalidate them.

Let $Y(k)=\sqrt{F_+(k)F_-(k)}$, $m=Y(0)$ and $A=G-m$. Denote a lower bound on $Y(k)$ by $\ell_k$. By the arithmetic–geometric mean inequality,

$$
\sum_i A_i [\cosh(k(d_{D,i}-d_{\pi,i}))-1]\le m-\ell_k.
$$

Let $cA$ be the weight on one-leg terms. For these terms alone put $z_i=\cosh(k(d_{D,i}+d_{\pi,i}))$. Their weighted mean is at most $1+(m-\ell_k)/(cA)$. For $\alpha=n/(2k)$ the function $z\mapsto\exp(-\alpha\operatorname{arcosh}z)$ is convex and decreasing on $[1,\infty)$, since $\operatorname{arcosh}$ is concave there. Jensen's inequality gives a lower bound on the surviving one-leg weight. Dropping all surviving two-leg weight gives

$$
\frac{m'-m}{m}\le
\frac{A}{m}\left[1-c\exp\left(-\frac{n}{2k}\operatorname{arcosh}
\left(1+\frac{m-\ell_k}{cA}\right)\right)\right].
$$

Use the limiting expression $A/m$ when $c=0$. At fixed $m$, the right side increases with $A$ and decreases with $c$. For example, writing $v=\operatorname{arcosh}(1+(m-\ell_k)/(cA))$, the derivative of the numerator with respect to $A$ is $1-c e^{-\alpha v}[1+\alpha\tanh(v/2)]\ge0$. It therefore suffices to insert the largest allowed $G$ in the small case and the smallest allowed one-leg fraction. The bound is minimized over $k$ and maximized over $m\in[\max_i\ell_i,\min(G,u_0)]$, where $u_0$ bounds the measured midpoint from above.

In [separation.py](separation.py), the prefactor is decreasing in $m$ and the bracket is increasing. The minimum bracket across $k$ is also increasing. On each of 65,536 cells multiply the left prefactor by the right bracket to get a safe upper approximation. The largest sampled same-point product brackets this relaxed maximum from below. The difference is less than $10^{-5}$ in fractional change across the recorded cases. This controls numerical maximization error alone.

For the large case assume $\Delta_{D,i}+\Delta_{\pi,i}\ge\Delta_{\min}$ for every nonzero contribution. Then

$$
\frac{m'-m}{m}\ge\left(\frac{G_{\rm large}}{u_0}-1\right)
\left(1-e^{-n a\Delta_{\min}/(2\hbar c)}\right).
$$

Two-leg contributions with nearly equal gaps can escape a bound based only on insertion-time curvature. Their **sum** still governs how they decay with separation. At fixed $T$ a term with equal gaps is independent of the insertion time.

### Normalization and reproducibility

The old midpoint sets the unit of the amplitudes. If the relative multiplicative conversion factor at nonzero $k$ differs by at most $\epsilon_k$, use $\ell_k=(Y_k^{\rm plotted}-h e_k)/(1+\epsilon_k)$ for those points. If the new-to-old midpoint factor differs by at most $\epsilon_T$, multiply one plus the upper and lower fractional changes by $1+\epsilon_T$ and $1-\epsilon_T$, respectively, and subtract one. The drift column uses equal $\epsilon_k,\epsilon_T$. Such bounds require external validation. The displayed marginal errors alone cannot establish them.

[separation.csv](separation.csv) reports 48 settings including the floor needed to separate each pair. The script also checks random one- and two-leg spectra satisfying the input windows. [validate.py](validate.py) cross-checks the scalar maximizations by an independent numerical method. The [Ward examples](README.md) instantiate both size hypotheses at $H=-0.20$.
