# PC-6577 · What explains the high-$q^2$ disagreement in $D\to\pi$?

**Partial result for the [Physics Commons question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6577).** The strongest new evidence concerns the Euclidean time on the $D$ side of the current. On a physical-pion FNAL/MILC ensemble, adding about 0.485 fm to the $D$ side raises the spatial-to-scalar quotient by **30.11%** at a fixed starting midpoint. Adding the same time to the pion side moves the quotient by **−0.03%**. On ETMC's single-separation example, all three currents together still allow both a small and a large ground-state correction. This gives a specific experimental design for the next lattice measurement. It does not determine an ETMC correction or justify averaging the two continuum results.

![Three views of the multiple-separation data](multit/legs.png)

## What the additional data resolve

1. **A test on a real multiple-separation ensemble.** [FNAL/MILC Fig. 39](https://arxiv.org/pdf/2212.12648v2) gives five time separations. Forming $R_\perp/R_0$ cancels the common two-point denominator. $R_0$ comes from the scalar density and $R_\parallel$ from the temporal current. In 37 central observations, a function of the $D$ propagation time alone fits within 0.731 times the displayed marginal errors. A function of pion time alone needs 51.38 times those errors. These are interval multipliers with no Gaussian significance assignment. See the [raw extraction](multit/README.md) and the [simultaneous interval test](joint/README.md).
2. **A limitation on spectral interpretations.** Three even-time points and the posterior bands exclude a deficit of the quotient given by a positive sum of exponentials when each plotted input may move by two displayed errors. A ratio with one exponential in each of the numerator and denominator describes all 37 points within 1.496 errors. This distinction matters when interpreting plateaux. See the [inequality and explicit curve](joint/README.md).
3. **A joint ETMC test.** [ETMC Fig. 1](https://arxiv.org/pdf/1706.03017v4) at the D20.48 masses allows spatial amplitudes 10% and 49.1% above the plateau within the displayed marginal errors of all three currents, under the [specified double-ratio and Ward model](joint/README.md). For a new separation of $34a$ instead of $26a$, a [bound for families of suppressive transitions](joint/separation.md) separates the two size hypotheses under a 0.40 GeV floor and one-bar windows with one excited leg at a time. It becomes inconclusive with two-bar windows. The floor and denominator stability need independent verification.
4. **A separate test for lattice artifacts.** In the [unequal-component twist proposal](hypercubic/README.md), a single opposite-momentum pair proportional to $(3,1,1)$ splits the physical spatial coefficient from the direct cubic hypercubic term at identical $q^2$. A measured splitting below 5% would bound that direct term by about 2.3% within the stated $O(a^2)$ ansatz. That measurement is still missing.

## Direct comparison with the experimental shape

The [BESIII reconstruction](reconstruction/README.md) fits 38 partial widths and 19 muon forward–backward asymmetries with free rate normalizations. The reference fit gives $\chi^2=46.29$ for 49 nominal degrees of freedom. Holding out the nine retained observations above $2.4$ GeV$^2$ gives a predictive squared distance of 4.55. The fit uses no lattice form-factor data or CKM normalization. We use the angular convention of the paper's definition and Fig. 8, documenting a sign discrepancy with printed Eq. (29), the missing cross-covariance and rates-only cross-checks.

| $q^2$ in GeV$^2$ | BESIII reference | Ten-model sensitivity range | ETMC | FNAL/MILC |
|---|---:|---:|---:|---:|
| 0.9 | 1.378 ± 0.011 | 1.353–1.394 | 1.396 ± 0.046 | 1.365 ± 0.011 |
| 1.8 | 2.046 ± 0.015 | 2.019–2.093 | 1.999 ± 0.118 | 2.053 ± 0.027 |
| 2.4 | 2.951 ± 0.032 | 2.886–2.993 | 2.600 ± 0.192 | 2.963 ± 0.044 |
| 2.7 | 3.789 ± 0.090 | 3.620–3.944 | 2.997 ± 0.241 | 3.741 ± 0.058 |

All columns compare $F_+(s)=f_+(s)/f_+(0)$. [anchors.csv](joint/anchors.csv) propagates the common fitted intercept in each lattice ratio. The experimental errors are local to the reference model. The range includes the individual model errors and has no stated coverage. These data support a steeper rise than the ETMC central curve. $F_0$ remains weakly constrained. The [numerical shape table](reconstruction/band.csv) and [coefficient covariances](reconstruction/fits.json) allow independent tests of these statements. The endpoint deformation in the reconstruction note explains why analyticity alone does not control an endpoint value inferred from finitely many bins.

## Tests of the published continuum fits

| Test | Result | Scope |
|---|---|---|
| Two-current decomposition at zero recoil | $92.1\pm2.3$% of the vector difference enters through the spatial coefficient | A kinematic decomposition of the central fits and their covariances |
| One arbitrary multiplicative factor at the endpoint | Minimum joint squared parameter displacement about 43.00 | Conditional on the two published covariance ellipsoids |
| [Common functional family](basis_test.md) | Free ETMC denominators reproduce FNAL/MILC to within 0.051% for $f_+$ and 0.84% for $f_0$. Fixed denominators force at least 10.93% error even with a free common intercept | Tests how flexible the ansatz is |
| [BESIII shape test](experiment/README.md) | For 18 electron bins with two free normalizations, $\chi^2=58.89$ for ETMC and $12.44$ for FNAL/MILC with 16 nominal degrees of freedom | Raw binned rates and full coefficient covariance, with an experimental covariance audit |
| [Insertion-time test](excited_states.md) | At one momentum, effective ground amplitudes 10% and 49% above the reported spatial plateau fit all seven distinct plotted times within 0.30 displayed errors | A non-identifiability example on one unphysical ensemble, with a second-separation prediction |

The [FLAG review, printed p. 114](https://arxiv.org/pdf/2411.04268v3) reports that averaging at high $q^2$ fails badly and discusses possible excited states. We keep both curves separate. [comparison.csv](comparison.csv) contains the two continuum reconstructions with pointwise errors across the full common kinematic range. [currents.csv](currents.csv) contains the temporal and spatial contributions for positive $q^2$. All points on a given curve share a small set of parameters. They must not be counted as independent measurements.

![The two published fits evaluated on a common grid](comparison.png)

## Separating the temporal and spatial contributions

Use $s=q^2$, $M=1.86483$ GeV, $m=0.1349768$ GeV and $s_*=(M-m)^2=2.99239209$ GeV$^2$. The choices match [FNAL/MILC Table X](https://arxiv.org/pdf/2212.12648v2). Reconstruct the two form factors with their native expansion variables and a common pair of masses. [lattice.py](lattice.py) uses the entire joint parameter covariance for each collaboration. The ETMC central parameters in [Table 6](https://arxiv.org/pdf/1706.03017v4) have to be reordered for Table 7. The FNAL/MILC coefficients, pole masses and correlations come from Tables XII–XIII. A separate standard-library implementation [compare.py](compare.py) checks the marginal values and errors.

In the $D$ rest frame put $E=(M^2+m^2-s)/(2M)$, $d=M-E$, $k=(M^2-m^2)/(2M)$ and $p^2=E^2-m^2$. Define $T=f_\parallel/\sqrt{2M}$ and $S=d f_\perp/\sqrt{2M}$. Inverting [FNAL/MILC Eqs. (2.5), (2.6), (2.10) and (2.11)](https://arxiv.org/pdf/2212.12648v2) gives

$$
f_+=T+S,\qquad kf_0=dT+\frac{p^2}{d}S,\qquad
T=\frac{dk f_0-p^2 f_+}{s},\quad S=\frac{d(d f_+-k f_0)}s .
$$

At $s_*$, $T=(M+m)f_0/(2M)$ and $S=f_+-T$. The spatial matrix element itself vanishes at rest. The quantity $S$ probes its **coefficient in the small-momentum limit**, proportional to $\lim_{p_i\to0}\langle V^i\rangle/p_i$. The inversion is singular at $s=0$, which is omitted from the current table.

| At $s_*$ | ETMC | FNAL/MILC | FNAL/MILC minus ETMC |
|---|---:|---:|---:|
| $f_+$ | 2.1250 ± 0.0956 | 3.1187 ± 0.0572 | 0.9936 |
| $f_0$ | 1.1333 ± 0.0491 | 1.2796 ± 0.0068 | 0.1463 |
| $T$ | 0.6077 ± 0.0263 | 0.6861 ± 0.0036 | 0.0784 ± 0.0265 |
| $S$ | 1.5174 ± 0.0795 | 2.4326 ± 0.0571 | 0.9152 ± 0.0979 |
| $S/T$ | 2.497 ± 0.120 | 3.545 ± 0.086 | 1.048 |

The covariance of $(\Delta T,\Delta S)$ has off-diagonal entry 0.001067. Propagating it gives $\Delta S/(\Delta S+\Delta T)=0.9211\pm0.0226$. The central double ratio $(S/T)_{\rm ETMC}/(S/T)_{\rm FNAL}=0.7043$ cancels any overall rescaling of either calculation. These are derived continuum quantities. A bias in the continuum or kinematic extrapolation could also shift the spatial coefficient.

The common-mass endpoint differs slightly from the $3.0000$ in ETMC Table 4. Using the printed endpoints gives a vector separation of 8.86 combined standard errors. The reconstructed curves give 8.92. We assume independent collaborations, fixed masses, rounded inputs and first-order propagation here. Neither number is a global significance.

## Can an arbitrary overall factor explain the endpoint?

**A check needing no covariance.** Let each of the four printed endpoint values move in its own interval of half-width $h$ times the quoted marginal error. A common scale is possible precisely when the positive ratios $f_+/f_0$ can agree. The first contact occurs at

$$
\frac{3.119-0.057h}{1.2783+0.0061h}
=\frac{2.130+0.096h}{1.134-0.049h},\qquad h=2.33946 .
$$

This is an error-box distance with no probability interpretation.

**Using the full covariance.** Whiten each parameter vector as $\theta=\bar\theta+Lx$, with $LL^T=C$. Minimize the sum of squared norms subject to a common ratio $r=f_+/f_0$. For the linear FNAL/MILC map $g$, write $d=g_+-r g_0$. The squared distance is $(d\bar\theta)^2/(dCd^T)$. For ETMC the crossed numerator

$$
(a+c_+u)(1-P_S s)-r(a+c_0u)(1-P_V s)
$$

is a quadratic $q(x)=q_0+\ell^Tx+x^TQx$ in the whitened coordinates. Solve $x= -\lambda(I+2\lambda Q)^{-1}\ell$ with $q(x)=0$ and $I+2\lambda Q$ positive definite. This point minimizes $\|x\|^2/2+\lambda q(x)$ globally, so it has minimum norm on the constraint. Positivity of all needed denominators and scalar numerators is checked by their linear support functions inside the candidate joint radius.

The two individual distance functions increase away from their respective nominal ratios. Indeed, the straight line from a feasible vector back to its center passes through every intermediate ratio at smaller norm. Between the nominal ratios the sum is bounded below on each subinterval by the ETMC cost at its left edge plus the FNAL/MILC cost at its right edge. Recursive subdivision in [lattice.py](lattice.py) brackets the optimum between **42.9983 and 43.0004** in floating arithmetic. The best ratio is 2.30417, with contributions 34.526 and 8.475. Seven independent direct constrained optimizations in [validate.py](validate.py) confirm the numerical result. The quoted covariances need not describe real systematic tails this far from the centers. We make no Gaussian discovery claim.

## Two distinct tests of the analysis choices

1. [ETMC Fig. 9](https://arxiv.org/pdf/1706.03017v4) compares the default extrapolation to a fit using only the $D$ rest frame while omitting hypercubic terms. [extract_fig9.py](extract_fig9.py) reads upper and lower vector paths in both source PDFs, calibrates every major tick, and takes band midpoints. At $s_*$ linear interpolation gives $f_+$ changing from 2.126 to 2.215 and $f_0$ from 1.132 to 1.090. This closes about **9%** of the vector gap and **widens** the scalar gap. At $s=3$ the default band midpoints reproduce Table 4 within 0.005. The two settings change together, and the covariance of the two fits is unavailable. This is a sensitivity test of the displayed variant only.
2. The [approximation bounds](basis_test.md) distinguish flexibility of the functional family from the parameter values obtained by the actual fits. A free vector denominator with $P_V\simeq0.2464$ GeV$^{-2}$ can reproduce the steep FNAL/MILC rise, versus the ETMC value $0.1314(127)$. Replacing a pole in isolation changes the other fitted quantities. A causal assessment needs refitting the lattice data with matched mass dependence, cutoffs and momentum coverage.

## What the experiment adds

A [data-only fit](experiment/pole.md) of the ETMC vector shape to the 18 electron bins, profiling two independent rate scales, gives $P_V=0.2380$ GeV$^{-2}$ with a unit profile range of $[0.2289,0.2465]$. Its $\chi^2$ is 11.64. Fixing the published ETMC $P_V$ while refitting the numerator raises it to 86.73. Keeping that same denominator and adding one numerator term reduces it to 14.53. Thus the data require more curvature than the restricted shape provides. They cannot select a unique pole interpretation.

In [BESIII Table 5](https://arxiv.org/abs/2607.23945), the first nine neutral-electron bins grouped in threes have partial widths $(3.666,2.448,1.033)$ ns$^{-1}$. Their dimensionless ratio $K=\Gamma_1\Gamma_3/\Gamma_2^2$ is invariant under a common normalization and under a linear tilt of the three log rates. It is $0.6319(177)$ in data, $0.5359(98)$ from ETMC and $0.6307(68)$ from FNAL/MILC. The comparison stops at 2.7 GeV$^2$. It therefore does not require a measurement in the phase-space-suppressed last bin.

The [experimental note](experiment/README.md) documents the correlations, an inconsistency in the source's systematic table and a stress test allowing arbitrary positive-semidefinite systematic correlations with the quoted diagonals. The shape preference survives those checks. Remaining electromagnetic and isospin effects, detector response dependence and possible lattice systematics preclude interpreting this as direct proof of a microscopic cause.

## Reproduce and inspect

Run `python -m pip install -r requirements.txt` followed by `bash reproduce.sh`. The checked-in inputs suffice offline. Optional `python extract_fig9.py` and `python plateau.py --download` re-read the [versioned source archive](https://arxiv.org/src/1706.03017v4) using PyMuPDF and verify source PDF hashes. Both accept a local archive path instead. The [work log](log.md) records the actual checks. These expert-review results have no automatic Physics Commons verifier. No underlying gauge configurations or unpublished correlation functions were used.
