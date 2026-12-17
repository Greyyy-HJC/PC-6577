# PC-6577 · An independent test with BESIII partial widths

**The disagreement is visible below the last bin.** In the first nine electron bins of each charge channel the data agree with the FNAL/MILC shape. The ETMC fit has appreciably less curvature, even after its correlated coefficient uncertainties are included. A change in the overall weak normalization cannot reconcile the shapes. This constrains explanations of the lattice tension while leaving its microscopic cause open.

![Shape and curvature comparison](shape.png)

## A short calculation to check by hand

Sum the first nine partial widths in [BESIII Table 5](https://arxiv.org/pdf/2607.23945v1) into three groups of three bins. In GeV squared the boundaries are the electron threshold, 0.9, 1.8 and 2.7. For the neutral D channel the sums in inverse ns are 3.666, 2.448 and 1.033. Define

\[
K = \frac{L H}{M^2}.
\]

This statistic is unchanged under multiplication of the triplet by \(A(e^{-b},1,e^b)\), component by component. It therefore tests curvature of the **grouped rates** after allowing a free normalization and a free linear trend in their logarithms. It includes phase space. It is not a second derivative of a form factor.

| Channel | BESIII | ETMC | FNAL/MILC |
|---|---:|---:|---:|
| \(D^0\to\pi^- e^+\nu_e\) | 0.63193 ± 0.01768 | 0.53586 ± 0.00981 | 0.63066 ± 0.00684 |
| \(D^+\to\pi^0 e^+\nu_e\) | 0.62552 ± 0.03092 | 0.54786 ± 0.01000 | 0.64604 ± 0.00707 |

The uncertainties use the full covariance and a first-order derivative of the ratio. The two rows share lattice inputs. As a nonlinear cross-check, [curvature.py](curvature.py) fits the three observed rates directly with the two free factors above and the lattice constraint below. In the neutral mode the minimized objectives are 26.248 and 0.0045 for ETMC and FNAL/MILC respectively, for one remaining curvature condition. With systematic errors fully correlated within each group and signs \((+,-,+)\) across groups, they become 15.053 and 0.0025. That choice maximizes the linearized variance of \(K\) for fixed per-bin systematic errors, raising the experimental uncertainty to 0.02469.

There is also a simple scale for a missing shape correction. If all three relative rate corrections have absolute value bounded by \(\epsilon\), the largest possible increase of \(K\) is a factor \([(1+\epsilon)/(1-\epsilon)]^2\). Matching the neutral-mode central values for ETMC needs at least **4.12%** in this metric, even allowing the normalization and tilt. This central-value comparison is independent of what physical effect could supply such a correction. It is not an uncertainty bound on QED or on a lattice systematic.

## Fits to individual bins

| Selection | Nominal degrees of freedom | ETMC minimum χ² | FNAL/MILC minimum χ² |
|---|---:|---:|---:|
| Both electron modes, bins 1–9 | 16 | 58.887 | 12.436 |
| Neutral D, electron bins 1–9 | 8 | 52.085 | 5.917 |
| Charged D, electron bins 1–9 | 8 | 15.450 | 5.953 |
| Neutral D, electron bins 1–10 | 9 | 64.367 | 7.057 |
| Both muon modes, bins 1–9 | 16 | 24.442 | 11.829 |
| All four modes, bins 1–9 | 32 | 74.818 | 25.187 |

These are overlapping checks on the same sample. For the first row the data and lattice contributions are 35.548 + 23.339 for ETMC and 12.238 + 0.197 for FNAL/MILC, up to rounding. The small nominal Gaussian tail areas in [results.txt](results.txt) require strong assumptions about lattice tails, model truncation and experimental systematics. These exploratory fits have no calibrated discovery significance. The models are nonnested, so their difference in χ² should not be assigned a one-parameter χ² distribution.

[shape.py](shape.py) uses [BESIII Eqs. (5)–(6)](https://arxiv.org/pdf/2607.23945v1), with \(t=q^2\), \(r=m_\ell^2/t\), pion momentum \(p=\sqrt{[(m_D+m_\pi)^2-t][(m_D-m_\pi)^2-t]}/(2m_D)\), and bin integrals

\[
T_i=\int_i dt\,p(1-r)^2\left[
p^2(1+r/2)f_+^2(t)+\frac{3r}{8}\frac{(m_D^2-m_\pi^2)^2}{m_D^2}f_0^2(t)\right].
\]

One free normalization per decay mode absorbs the isospin factor, CKM element, units and all other mode-wide factors. The 48-point Gauss–Legendre rule uses a logarithmic variable that resolves the lepton threshold. The shared form factors use the same masses as [the parent comparison](../compare.py), with \(m_D=1.86483\) and \(m_\pi=0.1349768\) GeV. Phase space uses the appropriate external charges, retaining this neutral D mass and taking the other masses from the [PDG 2024 mass table](https://pdg.lbl.gov/2024/mcdata/mass_width_2024.txt). The charged D physical endpoint 3.00913 exceeds the common form-factor endpoint 2.99239. The primary comparison stops at 2.7 in both channels. The neutral endpoint 2.97652 lies inside the common domain. Only sensitivity runs marked “scaled” identify equal fractions of each kinematic range by replacing the argument of the form factors with \(t\,t_{\max}^{\rm common}/t_{\max}^{\rm mode}\).

The fit inputs are [ETMC Eqs. (37)–(38), (68)–(69), Tables 6–7](https://arxiv.org/pdf/1706.03017) and [Fermilab Lattice/MILC Eqs. (5.19), (5.23)–(5.24), Tables X, XII–XIII](https://arxiv.org/pdf/2212.12648). The complete joint vector and scalar covariance enters, including the common \(f_+(0)=f_0(0)\). For a lattice mean \(\bar\theta\) and covariance \(B B^T\), each fit minimizes

\[
[y-X(\bar\theta+Bz)A]^T V^{-1}[y-X(\bar\theta+Bz)A]+z^Tz .
\]

Each column of \(X\) contains the integrals for its mode, zero elsewhere. Generalized least squares eliminates the amplitudes \(A\) at each step. The fits treat the lattice estimate as an independent Gaussian measurement of the coefficients, use the printed rounded uncertainties and fix the published pole conventions. Estimating the coefficients consumes the same number of degrees of freedom as supplied by their Gaussian constraints. This comparison uses the measured rates directly and never inputs an experimental CKM value derived with a lattice normalization.

## Covariance audit and stress test

[extract.py](extract.py) reads the [BESIII v1 TeX archive](https://arxiv.org/src/2607.23945v1). [besiii.json](besiii.json) contains Table 5 and Tables A.1–A.6 with an explicit mode order. No companion publication is counted twice. The default experimental covariance is the sum of A.5 scaled with Table 5 statistical errors and A.6 scaled with A.3 percentages times the measured rates.

* In the neutral electron channel A.2 reports −0.105 for the first pair of bins and A.5 reports −0.058. Rebuilding the correlations using Eq. (15), the A.1 response matrix and observed statistical errors reproduces A.5 to within 0.00066 across that block. The largest deviation from the labeled A.2 block is 0.09947. Using the rebuilt correlations gives 58.892 and 12.435 for the 18-bin fit.
* A.4 and A.6 give 1.022 for the neutral electron correlation between bins 7 and 8. The 18-bin systematic correlation has minimum eigenvalue −0.02337. The total covariance is positive definite with smallest eigenvalue \(6.60\times10^{-5}\,\mathrm{ns}^{-2}\). Clipping negative systematic eigenvalues and renormalizing the diagonal gives 58.889 and 12.434. Using diagonal systematic errors gives 55.017 and 11.065.
* [envelope.py](envelope.py) also allows **any** positive-semidefinite systematic covariance with the quoted marginal errors. The best numerical objectives are 40.437 and 6.197 for the 18 electron bins, or 40.188 and 3.746 for neutral D alone. Each model gets its own most accommodating covariance. These minima are sensitivity checks with no assigned p-values.

For the last test, write \(S=FF^T\) and let \(u_i\) be the systematic error in bin \(i\). The rows of \(F\) have norms \(u_i\). The usual Gaussian nuisance representation of the quadratic form with covariance \(V_{\rm stat}+S\) minimizes the statistical residual after a shift \(Fb\), plus \(\|b\|^2\). For \(\|b\|\le t\), every shift satisfies \(|w_i|\le t u_i\). Conversely, for any such shift with \(t>0\), take \(v=w/t\), \(F=[v,\operatorname{diag}\sqrt{u^2-v^2}]\) and \(b=(t,0,\ldots)\). Thus the union of possible shifts is exactly the box used in the optimizer. The code checks three starts and reconstructs the resulting covariance to verify the objective. Global optimality of the nonlinear fit is unproved.

## Reproduction and scope

Run in this directory using Python with NumPy and SciPy, plus Matplotlib for the figure. The recorded run on 2026-12-17 UTC used Python 3.14.6, NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2.

```sh
export OPENBLAS_NUM_THREADS=1
for m in audit shape curvature envelope validate
do
    python -B "$m.py" || exit 1
done > results.txt
MPLBACKEND=Agg python -B plot.py
```

The saved data suffice offline. Optional `python extract.py` refreshes the data from the versioned arXiv archive. The source TeX hash is in the JSON. [validate.py](validate.py) checks both curves and their propagated marginal errors at 31 points against the parent script. It also compares 38 integrals per model against independent adaptive quadrature in the helicity representation, fits the two normalizations explicitly, and checks exact tilt invariance on synthetic data.

The primary electron test is dominated by the vector form factor. Muon rates provide a weaker joint check. Unknown momentum-dependent electromagnetic and strong-isospin corrections, response-model dependence and unreported lattice systematics remain possible. The calculation does not isolate excited states, reconstruct the lattice correlators or extract a controlled new continuum form factor. The final bin has little phase space near zero recoil, so this comparison cannot measure the endpoint directly.
