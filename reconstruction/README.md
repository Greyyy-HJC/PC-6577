# PC-6577 · Reconstructing the shape from BESIII

**The experiment constrains the vector shape well through the middle of the decay region. A point value at zero recoil still requires a shape assumption.** We fit the four partial-width spectra and the two muon angular-asymmetry spectra in [BESIII, arXiv:2607.23945v1](https://arxiv.org/pdf/2607.23945v1). No lattice form-factor values, coefficient priors or CKM input enter the fit.

Let $s=q^2$ in GeV squared, $F_+(s)=f_+(s)/f_+(0)$ and $F_0(s)=f_0(s)/f_+(0)$. Both equal one at zero. The table reports the vector shape. The local error conditions on the reference parametrization. The sensitivity range runs from the smallest mean minus one local error to the largest mean plus one local error across ten fits. It carries no assigned coverage probability.

| $s$ | Reference $F_+$ | Local error | Range across fits with errors |
|---|---:|---:|---:|
| 0.9 | 1.3776 | 0.0111 | 1.353–1.394 |
| 1.8 | 2.0465 | 0.0151 | 2.019–2.093 |
| 2.4 | 2.9507 | 0.0316 | 2.886–2.993 |
| 2.7 | 3.7885 | 0.0904 | 3.620–3.944 |
| 2.97652, physical neutral endpoint | 5.1375 | 0.2744 | 4.632–6.788 |
| 2.99239, common comparison endpoint | 5.2443 | 0.2927 | 4.705–7.119 |

The last row extrapolates slightly beyond the retained data. [band.csv](band.csv) contains both shapes and both ranges. [fits.json](fits.json) provides the full parameter covariances and the reference shape covariance in vector-then-scalar order on the listed anchors. The output grid is highly correlated.

![Experimental shape reconstruction and endpoint alternatives](reconstruction.png)

## What can be read more directly from the bins?

In the electron modes, neglect the helicity-suppressed scalar contribution and divide each partial width by its integrated vector phase-space weight. The square root, divided by its counterpart in bin 1, estimates a **ratio of weighted root-mean-square form factors**. It avoids a choice of polynomial degree or resonance factor. For neutral D the ratios are $3.108\pm0.072$ in bin 9 and $4.007\pm0.187$ in bin 10. Each is a bin average relative to the first bin. Neither is a value at a bin center or at zero recoil. [bin_rms.csv](bin_rms.csv) retains the finite electron mass in the vector weight and gives the two charge channels separately. The RMS covariance in the JSON includes the shared denominators.

## Fit and data choices

[fit.py](fit.py) uses the physical kinematic weights of [the rate analysis](../experiment/README.md), including the scalar term and lepton masses. We retain all ten neutral-D bins and nine charged-D bins per spectrum. The omitted charged bin extends to 3.00913, beyond the shared endpoint $s_* = 2.99239209$. The angular data use the same selection. This gives 38 rates and 19 muon asymmetries. Four free positive rate normalizations absorb all constant factors within each mode. We assume shared isospin-limit shapes, Standard Model helicities and no extra momentum-dependent electromagnetic corrections.

Write $x=z(s,0)/z(s_*,0)$ with $z(s,0)=(\sqrt{t_+-s}-\sqrt{t_+})/(\sqrt{t_+-s}+\sqrt{t_+})$ and $t_+=(1.86483+0.1349768)^2$. Fit each shape as
$$
F_j(s)=\frac{1+\sum_{i=1}^{n_j} c_{ji} x^i}{1-P_j s}.
$$
The reference uses a cubic vector numerator and a linear scalar numerator. This gives the vector curvature freedom while allowing one independent scalar slope. Our nominal denominator choices $P_+=1/2.00685^2$ and $P_0=1/2.30^2$ follow the masses in [FNAL/MILC Table XII](https://arxiv.org/pdf/2212.12648v2). They are assumptions. Alternative fits remove both denominators, vary the vector degree from two to five and the scalar degree from one to three, or impose equal electron and muon normalizations for each charge. No coefficient-size, sign or monotonicity restrictions are imposed. [run.py](run.py) minimizes the correlated squared residuals. Coefficients are ordered vector first, scalar second, followed by the logarithms of the rate scales.

**Angular convention.** We use [Table 7 and Eqs. (28)–(32)](https://arxiv.org/pdf/2607.23945v1#page=17), with forward defined along the direction opposite to the D in the dilepton rest frame. For $c=\cos\theta_W$ and $r=m_\mu^2/s$, contraction of the leptonic tensor with $H^\mu=(H_t,0,0,-H_0)$ gives the angular dependence
$$
(1-c^2)H_0^2 + r(H_t-cH_0)^2 .
$$
The forward-minus-backward interference is therefore negative for positive amplitudes. Eq. (29) as printed has the opposite sign with the helicities of Eq. (6). We use the angular definition, consistent with the negative theoretical muon curves in Fig. 8. Isospin factors cancel. Each predicted asymmetry is a ratio of integrated forward-minus-backward and total rates. Direct hemisphere integration verifies the convention implemented in the code. Omitting all asymmetries gives $F_+(2.4)=2.9564$ and $F_+(2.7)=3.7975$. Using just the two electron spectra gives 2.9752 and 3.8226.

**Covariance.** Rates use Tables 5, A.3, A.5 and A.6, projecting the full systematic correlation to positive semidefinite form as explained in the [covariance audit](../experiment/README.md). Asymmetries use the two within-mode blocks of A.11 and A.12 scaled with Table 7 errors. [extract_afb.py](extract_afb.py) reads these values directly from the versioned TeX source into [afb.json](afb.json). The published joint objective in Sec. VIII adds rate and asymmetry blocks. We follow that approximation since their full cross-covariance is unavailable. For a sensitivity check we correlate corresponding whitened muon rate and asymmetry residuals with $\rho=\pm0.5$ using the two Cholesky factors. This moves $F_+(2.4)$ to 2.9361 or 2.9546. These two examples do not span every possible correlation.

## Checks and limits

* The reference fit has $\chi^2=46.29$ for 49 nominal degrees of freedom. Local covariance uses the inverse whitened Jacobian information matrix. [bootstrap.csv](bootstrap.csv) gives sampling quantiles from 500 Gaussian pseudo-experiments at the fitted reference parameters. For $F_+(2.4)$ the 16th and 84th percentiles are 2.918 and 2.980. These check the local scale conditional on this model.
* Holding out all nine retained observables above 2.4 gives a reference prediction distance of 4.55 in squared-error units. If $C=V_{ht}V_{tt}^{-1}$ for held and training rows, the residual is $r_h-Cr_t$. Its covariance is $V_{hh}-CV_{th}+(J_h-CJ_t)\,\mathrm{Cov}(\hat\theta_t)(J_h-CJ_t)^T$ at first order. The fifth-degree vector fit with nominal poles gives 69.97, a warning about unstable extrapolation. We keep it in the sensitivity range to show that instability.
* For a closure test only, generate noiseless observables from each published lattice fit and refit the shapes. At 2.4 and 2.7 the reference recovers both normalized vector inputs within 0.0022 in absolute units. The largest neutral-endpoint bias of these two examples is 0.017. These smooth examples cannot test arbitrarily sharp structure.
* **Scalar inference is weak.** At 2.4 the reference returns $F_0=1.45\pm1.11$. The scalar fit can change sign at high $s$ when extra terms are included. With cubic numerators in both channels, changing the starting scalar slope yields neutral-endpoint values near +4.35 and −2.91 separated by less than one unit of χ². A sign or positivity prior would materially affect that inference. The scalar columns should be used as sensitivity diagnostics.

## Why the endpoint remains ambiguous

The right panel adds $\pm1.5[x(s)/x(s_{D^0})]^{32}$ to the reference vector shape. This preserves its normalization and moves the neutral endpoint by exactly 1.5. The joint squared distance between the two predictions being compared, each alternative versus the reference, is below 0.112 in the retained data covariance. [endpoint.csv](endpoint.csv) gives the degree dependence.

The effect also survives restoring the charged last bin. For this check alone we continue the analytic reference by 0.017 GeV squared to cover that bin. Add
$$
\delta F_+(s)=a\,[1-(x(s)-1)^2]^N.
$$
It vanishes at zero, equals $a$ at the common endpoint and tends to zero at every other point in the full decay region. For any fixed finite $a$ the change is bounded, so dominated convergence sends every bin-integrated rate and angular numerator back to its reference value. All denominators remain positive in the limit. With $a=\pm1.5$ and $N=1024$, the joint squared distance for **40 widths and 20 muon asymmetries** is below 0.00952. See [all_bins_endpoint.csv](all_bins_endpoint.csv). The distance compares two predictions in the data covariance, without refitting, and is distinct from the change in fit χ² against the observed sample.

These constructions test identifiability from finitely many integrals under analyticity alone. They allow very large higher-order coefficients. A quantitative dispersive norm bound or other QCD shape constraints could exclude them. No claim is made that these extreme examples represent physically likely QCD solutions.

## Reproduction

The scripts use the parent [requirements](../requirements.txt), [rate inputs](../experiment/besiii.json) and the included angular data. Run from this directory.

```sh
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
python -B run.py > results.txt
python -B validate.py >> results.txt
python -B plot.py
```

The optional command `python -B extract_afb.py` refreshes the angular inputs from arXiv. It verifies the TeX hash against the rate archive. [Results](results.txt) and the [UTC log](log.md) record the checks.
