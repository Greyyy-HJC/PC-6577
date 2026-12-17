# Which part of the ETMC shape does the electron spectrum constrain?

**The measured spectrum requires additional curvature if the vector denominator stays at its published ETMC value.** The effect can be accommodated either by moving the effective pole parameter in the original family or by adding a numerator term. These options predict materially different endpoint slopes and values. The spectrum by itself cannot identify the microscopic source of a lattice bias.

## Data-only test

Take the two electron channels and the first nine bins per channel from [BESIII Table 5](https://arxiv.org/abs/2607.23945). Use the [same bin integration and covariance](README.md), with a separate normalization for each channel. No lattice prior enters the primary fit. Use the dimensionless shape of [ETMC Eqs. (68)–(69)](https://arxiv.org/abs/1706.03017) with an optional extra term

$$
\frac{f_+(s)}{f_+(0)}=\frac{1+b\,u(s)+d\,u(s)^2}{1-Ps},
\qquad u=(z-z_0)\,[1+(z+z_0)/2].
$$

The original family has $d=0$. The coefficient $b=c_+/f_+(0)$ is always free. The primary fit sets $f_0(s)/f_+(0)=1$ only in the electron-mass-suppressed term, including the equality at zero. Replacing that term by each published normalized scalar curve changes the fitted $P$ by less than $10^{-6}$ GeV$^{-2}$ and the minimum objective by less than 0.001. The search range $0\le P\le0.333$ GeV$^{-2}$ keeps the denominator positive through the common endpoint. No identification of an effective pole with a resonance is assumed.

| Model | $P$ in GeV$^{-2}$ | $b$ | $d$ | $\chi^2$ | Nominal dof | Extrapolated $f_+(s_*)/f_+(0)$ |
|---|---:|---:|---:|---:|---:|---:|
| ETMC central $P$, original numerator | 0.1314 | −3.825 | 0 | 86.729 | 15 | 3.800 |
| Floating $P$, original numerator | 0.2380 | −1.085 | 0 | 11.644 | 14 | 4.761 |
| $P=1/(2.00685\ {\rm GeV})^2$, original numerator | 0.2483 | −0.809 | 0 | 13.128 | 15 | 4.966 |
| ETMC central $P$, extended numerator | 0.1314 | −2.287 | 7.587 | 14.527 | 14 | 4.393 |

The first row holds $P$ exactly fixed. This is a different restriction from the [Gaussian lattice comparison](README.md), which allows $P$ to move together with all other coefficients and therefore gives 58.887. The predictions in the last column are conditional on the ansatz and the selected bins. In particular the floating-$P$ and extended-numerator fits both describe the data through $2.7$ GeV$^2$, yet extrapolate to endpoint ratios differing by 0.369. No common systematic uncertainty has been assigned to their extrapolations.

The floating-$P$ profile has $\Delta\chi^2\le1$ over $[0.22887,0.24652]$ GeV$^{-2}$ and $\Delta\chi^2\le3.84$ over $[0.21947,0.25415]$. The neutral and charged channels separately give 0.2445 and 0.2191. Projecting the published systematic correlation to a positive-semidefinite matrix gives 0.2380. Keeping only the diagonal systematic errors gives 0.2382. The first eight bins per channel give 0.2304 and the first seven give 0.2343. The horizontal variable and masses are as in the [parent reconstruction](../README.md). Isospin and electromagnetic shape corrections remain unmodeled.

Run `python pole.py` in this directory to reproduce [pole.json](pole.json). The code profiles the two linear rate scales, checks their positivity, uses three initial poles, repeats the primary fits with 128 instead of 64 quadrature nodes, and checks the fixed-ETMC-pole minimum against a separate scan and scalar minimization. The resulting profile ranges quantify sensitivity within the chosen family. They cannot be used to assign the large discrepancy to a fitted pole independently of the numerator.
