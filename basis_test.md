# How much of the disagreement can the fit form explain?

**The published ETMC functional family can approximate the two FNAL/MILC central curves to within 0.051% for the vector and 0.84% for the scalar.** This requires changing the fitted denominator parameters. Holding them at the ETMC central values gives a minimum worst-case relative error of **10.935%** across the two curves, even with a freely chosen common normalization. These are deterministic tests of the fit functions. They do not determine why the underlying analyses selected different parameters.

## Inputs and question

Use \(s=q^2\) in GeV squared, on the continuous interval from 0 to \(s_*=(1.86483-0.1349768)^2=2.99239209\). For each channel, let \(H(s)\) denote the corresponding [FNAL/MILC central curve](https://arxiv.org/pdf/2212.12648) from Eqs. (5.19), (5.23)–(5.24) and Tables X, XII–XIII. The [ETMC family](https://arxiv.org/pdf/1706.03017) in Eqs. (37)–(38), (68)–(69) and Tables 6–7 has the form

\[
h(s)=\frac{a+c\,u(s)}{1-Ps},\qquad
u(s)=[z(s,t_0)-z(0,t_0)]\left[1+\frac{z(s,t_0)+z(0,t_0)}2\right].
\]

Here \(z(s,t_0)=(\sqrt{t_+-s}-\sqrt{t_+-t_0})/(\sqrt{t_+-s}+\sqrt{t_+-t_0})\), \(t_+=(M+m)^2\), \(t_0=(M+m)(\sqrt M-\sqrt m)^2\) and \((M,m)=(1.86483,0.1349768)\) GeV. The intercept \(a\) represents \(f_+(0)=f_0(0)\). The channel-specific parameters \(P\) have units of inverse GeV squared. We measure error by \(\max_{0\le s\le s_*}|h(s)/H(s)-1|\).

## Free denominator parameters

With \(a=0.6300\), the FNAL/MILC normalization, [basis_test.py](basis_test.py) minimizes squared relative errors on 2,001 equally spaced points. We allow \(0\le P\le1/t_+\) so that the denominator stays positive throughout the decay interval.

| Channel | Trial \(c\) | Trial \(P\) | Continuous relative error bound |
|---|---:|---:|---:|
| Vector | −0.55259463 | 0.24641126 | <0.051% |
| Scalar | 0.84391446 | 0.24415546 | <0.84% |

These examples establish representability. They are unconstrained by ETMC's coefficient covariance. In particular the effective denominators need not correspond to physical resonance masses. The ability to mimic the other central curve says nothing about the statistical acceptability of these parameters in a refit of lattice data.

## Fixed denominator parameters

Fix \(P_+=0.1314\) and \(P_0=0.0342\), the ETMC central values. The following entries give the smallest possible maximum relative error in percent, rounded from matching lower and upper bounds. The corresponding parameters and full precision bounds are in [basis_test.json](basis_test.json).

| Allowed fit parameters | Vector | Scalar |
|---|---:|---:|
| Only \(c\), with \(a=0.6300\) | 13.28231% | 3.70681% |
| Independent \(a,c\) for each channel | 10.93496% | 3.01027% |

Allowing different intercepts in the second row relaxes the kinematic constraint. A joint fit with one shared \(a\) can also attain a worst error of **10.93496%** over both channels. The vector lower bound applies to the joint problem. A simultaneous upper bound follows by taking \(a=0.5611097832\), \(c_+=-3.2929710793\), \(c_0=-1.3529255044\) using the unrounded coefficients in the JSON. This scalar choice sets its relative endpoint error equal to its relative error at zero. It gives up some scalar accuracy to preserve the common intercept.

For comparison, simply minimizing squared errors at fixed \(P\) and \(a=0.6300\) gives endpoint errors of −21.02% and −6.49%. The minimax results allow the fit to distribute the error elsewhere in the interval.

### Lower bound from two or three points

Write \(D_i=(1-Ps_i)H(s_i)>0\), \(u_i=u(s_i)\), and \(r_i=(a+c u_i)/D_i-1\). Every weight vector \(w\ne0\) obeys
\[
\max_s |r(s)|\ge\frac{|w\cdot r|}{\sum_i |w_i|}.
\]
Choose weights that cancel the adjustable terms in the numerator.

* At fixed \(a\), use two points \((s_1,s_*)\) with \(w=(u_2/D_2,-u_1/D_1)\). Then \(w\cdot r=\sum_i w_i(a/D_i-1)\), independent of \(c\). The interior points used are about 1.48475 and 1.70820 for vector and scalar respectively.
* When \(a\) floats, use three points \((0,s_1,s_*)\) and cyclic weights \(w_i=D_i(u_{i+1}-u_{i+2})\). Then \(w\cdot r=-\sum_i w_i\), independent of both \(a\) and \(c\). The interior points are about 1.74516 and 1.95705.

Any interior point yields a lower bound. The numerical search for a good point only tightens it. In each case a trial curve is obtained by making the supported errors alternate in sign with common magnitude equal to the bound.

### Upper bound on the full interval

For any fixed trial parameters use \(x=-z(s,0)\), so \(s=4t_+x/(1+x)^2\) and \(z(s,t_0)=(z(0,t_0)-x)/(1-z(0,t_0)x)\). The relative error is now a rational function \(N(x)/D(x)\). On each of 128 subintervals in \(x\), split further at the interior support point where applicable, expand both polynomials in Bernstein bases of the same degree. If all denominator coefficients \(d_k\) are positive, the ratio is a convex combination of \(n_k/d_k\) with weights proportional to \(d_k B_k(x)\). The largest absolute coefficient ratio therefore bounds the error between sampled points.

The routine checks positivity and agreement of the fixed-parameter lower and upper bounds to within \(10^{-7}\) in fractional units. The algebra is exact. The reported values use ordinary floating-point arithmetic with rounding margins in the quoted percentages. An independent evaluation of both parameterizations on 150,001 points also reproduced every bound to numerical precision.

## Reproduction

Run `python -B basis_test.py` from this directory with NumPy and SciPy. The script uses [compare.py](compare.py) and [lattice.py](lattice.py) and regenerates [basis_test.json](basis_test.json). The entries `free` and `fixed_ETMC_P` retain the original least-squares comparisons. The `minimax` entries and `joint_fixed_P_shared_f0` give the support points, candidate parameters and continuous bounds.
