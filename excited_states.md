# What a single source–sink separation can hide

**A constructive test using [ETMC Fig. 1](https://arxiv.org/pdf/1706.03017v4).** The plotted spatial matrix element allows two examples with ground magnitudes $1.100P$ and $1.491P$, where $P$ is the reported plateau magnitude. Both curves pass within 0.30 of every displayed marginal error bar. Their predicted midpoint changes at a source–sink separation 0.4 fm longer are **6.0%** and **19.5%**. This establishes an ambiguity at the resolution of the plotted marginals under a specified family of effective time dependences. The time covariance is unavailable. No likelihood ratio, preferred excitation spectrum or continuum correction follows from this exercise.

![Two fits to the ETMC insertion-time data and predictions at increased separation](plateau.png)

## Input and kinematics

[ETMC Tables 1–3 and Eqs. (15)–(25)](https://arxiv.org/pdf/1706.03017v4) give source–sink separations $T/a=18,20,26$ with nominal $a=0.0885,0.0815,0.0619$ fm. Thus $T$ is about 1.59, 1.63 and 1.61 fm, respectively. Each gauge ensemble has **one** separation. Differences between ensembles also change the lattice spacing and masses. [FNAL/MILC Table I and Sec. III](https://arxiv.org/pdf/2212.12648v2) describe a different multi-separation calculation.

[plateau.py](plateau.py) reads the vector paths from the arXiv source file `plateau.pdf`. It checks the file hash, calibrates each panel against its major ticks, reads the error-bar centers, half-widths and red plateau central lines, then checks reflection about $t/a=13$. The [13 plotted times](plateau.csv) supply seven distinct distances $k=|t/a-13|$. The halves agree by reflection. We use one copy of each. The quoted fit window is $k\le2$. Coordinates are approximate graphical inputs, especially the last digits. For the spatial magnitude, $P\simeq0.04117$ and the midpoint is 0.04228. The point at $k=2$ is 5.3% below the midpoint and that at $k=6$ is 24.9% below. For the temporal component the analogous changes are 0.18% and 3.23%.

This is D20.48 at $M_D\simeq1.933$ GeV, $M_\pi\simeq0.254$ GeV, $\boldsymbol p_D=-\boldsymbol p_\pi$. Using $\theta=0.212$ gives $|\boldsymbol p|=2\pi\sqrt3\,\theta\hbar c/(48a)\simeq0.1532$ GeV and $s\simeq2.604$ GeV$^2$ with continuum dispersion. In this frame the spatial component of $p_D+p_\pi$ vanishes. The continuum decomposition gives

$$
|V_{\rm sp}|=\frac{2|\boldsymbol p|}{\sqrt3}|f_-|,\qquad
f_-=\frac{M_D^2-M_\pi^2}{s}(f_0-f_+) .
$$

For a scale to test, the ratio of the two **physical** reconstructions of $|f_+-f_0|$ at this $s$ is 1.4914. This motivates the larger example. It makes no prediction for a heavier-pion ensemble at finite $a$. This opposite-momentum observable also differs from the $D$-rest coefficient $S$ in the [endpoint decomposition](README.md). No correction is transferred between them.

## Two explicit witnesses

At fixed $T$ let the plotted magnitude follow $y_k=G-B\cosh(\Delta a k/\hbar c)$ with $B>0$. This form occurs for equal forward and backward transition terms proportional to $e^{-\Delta t}+e^{-\Delta(T-t)}$. It is an effective ansatz for the extracted magnitude. ETMC actually takes the square root of a double ratio. The full result need not have this form. The table uses $\hbar c=0.1973269804$ GeV fm.

| $G/P$ | $G$ | $B$ | $\Delta$ in GeV | Largest absolute residual in displayed errors | Predicted midpoint increase at $T+0.4$ fm |
|---:|---:|---:|---:|---:|---:|
| 1.100 | 0.0452915 | 0.0037513 | 1.0680 | 0.289 | 5.97% |
| 1.491 | 0.0614064 | 0.0196872 | 0.5270 | 0.219 | 19.53% |

For fixed $G,\Delta$, define $v_k=(G-y_k)/c_k$, $u_k=e_k/c_k$ with $c_k=\cosh(\Delta ak/\hbar c)$ and $e_k$ the displayed errors. The allowed intervals for $B$ at error multiplier $h$ are $[v_k-hu_k,v_k+hu_k]$. First intersection occurs at $h=\max_{ij}(v_i-v_j)/(u_i+u_j)$. [spectrum.py](spectrum.py) searches over $\Delta$, then checks the witnesses directly. To predict another separation, hold the transition coupling fixed so $B(T+\delta T)=B(T)\exp[-\Delta\delta T/(2\hbar c)]$. The fractional increase is $B(T)(1-\exp[-\Delta\delta T/(2\hbar c)])/(G-B(T))$.

## A sharp bound for a same-sign spectrum

The following stronger restriction does not assume a single state. Let the effective magnitude be

$$
y_k=G-\int_{\Delta_{\min}}^\infty
\cosh(\Delta ak/\hbar c)\,d\mu(\Delta),\qquad d\mu\ge0,\quad\Delta_{\min}>0.
$$

Let $l_i,u_i$ now denote lower and upper bounds on the actual values at point $i$. For $j>i$ the ratio $\cosh(jx)/\cosh(ix)$ increases for $x>0$ since the logarithmic derivative is $j\tanh(jx)-i\tanh(ix)>0$. Write $r_{ji}$ for the ratio at $x=a\Delta_{\min}/(\hbar c)$. Integrating gives $G-y_j\ge r_{ji}(G-y_i)$. Consequently

$$
G\le\min_{j>i}\left[u_i+\frac{u_i-l_j}{r_{ji}-1}\right].
$$

Sharpness requires a feasible spectrum reaching that value. At each threshold below [spectrum.json](spectrum.json) records the active pair and a single positive atom at the lower frequency that satisfies **every** interval. Increasing the frequency floor past that threshold excludes the larger example within this model. Lower floors allow the same atom.

| Retained times | Marginal half-width | Largest frequency floor allowing $G/P=1.4914$ |
|---|---:|---:|
| All seven distances | 1 displayed error | 0.660 GeV |
| All seven distances | 2 displayed errors | 0.825 GeV |
| $k\le4$ | 1 displayed error | 0.857 GeV |
| Published fit window, $k\le2$ | 1 displayed error | 1.471 GeV |

These are deterministic interval constraints. The one-bar case uses $i=2,j=6$ for the full window. At a floor of 0.70 GeV the allowed upward shift is at most 43.8%, falling to 22.2% at 1.00 GeV. Precision beyond the shown digits is not warranted by the graphical inputs. [plateau.json](plateau.json) contains the separate linear programs for one fixed gap in all three panels and windows.

**The frequency floor is an assumption on the extracted time dependence.** Transition weights can have either sign. Excited-to-excited terms can introduce small difference frequencies $|\Delta_D-\Delta_\pi|$. For equal gaps a term $C e^{-\Delta t} e^{-\Delta(T-t)}=C e^{-\Delta T}$ is constant in $t$, exactly degenerate with a ground shift at one $T$. Such terms, cancellations and nonlinear double-ratio effects evade the bound. The examples fit marginal intervals. A correlated analysis could distinguish them with the same mean values.

## A discriminating measurement

Repeat this momentum and ensemble with an additional even separation, for instance $T/a=32$ or 34, keeping interpolating operators and kinematics fixed. Both bracket $T+0.4$ fm. For a nominal 0.4 fm increase the two fractional predictions differ by 13.6 percentage points. A standard error below 4.5 percentage points on the correlated midpoint change would separate these **fixed examples** by about three standard errors before accounting for fit uncertainty.

A causal analysis needs the forward and reverse three-point functions and their denominators, two-point functions, momentum and mass metadata, and configuration-level or joint resampling data. Additional separations at several momenta and lattice spacings would let one fit the states jointly, check the scalar–vector Ward identity with cutoff terms, hold out one separation, and repeat the continuum extrapolation under common kinematic and pole conventions. The result must predict held-out time dependence and recover both form factors before it can explain the physical discrepancy.
