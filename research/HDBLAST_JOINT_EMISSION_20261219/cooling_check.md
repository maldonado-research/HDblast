# Independent cooling check in the cutoff frequency

[Study](README.md) · [Cooling bound](cooling.md) · [Calculation](cooling_check.py)

The minimum scaled time is about **326.114** under the [conditional preparation targets](aggregate.md) with cooling and an integrated normal momentum constraint. At the allowed duration this requires $\epsilon X^2$ of at least about **8022.55**. This calculation checks the [cooling argument](cooling.md) by using the highest transmitted frequency at normal incidence as the integration variable.

## Change of variable

Here the angular slope and frequency have local notation and the positive-part integral has a different normalization. Write $x$ for the normal cutoff and $w$ for a mode frequency, both divided by the instantaneous temperature. Let $h=b/(a-b\delta)$, with $\delta=0.01$. For the solution here $a>b\delta>0$. The positive set in the cooling bound is
$$
 \frac{r(w)}{r(x)}-1-hD>0 .
$$
At fixed $w$ integrate the angle analytically as in the [continuum calculation](cone.md), using the upper limit $[r(w)/r(x)-1]/h$ on $D$. Denote the resulting integrals of $1,r(w),D$ over the selected modes by $F,S,M$ using the energy weight $dW$. Define
$$
 H(x)=\frac{S}{r(x)}-F-hM,\qquad
 H'(x)=-\frac{S r'(x)}{r(x)^2}>0.
$$
There is no moving-boundary term because the integrand vanishes at the switching surface. The ratio $r$ is decreasing. For the initial cutoff $x_0$, put $H_0=H(x_0)$. The dual equation gives $A(y)H(x)=H_0$ with $y=\Sigma_*-U$, so
$$
 z=1-y/\Sigma_*=(H_0/H)^{2/5},\qquad
 \frac{dy}{dx}=\frac{2\Sigma_* z}{5}\frac{H'}{H}.
$$
Thus only three unknowns remain. Solve for $x_0$, the final cutoff $x_1$ and $h$ by enforcing
$$
 A(L)H(x_1)=H_0,\quad
 \int_{x_0}^{x_1}\frac{F}{S}\frac{dy}{dx}\,dx=q_F,\quad
 \int_{x_0}^{x_1}\frac{M}{S}\frac{dy}{dx}\,dx=\delta q_F
$$
with $L=q_F+V_{\min}$. Recover the multipliers as $a=(1+\delta h)/H_0$, $b=h/H_0$, $p(y)=1/[r(x)H_0]$. For this ideal filter $S>F$ throughout, so the store grows. Integrating $d\tau=dy/(A S)$ gives the primal time. The lower bound is $\int_0^L p(y)\,dy-aq_F$.

## Numerical check

Run **python3 -IB cooling_check.py** with NumPy, SciPy and [cone.py](cone.py) in the same directory. Solving gives $x_0\simeq1.735740816$, $x_1\simeq2.727986528$, $h\simeq15.78554014$. The endpoint values of $p$ are about 84,008 and 94,413, both below $a\simeq148{,}050$, with $b\simeq2{,}018{,}433$. The two time estimates agree at 326.11375491.

The calculation doubles Gauss–Legendre order from 16 to 32 both in the cutoff and within each frequency panel of [cone.py](cone.py). The maximum relative change in the parameters, time, scale and endpoint diagnostics was below $10^{-10}$. At each order the relative errors in the endpoint equation, path length, total energy, total momentum deficit and agreement between primal and dual time were below $10^{-10}$. These floating-point comparisons provide no rigorous error enclosure.

| State | $S/F$ | Mean deficit $M/F$ | $J/J_*$ at the limiting scale |
|---|---:|---:|---:|
| Initial | 1.91826 | 0.98584% | 0.94140 |
| Final | 1.71750 | 1.01545% | 0.91360 |

The final mean deficit exceeds 1%. The ideal optimizer therefore relies on averaging the momentum loss over the interval. For another check, inserting the same endpoint states into the [radial source law](../HDBLAST_SOURCE_PRESSURE_20261219/material.md) gives $J/J_*=1$ initially and about **0.19457** at the end. Here that law would require $J=\Sigma(g-8\Sigma)-6(A_{\rm e}-2e\Sigma)V/e$ with $A_{\rm e}=\sqrt{1+e^2}$. This disagreement rules out identifying the optimizer with that radial history. See the [force test](junction.md) for the corresponding oblique junction and its stronger bound.
