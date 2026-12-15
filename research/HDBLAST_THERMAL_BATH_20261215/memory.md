# How fast must the imposed force decorrelate?

At a decay rate equal to the expansion rate, a stationary exponential force yields **52.66% to 57.47%** of the white-noise contribution to curvature power across the eight primary examples. Recovering 99% of that contribution takes a rate between **15.75 and 39.00** times the expansion rate, depending on the example. A force that begins with zero amplitude can have an even smaller effect.

These numbers isolate the temporal covariance of one imposed force. We retain the backgrounds, temperatures, initial perturbations and response equations of the [scalar power study](../HDBLAST_SCALAR_POWER_20261214/method.md). We neither refit the lengths nor replace the original thermal degrees of freedom with those of a holographic bath. A microscopic model would generally have to change the dissipative response along with the noise via fluctuation–dissipation, and could also correlate the force with the initial perturbations. For example, a classical stationary bath with an exponentially decaying friction kernel can give this noise spectrum while the friction itself acquires frequency dependence. The test leaves that second effect out.

## A frequency average at fixed response

Use the original pivot, starting at $\kappa/H=5$ and reading out at $\kappa/H=.001$. Let $H_*$ denote the expansion rate at $\kappa/H=1$. Use reverse time $s=H_*(t_f-t)$, duration $D=H_*(t_f-t_i)$ and the adjoint $y$ of the original equations. Remove a common factor $g/(6\pi^2\ell^{3/2})$ from all driven powers. The real response to unit white noise is then

$$
 f(s)=\sqrt{\frac{\kappa^3\theta(w)}{H_*}}\,(y_P-u y_{D_r}),\qquad
 V_\infty=\int_0^D f^2\,ds .
$$

Extend $f$ by zero outside the interval. The same force still enters the field and fluid with opposite energy transfer. For a constant physical decay rate $\lambda$ set $b=\lambda/H_{*,\rm phys}$. Compare white noise with a stationary Ornstein–Uhlenbeck process of covariance $K_b(s)=b e^{-b|s|}/2$. This fixes the integrated covariance to one. With $\hat f(\omega)=\int f(s)e^{-i\omega s}ds$ we obtain

$$
 \frac{V_b}{V_\infty}=
 \frac{\int_{-\infty}^{\infty}|\hat f(\omega)|^2\,b^2/(b^2+\omega^2)\,d\omega}
 {\int_{-\infty}^{\infty}|\hat f(\omega)|^2\,d\omega}.
$$

This is Parseval's identity applied to the covariance convolution. At fixed nonzero square-integrable $f$, the weight increases strictly with $b$ at every nonzero frequency. Dominated convergence gives limits zero and one. Thus every specified fraction between them has exactly one stationary rate in this family. This argument does not hold in general if changing the rate changes $f$.

## The starting boundary matters

For numerical work define $Y'=b(f-Y)$ in reverse time, $Y(0)=0$. Splitting the covariance integral into two triangles gives $V_b=\int_0^D fY\,ds$. Integrating $Y Y'$ yields the exact identities

$$
 V_b=\int_0^D Y^2\,ds+\frac{Y(D)^2}{2b},\qquad
 V_\infty-V_b=\int_0^D(f-Y)^2\,ds+\frac{Y(D)^2}{2b}.
$$

Initializing the force at zero at $t_i$ removes the stationary starting variance. Its covariance loses $b e^{-b(2D-s-s')}/2$, so the driven power loses exactly $Y(D)^2/(2b)$. We assume independence from the initial scalar and fluid state in both calculations.

Here $f(0)=0$ because the readout has no direct projection on the kick. With a bounded derivative inside the interval, $|f-Y|\le\sup|f'|/b$ follows by integrating the filter equation. Thus

$$
 1-\frac{V_b}{V_\infty}=\frac{f(D)^2}{2V_\infty b}+O(b^{-2}).
$$

The finite starting time can generate a first-order correction even when the frequency weight at each fixed $\omega$ differs from unity only at second order. The coefficient in the [table](memory.csv) rises from about .0033 at $g=.10$ to .341 at $g=.30$. A sharp start contributes appreciably to the higher rate needed in the latter case.

## Numerical checks and interpretation

| Rate in units of $H_{*,\rm phys}$ | Force at the start | Driven power relative to white |
|---|---|---:|
| 0.25 | Stationary | 19.88%–22.07% |
| 1 | Stationary | 52.66%–57.47% |
| 1 | Zero | 28.76%–42.10% |
| 10 | Stationary | 95.09%–97.73% |
| 100 | Stationary | 99.64%–99.97% |
| $T_*/H_{*,\rm phys}$ | Stationary | 97.80%–99.89% |

The last row sets the rate to the pivot temperature in natural units, holding it fixed over time. This benchmark has no general microscopic justification. Even a large $T_*/H_{*,\rm phys}$ does not determine a relaxation rate. The test at 0.25 is a check on slow forcing, with the same original temperatures and classical normalization. A cool bath could require a quantum treatment.

The [code](memory.py) integrates the backward response in spatially flat gauge. It applies the exact exponential recurrence to the linear interpolant on 32,768 segments. Halving the resolution tests the ratios and the 99% rate to relative tolerance $10^{-6}$. The white normalization is checked against the archived driven power. For $b=.25$ and $10$ a forward calculation in Newtonian gauge evolves the state covariance and the cross covariance with a stationary force of variance $b/2$. Both this comparison and the white check require relative agreement within $10^{-7}$.

The columns beginning with “rate” give stationary ratios except for “rate99”, which gives the 99% threshold in units of the expansion rate. “empty1” and “emptyT” start the force at zero. “edge” is the first-order coefficient above. “kick_share” is the fraction of original total power contributed by the random exchange. To include the unchanged initial covariance, multiply the driven fractional loss by that share. At the trial thermal rate, “totalT” is **98.61% to 99.91%** of original total power.
