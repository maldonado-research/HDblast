# How long can a fit at one time last?

[The temperature test](hierarchy.md) allows $X_*=10$ for the strongest drag and an independently normalized sector. A separate question is whether one sector can maintain that fit along the expanding history. **Even allowing the charge to adjust freely, the leading equations fail this test by 48 e-folds after the pivot** for both primary $g=.30$ backgrounds at $X_*=10$.

## A bound on the duration of constant drag

Use [the leading charged bath relations](bath.md) as instantaneous algebraic laws. Hold $C$, $F_\phi$, $r_J$, $g$, $L$ and the sector's fraction of the radiation energy fixed along each trajectory. We allow $t=q^2$ and the temperature to evolve. Eliminating the surface gravity $\kappa_h$ from the density and drag gives, in physical units,

$$
 \frac{\gamma_b}{H_{\rm phys}}
 =\frac{6\sqrt 6\,\sqrt{C\rho}}{(r_J F_\phi)^2}\,G(t),
 \qquad G(t)=\frac{t}{(1+2t)^{3/2}}.
$$

Here $\rho$ is the sector's physical energy density and $\gamma_b=g/L$. At fixed parameters, $H\sqrt{w}\,G(t)$ must be constant. The derivative $G'(t)=(1-t)/(1+2t)^{5/2}$ is positive up to the outer horizon limit $t=1$. The largest possible $G$ is therefore bounded by $G(1)=1/(3\sqrt 3)$. For any later time, define

$$
 {\cal R}=\frac{H\sqrt w}{H_*\sqrt{w_*}}\frac{G(1)}{G(t_*)}.
$$

If $\mathcal R<1$, no $0<t<1$ can sustain the same drag and energy history in this approximation. The bound does not require a choice of charge evolution equation. Enforcing that equation could further restrict the trajectories.

There is a second warning before the formal limit. At fixed $C$, the leading density equation gives

$$
 \frac{X}{X_*}=\frac{H_*}{H}\left(\frac{w}{w_*}\right)^{1/4}
 \frac{1-t}{1-t_*}\left(\frac{1+2t_*}{1+2t}\right)^{1/4}.
$$

As $t$ approaches one at finite $H,w>0$, $X$ tends to zero. The expansion parameter $\alpha=1/(2\pi X)$ grows and the high-temperature approximation loses validity. The equality $\mathcal R=1$ is an upper limit on continuing these **leading formulas**. It does not predict a physical singularity or the time of a real phase transition.

## Two tests using the archived pivot

Use pulse 0, match 7 and the two [primary fits](../HDBLAST_SCALAR_POWER_20261214/calibration.csv) with $g=.30$ and starting ratio 5. Use the previously fitted lengths to locate the pivot. We are testing the capacity to supply the required background drag at a different sector temperature. We do not assume that the old fluctuation amplitudes survive at that temperature.

At $X_*=10$, $\eta=r_J=1$, $k_s/F_\phi\le1$ and $\kappa_h/k_s\le b=.1$, the [coupling bound](hierarchy.md) requires

$$
 f(t_*)\ge\frac{X_*^2}{b}\sqrt{\frac{2Q_*}{3J_*}}.
$$

The lower root on the increasing branch gives the smallest possible $t_*$. This maximizes $\mathcal R$ at every subsequent time. Both roots used below pass the additional gravity cut $k_s/M_{5s}\le.1$. We also test the interior example $q_*=1/3$.

| Pivot calibration | $t_*$ | $\mathcal R$ after 48 e-folds | E-folds to formal limit | E-folds then left to end | $\epsilon$ there |
|---|---:|---:|---:|---:|---:|
| Minimal, lowest charge | .03246 | .7421 | 45.79 | 10.65 | .0859 |
| Minimal, $q_*=1/3$ | .11111 | .2665 | 31.66 | 24.78 | .0357 |
| Thermal, lowest charge | .02778 | .8518 | 46.89 | 9.52 | .0960 |
| Thermal, $q_*=1/3$ | .11111 | .2654 | 31.64 | 24.77 | .0357 |

The [four calculations](persistence.csv) evaluate the ratio at 48 e-folds directly. [The solver](persistence.py) also brackets an equality between the pivot and the end of accelerated expansion if the endpoint value **G_end** is below one. **G_crossed** records that endpoint test. **G_remaining** counts the e-folds left at the bracketed equality and **G_eps** reports $-\dot H/H^2$ there. When the endpoint test does not force a crossing, the code records zero remaining and the end value of $\epsilon$. This procedure does not assume global monotonicity, certify the first crossing or prove persistence when the endpoint passes.

The same diagnostic applies at a recalibrated pivot by using its own $t_*$ and pivot time. A switch to another radiation sector, a temperature-dependent drag, a varying coupling scale, or a departure from the instantaneous approximation would require a different time evolution.
