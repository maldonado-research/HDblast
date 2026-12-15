# Can the same charged bath support the fluctuations and keep the drag constant?

**Within a restricted equilibrium model the two requirements conflict on every one of the 48 archived calibrations.** The test compares two moments. At the reference wavelength, a fluctuation of charge relative to energy requires a minimum squared charge $t=q^2$. Later, maintaining a fixed drag puts an upper bound on that same initial charge. The bounds do not overlap.

## Combining two necessary conditions

Assume the bath accounts for all of the added radiation, carries charge as in [the leading thermal equations](bath.md), and has fixed $F_\phi$, $r_J$ and $C$. At the pivot use the local steady approximation, the classical scalar velocity variance and the [single source for energy and charge](charge.md). Require the equilibrium covariance to be maintained instantaneously in a comoving cell. In particular there is no independent charge diffusion or additional stochastic source. Even granting arbitrary correlations with the scalar, the covariance must remain positive. Thus

$$
 Q_*\ge Q_{\min}(t_*)=\frac{(1-t_*)^2}{12t_*(1+t_*)}
 \quad\Longrightarrow\quad
 t_*\ge t_{\rm lo}=\frac{1}{1+6Q_*+\sqrt{24Q_*+36Q_*^2}} .
$$

For the second condition take the [persistence law](persistence.md), where $G(t)=t/(1+2t)^{3/2}$ is strictly increasing for $0<t<1$. At a later slice $b$ the same drag coefficient and density history require

$$
 G(t_*)=\frac{H_b\sqrt{w_b}}{H_*\sqrt{w_*}} G(t_b)
 \le \frac{H_b\sqrt{w_b}}{H_*\sqrt{w_*}} G(1)
 \equiv G(t_{\rm hi}).
$$

The ratios here are below one. If $t_{\rm hi}<t_{\rm lo}$, no charge in this model meets both requirements. This two-time argument grants the full formal charge range at the later time and does not prescribe the trajectory in between. The charge-one endpoint only supplies an upper envelope. The high-temperature expansion can fail sooner.

## How much variance evolution is missing?

Let $S=\delta n/n-3\delta\rho/(4\rho)$ and $Y=\delta\dot\Phi/\dot\Phi$. Define $\mathcal I$ as the extra net rate in the equation for $\mathrm{Var}(S)$ beyond the one-source equation at the pivot. Hold the target covariance and its local equilibrium time derivative fixed. The required rate satisfies

$$
 \frac{\mathcal I}{3H_{\rm phys}\mathrm{Var}(S)}
 =1+\frac{2\mathrm{Cov}(S,Y)}{\mathrm{Var}(S)}
 \ge 1-\sqrt{\frac{Q_*}{Q_{\min}(t_{\rm hi})}} .
$$

The inequality uses Cauchy–Schwarz, the [cell variances](charge.md), and monotonic decrease of $Q_{\min}$. This is a lower bound on a **net variance rate** under these assumptions. It is neither a missing fraction of the observed curvature power nor a prescription for adding independent noise. Extra drift and correlations matter. A process already in detailed balance with its equilibrium covariance can have zero net effect there.

## Numerical test

Evaluate the histories 10 and 5 e-folds before the end of accelerated expansion. Each group includes twelve rows with closely related input histories. They are repeated tests of assumptions, not independent observations.

| Drag | Minimum $t_*$ at the pivot | Maximum $t_*$ from 10 remaining | Required rate fraction at 10 | At 5 |
|---:|---:|---:|---:|---:|
| .01 | .4994–.5000 | .1878–.1885 | .663–.664 | .740–.741 |
| .03 | .3247–.3252 | .1553–.1558 | .483–.484 | .617–.618 |
| .10 | .1483–.1484 | .0825–.0827 | .327–.328 | .554–.555 |
| .30 | .0425–.0427 | .0296–.0297 | .180–.183 | .503–.506 |

[All 96 evaluations](transport.csv) include $\epsilon=-\dot H/H^2$ at the later time and the energy supply $gu^2/(Hw)$ at both times. The later $\epsilon$ is .052–.092 at 10 remaining. The pivot supply differs from the exact steady value 4 by less than .009. The steady substitution is a diagnostic. These checks give no error bound on omitted time dependence of the susceptibilities, departure from a local thermal state, finite-temperature corrections or gravity outside the four-dimensional approximation. The minimal and thermal labels locate the pivot in the prior fits. Both are subjected here to the same **hypothetical** test of thermal covariance.

The test can be evaded by changing the assumptions. [Evolving the exchange law](evolve.md) is one example. Another is to compute charge transport and non-equilibrium covariance directly. [Nishii, Noumi and Sano](https://arxiv.org/abs/2611.35959) describe a framework for evolving a fluctuating thermal environment with chemical potentials and sound. It gives a concrete alternative to specifying one random force by hand.
