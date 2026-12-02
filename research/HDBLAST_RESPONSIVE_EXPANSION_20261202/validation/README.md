# Which stresses change the radius?

The particle simulation evolves a radius, an expansion rate and a bulk mass. We reconstructed the radius a second way, using the history of energy density and pressure. This separates three contributions to the difference between the kinetic calculation and the fluid parent. One comes from the gravitational pull of matter and its pressure on the shell. A second term is quadratic in the shell matter and comes from its junction to five-dimensional gravity. The third comes from the pressure applied across the shell by the surrounding electromagnetic field. [Numerical records](results.json) · [Analysis and analytic controls](check.py)

With the finest radial mesh, 16,384 particle tracks and 8,192 time steps, the main contributions at the common endpoint were as follows. Entries are **percentage points of radius change** relative to the fluid history. A positive contribution increases the radius.

| Contribution | Original launch | 0.1% stronger launch |
|---|---:|---:|
| Shell energy minus three times its pressure | +0.0001201 | −0.00000330 |
| Shell term quadratic in energy and pressure | −0.0021358 | −0.00002835 |
| Bulk pressure across the shell | +0.0833664 | −0.00013421 |
| **Directly measured net radius change** | **+0.0813507** | **−0.00016590** |

On the original launch most of the positive contribution came from **lower outgoing wave pressure** on the kinetic history. The pressure of the outward wave contributed +0.0833695 percentage points. The incoming wave and magnetic field gave −0.0000359 and +0.0000329, respectively. Normal pressure is $N=|I|^2+|O|^2-|B|^2/2$, with inward and outward characteristic vectors $I,O$, and magnetic field $B$. The signed flux $\Phi=|I|^2-|O|^2$ gives an independent way to recover the two squared wave amplitudes using $N$ and $B$. The calculation concerns normal stresses exerted by radiation at the shell. Following reflected waves on a perturbed exterior geometry would require evolving the exterior fields.

The directly measured corresponding endpoint changes in $H$ were +0.86009% and −0.001178%. The response in the stronger-launch case is sensitive to the initial mass convention. With the mass held fixed, some of the observed change comes from the different initial expansion rate. The table uses matched initial radius and expansion rate. Frozen kinetic stresses predicted radius changes of +0.0812922% and −0.00016203% on the finest runs. Letting the subsequent stresses respond slightly shifted both predictions.

## A pressure-only radius equation

Let $a$ be the radius, $H=\dot a/a$, $e$ and $p$ the shell energy density and spatially averaged pressure, $N$ the bulk normal pressure, $\Phi$ the inward flux and $\mu$ the mass at the shell. In parent units the acceleration equation reads

$$
\dot H+H^2=(1+e)(1-2e-3p)-1-\mu/a^4-2N.
$$

Subtract the Friedmann constraint $H^2+a^{-2}=e(2+e)+\mu/a^4$. With $s=a^2$ and $q=(e-3p)-e(e+3p)-2N$, this gives

$$
s''=2q(t)s-2.
$$

The constant $-2$ comes from the positive intrinsic spatial curvature in this model. This equation is linear in $s$ when the measured stress history is supplied. The underlying model remains nonlinear because particles and fields respond to the radius. Direct integration from the measured initial $a,H$ uses the shell pressure and normal pressure, independent of the evolved bulk mass or signed inward flux.

For a second consistency check let $F=H^2+a^{-2}-e(2+e)-\mu/a^4$. Define $A$ as the acceleration equation's left side minus right side, $S=\dot e+3H(e+p)-2\Phi$ as the total energy continuity defect, and $M=\dot\mu+4a^4[HN+(1+e)\Phi]$ as the mass-law defect. Differentiating $F$ with $\dot a=aH$ gives

$$
\frac{d}{dt}(a^2F)=a^2[2HA-2(1+e)S-M/a^4].
$$

Internal energy transfers between parents, daughters and fields must cancel in $S$. The equation also predicts how a mismatch in the initial Friedmann constraint propagates. When only $F$ is nonzero, the acceleration law gives $s''=2(q+F)s-2$. The numeric records include the radius reconstruction both with and without this correction.

## Attributing a change over time

Use subscript 0 for the fluid parent and 1 for the kinetic solution. The Green function $G_0(t,u)$ for the parent operator obeys $\partial_t^2G_0=2q_0G_0$ for $t\ge u$, with $G_0(u,u)=0$ and $\partial_tG_0(u,u)=1$. Subtraction gives the exact forcing $2s_1(q_1-q_0)$. With initial states matched the result is

$$
s_1(t)-s_0(t)=2\int_{t_0}^t G_0(t,u)s_1(u)
\big[\Delta(e-3p)-\Delta\{e(e+3p)\}-2\Delta N\big]du.
$$

For an alternative initial mass with a different initial $H$, we add the homogeneous response from that change. We integrate one forced equation per term. Summing the solutions and dividing by $a_0(a_1+a_0)$ gives the fractional change in the radius. The records also give the contribution of each term to $\Delta H/H_0$. These are signed contributions from the specified histories. Changing a physical interaction can affect several terms at once.

On the interpolated parent histories $q_0\le0$. Set $\omega^2=\max(-2q_0)$. Comparison with a constant-frequency oscillator and free motion gives $\sin(\omega(t-u))/\omega\le G_0(t,u)\le t-u$ up to a lag shorter than $\pi/\omega$. One way to see the lower inequality is to set $g=\sin(\omega(t-u))/\omega$. The derivative of $G_0'g-G_0g'$ is $(2q_0+\omega^2)G_0g\ge0$ while both solutions are positive. With $G_0/g\to1$ just after $u$, this prevents an earlier zero and gives $G_0\ge g$. Concavity of $G_0$ then gives the upper inequality. Each record reports a lower bound for $G_0/(t-u)$ throughout the finite interval. The ratio has a continuous limit of one at zero lag.

For the parent, the gas, neutral rest content and shell fields reconstruct its pressure algebraically. The neutral scalar on the released potential plateau contributes equal energy density and pressure in its kinetic term, while its massive parent population has zero pressure. We check the resulting $q_0$ against $\dot H+2H^2+a^{-2}$ on the original high-cadence fluid history. For a fixed-radius kinetic run, integration with the recorded stress instead gives a first estimate of what that stress history alone would do to the radius. Its difference from the live trajectory measures the effect of updating the subsequent stresses and the numerical evolution.

## Analytic controls

- With constant vacuum density $e$, pressure $-e$, zero normal pressure, and nonzero constant bulk mass, the solution satisfies $s''=4e(2+e)s-2$. The independent hyperbolic-function solution and the Friedmann constraint check the normalization and sign of the squared-radius equation.
- With ordinary radiation $e=E/s^2$, $p=e/3$, and zero normal pressure or flux, the Friedmann equation gives $s'=2\sqrt{2E+\mu-s+E^2/s^2}$ on the expanding branch. We integrate the reciprocal of this speed to get the flight time, invert it at the chosen sample times, then reconstruct the trajectory from its pressure. Doubling the number of intervals repeatedly reduces the leading sampling error by about four.
- A separate integration uses a changing equation of state and nonzero normal pressure and flux. Starting deliberately off the constraint, the numerical evolution preserves $a^2F$ to within $2\times10^{-13}$ in the model's units. It checks the conservation identity away from $F=0$.
