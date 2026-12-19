# Checking the joint constraint on the receiver clock

[Overview](README.md) · [Calculation](independent.py) · [Earlier pressure equations](../HDBLAST_SOURCE_PRESSURE_20261219/independent.md) · [Thermal assumptions](../HDBLAST_SOURCE_PRESSURE_20261219/entropy.md)

How fast would the emitter have to change its pressure to reproduce the earlier increase of about 5.68% in mean incident flux? The answer depends strongly on how much entropy can leave with the radiation.

## What the independent calculation tests

Keep the [earlier radial shell equations](../HDBLAST_LATE_RECEPTION_20261219/radial.md) and the [previous launch and receiver integrator](../HDBLAST_SOURCE_PRESSURE_20261219/independent.py). The independent variable is wall age $t$ since first light. The code traces the first inward signal to its return at wall age $s$ on the corresponding outward ray. The exposure opens at $t_1=3.671418026706$ and closes one unit later. The reference is uninterrupted maximum emission, whose mean two-face flux per area is about $8.39788543331\times10^{-7}$ in the model units. Ratios for flux, closing density and closing yield use that history at the same wall ages.

Write $u$ for emitter proper time, $P$ for the pressure rate limit, $J=-d\Sigma/du$ for power per emitter area and $T j_S\le C J$ for the upper bound on the outgoing entropy flux times material temperature. The $C$ used here is the dimensionless entropy allowance. In the previous code the variable named C is instead a geometric constant. With $p_e=\Sigma-2V$ and $V'\le(C-1)J$, the most rapid allowed pressure decrease obeys
$$
 p_e'=-\min(P,(2C-1)J),\qquad
 J=\frac{3b}{e}(p_e-p_0),\qquad
 \frac{du}{dt}=\frac{bz}{x}.
$$
Primes use $u$. Here $p_0$ is the zero-power floor, $e=1.8$, $b=\sqrt{1+e^2-\mu/e^2}$, $z$ is inverse wall radius, and $x$ is wall tension plus radiation density plus expansion rate. The thermal model is assumed only after first return.

Each trial follows this decrease until wall age $r$, then increases pressure at $P$ per emitter time until it meets $\Sigma$ and follows that cap. For the parameters tested, $P>J_*$ at return, and $J$ decreases on the descending segment. Indeed $V'=(\min(P,(2C-1)J)-J)/2\ge0$ since $J$ never exceeds the decreasing full-power limit on this late branch. The expression for $J'$ in the [entropy balance](../HDBLAST_SOURCE_PRESSURE_20261219/entropy.md) then gives $J'<0$. Thus the pressure limit can switch to the entropy limit at most once on descent. An event locates that crossing. On the entropy segment the program checks
$$
 p_e-p_a=(2C-1)(\Sigma-\Sigma_a)
$$
from its starting state $a$. The independent evolution of $x$ and comoving yield also checks the junction and accumulated heat minus work on the wall.

## Locating the turn

The pressure velocities before and after $r$ are the only differing components of the two velocity fields at the switch. For mean flux $I$ let $D$ be its derivative with respect to the starting pressure of the rising arc, holding the remaining state and turn time fixed. The derivative along the trial family is
$$
 \frac{dI}{dr}=-\left[P+\min(P,(2C-1)J(r))\right]\frac{b(r)z(r)}{x(r)}D .
$$
The code perturbs that starting pressure by $10^{-15}i$ and integrates the imaginary variation, as in the [previous derivative check](../HDBLAST_SOURCE_PRESSURE_20261219/independent.md). At the cap, both sides agree on all velocities except pressure, and the full-power evolution uses $p_e=\Sigma$ directly. Thus the timing shift of cap contact requires no correction to the other components. The code solves for a stationary turn and checks both nearby sides against real finite differences. A second root search varies one limit at a time to match the target ratio 1.0568242627433.

## Numerical results

Each row below matches that same mean in this family to the precision of the numerical calculation. The fraction at the turn is the smallest emitted fraction of the instantaneous cap. In the first six rows $C$ is fixed. In the last three $P$ is fixed.

| $P$ | $C$ | Turn age $r$ | Turn fraction | Opening fraction | Closing density ratio |
|---:|---:|---:|---:|---:|---:|
| 33.370220 | 4.2 | 3.647509 | 0.066402 | 0.990597 | 0.875773 |
| 6.143537 | 4.5 | 3.544878 | 0.060806 | 0.990530 | 0.875704 |
| 2.877419 | 5 | 3.410281 | 0.052921 | 0.990438 | 0.875609 |
| 1.660945 | 6 | 3.237537 | 0.040294 | 0.990297 | 0.875480 |
| 1.383668 | 8 | 3.153409 | 0.020564 | 0.990096 | 0.875422 |
| 1.313308 | 10 | 3.124798 | 0.010736 | 0.989998 | 0.875403 |
| 1.5 | 6.705277 | 3.193350 | 0.031817 | 0.990210 | 0.875449 |
| 2 | 5.508039 | 3.305509 | 0.046320 | 0.990363 | 0.875531 |
| 4 | 4.722546 | 3.480219 | 0.057099 | 0.990487 | 0.875659 |

The early part of the signal is a useful discriminator here. Across the first six histories, the emitted fraction at the turn differs by more than a factor of six. The opening fractions differ by less than 0.001. This concerns fractions of the changing source cap and presumes access to the model state. No detector precision or observed light curve is assumed.

With $C=2$, the stationary trials instead give

| $P$ | Mean ratio | Turn fraction | Closing density ratio |
|---:|---:|---:|---:|
| 1.5 | 1.029627 | 0.460530 | 0.944666 |
| 2 | 1.030356 | 0.448304 | 0.943140 |
| 4 | 1.031561 | 0.428637 | 0.940595 |

All three means lie below the [unrestricted pressure-rate ceiling](../HDBLAST_SOURCE_PRESSURE_20261219/channels.md) near 1.032916 for this entropy allowance.

Run **python3 -IB independent.py** with SciPy, NumPy and the adjacent source-pressure directory. Halving the maximum wall-time step from 0.125 to 0.0625 changed the displayed quantities by less than $3\times10^{-10}$. The roots and the nearby checks provide numerical evidence within the tested family. They alone cannot establish a global optimum, uniqueness of the turn, an exact threshold or a microscopic realization.
