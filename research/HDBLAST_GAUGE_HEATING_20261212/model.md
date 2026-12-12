# How the pulse, field and radiation interact

## An explicit change of matter model

In the [earlier heat study](../HDBLAST_HEAT_RESPONSE_20261212/README.md) the strength of the steady response was specified independently of the radiation density. Here it vanishes as the bath cools. We compare two fixed source vibrations called mixtures 0 and 1. Each calculation has one homogeneous closed receiving shell, with identical emitting shells on its two sides in five dimensions. The emitters start excited. Their motion, outgoing flux, return signal and gravity are evolved together up to a common cut. This is the resistive [autonomous switch](../HDBLAST_AUTONOMOUS_SWITCH_20261212/) with negative launch sign, controller energy 0.01 and comparison ray at donor time 1.25 times the switch target.

The wall field and radiation start at zero. [launch.py](launch.py) reuses the [receiver patch](../HDBLAST_HEAT_RESPONSE_20261212/receiver.patch) and relaxes one input check to allow zero response coupling. Thus the intermediate amplitude and wall radiation remain exactly zero during arrival. The output called `heat` in the launch record belongs to the donor. The receiver still has the signed port power $j^2-(j-bu)^2$ for incident amplitude $j$. Counting $j^2$ again as an independent source of heat would violate the budget.

We assume a change at the comparison cut after emission ends. This choice separates the effect of an existing plasma from its origin. Let $v$ be the receiver field speed just before the cut. Make the instantaneous substitution

$$
u_i=v\sqrt{1-\delta},\qquad r_i=\delta v^2/2 .
$$

This preserves the material density $e$ and the junction at fixed geometry, while changing pressure. It assumes uniform rapid conversion and equilibration. It does not follow from a calculated interaction. An abrupt switch of the coupling would itself need an energy balance. The [vacuum calculation](vacuum.md) tests the distinct possibility that the coupling was present and unscreened throughout arrival.

## Proper time after the cut

Use $t=\tau/L$ measured from the cut, $a$ in units of $L$, $H=\dot a/a$, gap mass $\mu$, field $\Phi=\sqrt6 M_4\phi$ and $u=\dot\phi$. Densities are in units $6M_4^2/L^2$. Use the [original potential and port](../HDBLAST_RETURN_FEEDBACK_20261212/post/check.py). The barrier has height 0.01272 at field 0.0012. A shoulder of width 0.00003 joins it to the quadratic descent. Between the cut and the first crest, friction competes with the speed needed to climb the barrier. After the crest, slowing the field can preserve potential energy that helps the shell expand.

$$
e=V+u^2/2+r,\quad p=-V+u^2/2+r/3,\quad
\ell=b^2u^2,\quad \gamma=K r^{3/4},
$$

$$
\dot u=-V'-(3H+b^2+\gamma)u,\qquad
\dot r=\gamma u^2-4Hr,\qquad
\dot e=-3H(e+p)-\ell ,
$$

$$
\dot\mu=2a^4(1+e-H)\ell,\qquad
\dot H=a^{-2}-2\mu/a^4-(1+e)(3u^2+4r)-\ell,
\qquad H^2=e(2+e)+\mu/a^4-a^{-2}.
$$

The field's thermal loss appears exactly once as bath gain. Leakage $\ell$ goes into the bulk. These equations assume the post-cut boundary law continues, with no new incoming power. A turn requires $H$ to cross from negative to positive. If $a^2\le 2\mu$ during contraction, $\dot H\le0$, and decreasing $a$ and nondecreasing $\mu$ keep the inequality true. We stop there. For the density exclusion used in [weak.md](weak.md), set $C_b=e(2+e)-1/(4\mu)$. Before that radius boundary,

$$
\dot C_b=-6H(1+e)(e+p)+2\ell\left[\frac{a^4(1+e-H)}{4\mu^2}-(1+e)\right]\ge0.
$$

Since $H^2=C_b+\mu(a^{-2}-1/(2\mu))^2$, a positive $C_b$ in contraction also prevents a turn.

## What the thermal law can do

Use the coefficient and conventions in [field_range.md](field_range.md). A deconfined pure SU(3) gas with two transverse polarizations for each of eight colors gives the idealized $g=16$. We choose constant $\kappa=10^{-5}$ in $\gamma=L\kappa T^3/f^2$. The separate vacuum test uses $\alpha=0.05$. These parameters are illustrative. There is no matching calculation relating the two across temperature. The code checks the sampled bias and $T/f$. Small values leave open whether there is a sufficiently rapid relaxation time, weak coupling at the relevant scale, or a valid effective theory over the whole field range. There is no noise, plasma mass, confinement transition, chiral charge or temperature correction to the potential in this evolution.

At $r=0$, $r^{3/4}$ is continuous but its derivative diverges. A solution can remain exactly cold forever. It can also remain cold up to any chosen $t_s$ on a regular interval, then evolve with $w=r^{1/4}$ starting at zero and

$$
\dot w=K u^2/4-Hw.
$$

Raising $w$ to the fourth power pastes continuously differentiable solutions of the original equations even when $u(t_s)\ne0$. Extending the $w$ equation automatically through zero would select one onset without physical justification. The [bias bound](field_range.md) excludes continuous thermal startup under controlled linear response. The two unseeded controls use the cold solution. A nonthermal stage could supply a positive seed.

## Numerical checks

[plasma.py](plasma.py) integrates with DOP853. Instead of subtracting nearly equal terms at a turn, evolve $\theta=\operatorname{asinh}(aH)$, $\ln a$, $\ln\mu$, $\phi,u,w$. Put $m=\mu/a^4$, $P=\sqrt{e(2+e)+m}$. Then $H=P\tanh\theta$ and

$$
\dot\theta=\frac{e(2+e)-m-(1+e)(3u^2+4r)-\ell}{P}.
$$

Track the independent residual $\ln(aP)-\ln\cosh\theta$ and exterior condition $1+a^{-2}-m>0$. Restart at the crest, shoulder and turn. Stop at a failed first climb, a contracting radius boundary, recollapse, or time 5000. A first climb failure alone says nothing about subsequent attempts. The default transport correction sets $\mu=a^4[H^2+a^{-2}-e(2+e)]$ at fixed $H$. A second integration holds the transported mass fixed and uses the negative junction root for $H$.

| Check against 16,384-step pulse with mass correction | Cases | Largest absolute event time change | Largest absolute change in $\ln Q$ where defined |
|---|---:|---:|---:|
| 8,192-step pulse | 82 | 0.000289 | 0.00000570 |
| Correct initial $H$ instead | 82 | 0.000958 | 0.0000174 |
| Halve max time steps and tighten tolerances | 82 | 0.0000000318 | 0.00000000184 |

The entries round up. All three checks preserve every outcome and pass label. For 2,048, 4,096, 8,192 and 16,384 steps the largest reported launch error in the `max_error` group drops from $2.99\times10^{-5}$ to $5.02\times10^{-6}$, $9.31\times10^{-7}$ and $1.94\times10^{-7}$ or less. The largest absolute log junction residual after the cut in the primary set is below $3.4\times10^{-11}$.

[checkthermal.py](checkthermal.py) reimplements the potential and port and uses implicit Radau integration in $a,H,\mu,\phi,u,r$ to the first turn, radius boundary or failed climb. Sixteen selected cases agree in event times within $3.41\times10^{-8}$. Maximum absolute errors in its integrated energy, gap mass, weighted heating, fourth-root and Friedmann identities are below $9.0\times10^{-13}$ in these units. This check shares the numerical input and does not independently integrate late expansion. The rational comparisons in [weak.md](weak.md) and [ascent.md](ascent.md) bound post-cut solutions given initial intervals. Neither the resolution tests nor these proofs rigorously enclose the original continuum pulse.

## How much expansion counts?

At 5000 require a positive expansion rate after a turn, $r/e\ge0.99$, and enough visible entropy for the [earlier curvature example](../HDBLAST_HEAT_RESPONSE_20261212/scales.md). Use $Q=a r^{1/4}$ and suppose a fraction $\xi$ of the bath energy converts instantaneously into visible particles at that time with energy and entropy counts both $g_v$. With no further visible entropy production the condition for $|\Omega_{K,0}|\le0.005$ is

$$
\ln Q\ge34.957009+\frac{1}{12}\ln\frac{106.75}{g_v}
+\frac12\ln\frac{50\,\mu\mathrm m}{L}-\frac14\ln\xi .
$$

This follows from $T_v\propto(\xi/g_v)^{1/4} r^{1/4}/\sqrt{L}$ and $a_0^{\rm phys}=La(T_v/T_0)(g_v/g_{s0})^{1/3}$. Use $M_4=2.435\times10^{18}$ GeV, $T_0=2.7255$ K, $g_{s0}=3.91$ and $H_0=67.4$ km/s/Mpc. No extrapolation of the thermal equations to today is implied. The 59 expanding solutions have radiation shares above 0.9999999 and $m/[e(2+e)]<5.2\times10^{-17}$ at this endpoint. There is no proof of permanent radiation domination.

| Trial $g_v$ | $L$ in micrometers | $\xi$ | Cases meeting all three cuts |
|---:|---:|---:|---:|
| 106.75 | 50 | 1 | 41 |
| 86.25 | 50 | 1 | 41 |
| 86.25 | 50 | 0.9 | 41 |
| 86.25 | 10 | 1 | 35 |
| 86.25 | 1 | 1 | 24 |

The first row gives visible temperatures from 17.56 to 25.66 GeV. The inherited 106.75 is high at these temperatures. The second row is a five-flavor ideal-gas illustration. Changing the physical length here keeps dimensionless trajectories fixed and would require rematching the coupling. These sensitivity checks vary the entropy conversion alone. A residual dark bath, changing particle masses, scalar relics, nucleosynthesis and later matter content require a thermal history. The threshold is a size comparison, without a data likelihood or a calculated visible-sector interaction.
