# A sudden release on a closed shell

The four expanding simulations in the preceding study stopped at radius $a_0\simeq120$. Their energy was almost entirely the constant plateau $V=0.111$. Here a postulated instantaneous event converts a fraction $f$ of that potential into a radiation fluid at the recorded endpoint. This supplies an exact control for the finite-rate calculation. The mechanism and timescale for making such radiation, and its subsequent thermalization, require separate physics. [Endpoint data](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json) · [Finite-rate calculation](../dynamics/)

## What is held fixed

After the release, set $x=a_0/a$, $L=(1-f)V$, $r=fV+\rho_{\rm sheet,0}$, $d=\rho_{\chi,0}$ and $k=\dot\phi_0^2/2$. We retain the neutral matter as dust, the free scalar kinetic term as stiff matter, and the tiny pre-existing sheet energy as separately redshifting radiation-like stress. Radiation majority means that the two radiation-like terms together exceed all remaining non-tension shell energy. The bulk contribution to the expansion is kept distinct from the shell energy. The archived geometry has nonzero bulk mass flux. This control freezes its mass $\mu$ and turns off subsequent energy exchange with the collar. The release preserves total shell energy and the expansion rate across its starting instant.

With $c=a_0^{-2}$ and $u=\mu/a_0^4$, the subsequent densities and constraint are

$$
e=L+d x^3+r x^4+k x^6,\qquad
p=-L+\tfrac13r x^4+k x^6,\qquad
H^2=e(2+e)+u x^4-c x^2.
$$

Initially $\ddot a/a=e(2+e)-(1+e)(3d+4r+6k)-u$. On the finest center trajectory converting 47.50225% marks the change to deceleration, while radiation begins in the majority for conversion beyond 50.00000066%. Releasing 49% therefore decelerates the shell with radiation still in the minority.

## A ceiling for every prompt release fraction

At any expanding state with radiation in the majority, $e<2r x^4$ and $r\le r_{\max}=V+\rho_{\rm sheet,0}$. Positive $H^2$ then requires

$$
x^2\,[4r_{\max}(1+r_{\max}x^4)+u] > c .
$$

The left-hand side increases strictly with $x$. Its equality root bounds the largest radius the shell can reach while radiation is still in the majority. For all four endpoints, **any sudden release at their recorded radius permits fewer than 4.38153 e-folds of radiation-dominated expansion** in this closure. One e-fold means growth in radius by a factor of $e$ (Euler's number). A release distributed over the later expansion has a different dilution history.

| Fraction released at the finest center endpoint | E-folds spent expanding with radiation in the majority | First limit on that interval |
|---|---:|---|
| 51% | 0.010001 | Other shell energy catches up |
| 90% | 0.549306 | Other shell energy catches up |
| 99% | 1.148780 | Other shell energy catches up |
| 99.99% | 2.302560 | Other shell energy catches up |
| All of the plateau | 4.034953 | Shell reaches maximum radius |
| Retain $1.001$ times the critical density below | 4.381277 | Other shell energy catches up |

For the last example the shell initially releases about 99.99999755% of the plateau. It comes within 0.000251 e-folds of the all-fractions ceiling. Complete conversion produces a shorter interval because the closed shell turns around first. The table counts only the growing branch.

There is a quantitative test for an evolving bulk mass. Suppose the same Friedmann relation continues to hold, and no later input increases the radiation-like density above $r_{\max}(a_0/a)^4$. For continued expansion with radiation in the shell majority, the bulk would have to satisfy

$$
\mu(a)>a^2-4a_0^4 r_{\max}\,[1+r_{\max}(a_0/a)^4].
$$

At five e-folds after the prompt release this requires $\mu>2.25\times10^8$ in the model's mass units at every tested starting state. The four starting values lie between 0.380 and 0.537. This necessary mass follows by inserting the radiation upper bound into the same constraint at the requested radius. The required growth, any energy delivered separately to the shell, and regularity of the surrounding bulk would need to be established by a five-dimensional evolution.

## Why a tiny remainder changes the fate of the expansion

Define $G(x)=H^2/x^2$. Its curvature term is the constant $-c$. For $L>0$ all other terms have positive coefficients and powers consisting of $x^{-2}$ or positive integer powers. Thus $G$ is strictly convex for $x>0$, diverges as $x\to0$, and is positive at $x=1$. The minimum on $0<x\le1$ determines whether the expanding shell encounters a first zero. At fixed $x<1$, increasing $L$ raises $e$ by $(1-x^4)dL$ and strictly raises $G$. A unique critical value separates the family for these endpoints. If $L=0$, $G$ increases from $-c$ to a positive initial value and has exactly one root on the expanding path.

At the finest center endpoint the critical retained fraction is $L_c/V=2.4462933\times10^{-8}$. The double root is at radius $9595.20$ in the formal fluid model. Retaining less leaves an accessible first root with $G'>0$ and $\ddot a/a=-x^3G'/2<0$. Above the critical value $H$ stays positive. At the double root the reduced fluid solution approaches a static radius in infinite proper time. The actual free spectator has nonzero momentum and would eventually drift out of its coupling interval on this ideal limiting solution. The critical curve classifies the density closure. Following the original shell field arbitrarily close to that curve requires checking its range.

For every tabulated example we did that check explicitly. While $0.03+6\times10^{-14}<\phi<0.36$, the spectator has $\dot\phi=\dot\phi_0 x^3$. Its total travel to any allowed $x_t\ge0$ is

$$
|\dot\phi_0|\int_{x_t}^1 \frac{x\,dx}{\sqrt{G(x)}} .
$$

For a positive minimum $G_{\min}$ this is at most $|\dot\phi_0|/(2\sqrt{G_{\min}})$. For a simple turnaround at $x_t$, convexity gives $G(x)\ge G'(x_t)(x-x_t)$. The resulting integral is elementary. In the nearly optimal example the spectator displacement on the entire expanding branch is bounded by 0.000967 for the center runs and 0.000855 for the positive half-angle runs. Even the smallest available field distance in those directions is over 0.0147. These checks concern the homogeneous closure and its imposed release. They do not establish future regularity of a five-dimensional bulk with evolving mass and flux.

## Independent time integration

For full conversion we separately evolve $y=(a/a_0)^2$ in proper time. Its equations imply $\dot y^2=4y^2 H^2$ and $\ddot y=2\,d(y^2 H^2)/dy$. The latter gives a regular event at zero velocity. The finest center run turns around at $a=6784.83343$ after 6783.74442 model time units. In all four cases the time-domain maximum radius differs from the polynomial root by less than $10^{-10}$ in relative terms. [Reproduction code](check.py) · [Full numerical output for all four endpoints](results.json)
