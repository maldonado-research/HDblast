# How quickly can the cold particles load the scalar potential?

In the calibrated run the incoming pulse lasts about 0.00843 on the receiver clock. The field needs **more than 0.01410** from first arrival to reach the chosen crest on any contracting trajectory that subsequently turns around. The delay is necessary even if the field could use the entire incoming energy as soon as it began climbing. Including the finite mass coupling raises the lower bound to **0.01503** for a nonnegative field history. The center solution takes about 0.01924. Energy already on the shell therefore continues to drive the field after the last incoming ray. [Simulation data](../field/results.json) · [Numerical bounds](results.json)

## Matter and gravity

The cold species has density $B=mn$, pressure zero and particle mass $m(\phi)>0$. Its logarithmic mass slope is $c=-d\ln m/d\phi$, equal to $\kappa$ on the loaded side through the crest. Let $u=\dot\phi$, $r$ be radiation density, and $F$ the total power density absorbed from both sides. Dots denote receiver proper time. The assumed particle number equation $\dot n+3Hn=F/m-\lambda n$ deposits the absorbed energy as rest mass and removes particles at proper rate $\lambda$. With scalar damping $\gamma$, the homogeneous transfer equations are

$$
\dot B=F-(3H+\lambda+cu)B,\qquad
\dot u=cB-V'-(3H+\gamma)u,\qquad
\dot r=\lambda B+\gamma u^2-4Hr .
$$

This assumes cold production, with energy from particle decay and scalar damping assigned to radiation. For nonnegative flux and rates, $B$ and $r$ stay nonnegative. Take $V\ge0$ and an initially empty receiver with $V(0)=0$. The total material density and pressure above tension are $e=B+r+u^2/2+V$ and $p=r/3+u^2/2-V$. Multiplication by $u$ in the scalar equation makes the terms $cuB$ cancel in the total energy. The equations give

$$
\dot e=F-3H(e+p),\qquad e+p=B+4r/3+u^2\ge0.
$$

Thus the receiver satisfies the null energy condition. With the same tuned, spherical geometry the equations read

$$
H^2=e(2+e)+\mu/a^4-a^{-2},\qquad
\dot H=a^{-2}-2\mu/a^4-(1+e)(3B+4r+3u^2)-F.
$$

They preserve the earlier obstruction to turnaround for a stationary pressureless source with nonnegative interior mass. The current example uses an outward launch. [Source restriction and clock conventions](https://github.com/maldonado-research/HDblast/blob/71be2a9212ba8e768ce116c7927e2b8a8465d7f1/research/HDBLAST_SOURCE_MOTION_TURNAROUND_20261210/rest/README.md)

## A lower bound from the slope of the potential

Suppose a first turnaround occurs after crossing the crest. Its radius satisfies $a_b^2\ge 2\mu_b$ by $\dot H_b\ge0$. The donor mass parameter decreases during emission and remains constant afterward. For the calibrated launch $\mu\ge m_*=9.39$, rounded down from the measured final gap mass. At a turnaround the constraint implies $e_b(2+e_b)=a_b^{-2}-\mu_b/a_b^4\le 1/(4m_*)$. Until then the shell contracts, so $\dot e\ge0$ and $e\le E=\sqrt{1+1/(4m_*)}-1$. Here $E$ is a density ceiling.

Put $x=\phi/d$ on the ascent to the crest at field value $d$ and take $V=A f(x)$, $f(x)=x^2(3-2x)$ for $0\le x\le1$. From $u^2/2\le E-V$, the first passage time $T$ obeys

$$
T\ge \frac{d}{\sqrt{2E}}\int_0^1 \frac{dx}{\sqrt{1-(A/E)f(x)}} .
$$

A reversal only adds time. The speed-only bound $d/\sqrt{2E}=0.007379$ omits the expense of climbing. The integral is about 1.912 at $d=0.0012$ and $A=0.01272$, placing first passage beyond the pulse duration.

## The residual energy of the pump

For the stronger test assume $0\le\phi\le d$ through first passage. Consider the energy injected during one small interval at time $s$. At a later time $t$ the portion still cold, after removing the common compression factor $(a_s/a_t)^3$, is proportional to

$$
\exp[-\kappa(\phi_t-\phi_s)-\lambda(t-s)].
$$

A fraction decaying at time $z$ contributes radiation with the same factor evaluated at $z$, multiplied by $\lambda\,dz$ and with an extra compression factor $a_z/a_t\ge1$. Up to the first time $t$ that the field reaches $x d$, each mass ratio is at least $\exp(-\kappa d x)$. The survival and decay weights add to one. The scalar damping contribution to radiation is separately at least $\gamma (d x)^2/t$ by Cauchy–Schwarz when time starts at first light. Thus

$$
B_t+r_t\ge e^{-\kappa d x}\int_0^t F_s (a_s/a_t)^3 ds + \gamma (d x)^2/t .
$$

Since $0\le e+p\le2e$ during contraction, $e_t\le\int_0^t F_s(a_s/a_t)^6 ds$. Taking $C\le(a_t/a_0)^3$ over the ascent gives $B_t+r_t\ge C e_t e^{-\kappa d x}$ even after dropping the damping term. A conservative choice for successful trajectories is $C=(\sqrt{2m_*}/a_0)^3$. The speed bound at each first passage is now

$$
u_t^2/(2E)\le 1-(A/E)f(x)-C e^{-D x},\qquad D=\kappa d .
$$

Use the expression on the right under the square root in the transit integral. This first-passage argument also permits intermediate backtracking. Apply the speed bound to the running maximum of the field, which advances only at a new maximum. With $\kappa=5500$ the new integral is about 2.038. A negative right-hand side at any intermediate point precludes the crossing.

## Can this reproduce the earlier prescribed split by the last ray?

For this separate comparison use each earlier, pre-decay fluid state as an exact target at time $T$, take $E=e_T$, and require a cubic crest as high as the target potential to have been reached by $T$. The field begins at zero. For the coupling bound it stays nonnegative through passage. Use $C=(a_T/a_0)^3$. The following necessary limits allow any nonnegative luminosity history with those endpoint data.

| Earlier target | Largest width allowed by the potential-only bound, rounded up | Necessary lower bound on $\kappa$, rounded down |
| --- | ---: | ---: |
| Compact, about 80% potential | 0.00007331 | 53,000 |
| Calibrated, about 98% potential | 0.0006474 | 9,200 |

The current $d=0.0012$ and $\kappa=5500$ fail that early target. The scalar model instead reaches its own crest later. The earlier free quadratic field exclusion concerns a fixed harmonic potential after switch-off at the two registered states. The current model changes the shape, permits continuing work from the cold species and couples the field to radiation. [Earlier scalar test](https://github.com/maldonado-research/HDblast/blob/71be2a9212ba8e768ce116c7927e2b8a8465d7f1/research/HDBLAST_SOURCE_MOTION_TURNAROUND_20261210/scalar/README.md)

To reproduce the coupling screen, call the stronger transit integral $I(D)$. The crest requires $D\ge D_0=\ln[C/(1-A/E)]$. Thus $\kappa\ge D I(D)/(T\sqrt{2E})$ for the actual unknown $D$. The script bounds this product from below for all widths. For $D\ge4D_0$ it uses $I\ge1$. On each of 500 subintervals of $[D_0,4D_0]$, use the lower endpoint for the prefactor and the upper endpoint for $D$ in the speed allowance. In each field bin the smallest potential cost is at the left end and the smallest residual cost is at the right end. Their combination bounds the speed from above. Nonpositive upper allowances on an entire bin exclude that range of $D$. The remaining lower sums use 1,000 field bins. The fixed-width transit checks use 8,192 bins and compare with adaptive quadrature. The inequalities are analytic and the numerical evaluations use floating point. [Reproduction code](check.py)
