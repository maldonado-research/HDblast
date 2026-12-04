# Can pointlike triggers anywhere in the bulk reach enough shell volume?

At radius 120 the shell is expanding rapidly and nearly all its energy is stored in the plateau. As long as most of the plateau survives, the shell leaves little time for a signal to reach distant angular positions. We let the available travel time increase as the maximum reachable area grows. This yields a stronger lower bound than holding the surviving vacuum fixed at one intermediate fraction.

## Propagation in the surrounding space

Assume a static, spherically symmetric five-dimensional exterior with AdS length one and metric

$$
ds^2=-f(r)dT^2+dr^2/f(r)+r^2d\Omega_3^2,\qquad f(r)=1+r^2-\mu/r^2 .
$$

The nonnegative mass $\mu$ stays fixed at the inherited endpoint value. Count $M$ causally independent pointlike initiations at or after the static time at which the shell reaches $a_0$. They may be on either side of its radius in this comparison spacetime. Each event may initiate any causal sequence of secondary signals. A common earlier event could cause many of these late initiations. Covering the sphere on this model is a necessary geometric test for heating it.

For any future causal path in the regular static exterior, $dT^2\ge dr^2/f^2+r^2d\Omega_3^2/f$. Replacing $f$ with the larger $1+r^2$ reduces optical path length. In pure anti-de Sitter space $\rho=\arctan r$ gives the unit hemisphere metric $d\rho^2+\sin^2\rho\,d\Omega_3^2$. Let $T$ now denote elapsed static time since $a_0$. A point whose direction differs from the source by angle $\theta$ has hemisphere distance $d$ satisfying $\cos d=\cos\rho_s\cos\rho+\sin\rho_s\sin\rho\cos\theta$. At $T<\rho_0=\arctan a_0$, points on the opposite angular hemisphere cannot be reached. Optimizing over source radius using Cauchy–Schwarz yields $\sin\rho\sin\theta\le\sin T$. Since $a\ge a_0$ during the expansion of interest, every source's projection lies inside a cap of radius

$$
B(T)=\arcsin[\sin T/\sin\rho_0],\qquad
C(B)=[B-\sin B\cos B]/\pi .
$$

Here $C$ is the volume fraction inside a cap of the unit three-sphere. Rays may bend, cross the shell, relay through other events or reflect off a passive boundary. The shortest-path bound still applies. A center at $r=0$ has no preferred angle and cannot reach the shell in this time. At every earlier instant the same cap bound holds, and the cap grows with $T$. Hence the fraction $F$ of shell volume ever reached from the $M$ points is at most $M C(B(T))$. This deliberately allows overlap to count more than once.

## Time available while the plateau still carries energy

Assume a single spherical expansion rate determined by the mean non-tension density $e$. Unreached fluid retains the full initial plateau $V_0$ per proper volume. All other contributions are nonnegative. Then $e\ge w(T)=V_0[1-M C(B(T))]$ up to the times we test. The shell constraint and clock obey

$$
H^2=e(2+e)-a^{-2}+\mu/a^4,\qquad dT/da=(1+e)/(f(a)H).
$$

Set $z=1/a_0-1/a$. On all four expanding starts $a_0^2>\mu$, hence $f(a)/a^2\ge1$. For $a\ge a_0$, the constraint gives $H/(1+e)\ge \sqrt{1-(1+a_0^{-2})/(1+w)^2}$. The square root stays positive up to all the targets in the table. A regular initially expanding branch therefore cannot turn before the clock interval used in the test. If $M C(B(T_*))=q$, reaching converted fraction $q$ requires surviving at least to $T_*$. Integrating the inverse-radius equation gives the necessary inequality

$$
 a_0\int_0^{T_*}\frac{\sqrt{w(T)[2+w(T)]-a_0^{-2}}}{1+w(T)}\,dT < 1
$$

at any **finite** arrival radius. A larger $M$ reduces both $T_*$ and the integrand at any common positive time. If a count fails, every smaller count fails, even if the smaller count's putative crossing would occur outside the clock domain. Passing this inequality leaves an open possibility. It supplies neither a placement of the sources nor an energy-transfer law.

| Coverage target at or after radius 120 | Smallest site count passing this inequality across the four states |
|---|---:|
| Half the shell | 279,505 |
| Enough volume to release 93.23% of $V_0$ | 411,560 |
| Enough volume to release 99.08% of $V_0$ | 417,561 |

Three states require one more site in each row. Counts in the last two rows use each state's full-precision energy target. The energy calculation for those rows assumes no imported heat, $p_R=R/3$ and nonnegative enthalpy of the other sectors. A radiation fraction of at least half over $N$ e-folds requires losing a fraction at least $1-\tfrac12(e_0/V_0)e^{-2N}$ of the initial potential. If only activated regions can release it, their volume must be at least this fraction, even with perfect conversion. The first row only needs the geometric and residual-density assumptions. [Energy-budget derivation](../../HDBLAST_PLATEAU_ENERGY_RELEASE_20261204/budget/) · [Full results](results.json)

The calculation locates each continuous threshold by adaptive quadrature, then brackets the integrals at the two adjacent whole counts by right and left rectangular sums of the decreasing integrand. Successive refinements resolve which side of one the integral lies on. An independent high-precision calculation gives 279504.84512919 for the eightfold center half-volume threshold; the three other half-volume counts also agree. Counts refer to this start radius and these assumptions. A distributed source already active before that time, a time-dependent bulk metric, or regions expanding at different rates require separate calculations. [Code](check.py) · [Earlier shell-confined comparison](../../HDBLAST_PLATEAU_ENERGY_RELEASE_20261204/survival/)
