# A sharp energy-transfer bound for any positive pulse at the benchmark

Let each of the two identical sources radiate a rest-energy fraction $f$ into the gap toward the receiver. Denote the energy actually absorbed from the two beams, in the receiver’s local frame per unit comoving solid angle, by $D$. During the regular exterior part of the matched model,

$$
D\le E_0g_0(2f-f^2)=0.32603255\,(2f-f^2).
$$

Here $E_0=0.97811515$ is the initial energy of each source. The total emitted energy is $2E_0 f$. The initial frequency ratio is $g_0=0.33332737$. This gives an efficiency ceiling $g_0(1-f/2)$ even when both faces absorb all incident radiation. In the short-pulse limit the inequality approaches equality for each fixed $0<f<1$. The calculation concerns integrated incident energy. Compression after absorption changes the local material energy on the shell. [Numerical constants and checks](native/results.json) · [Short-pulse comparison](independent/README.md)

## Assumptions and surfaces

The proof uses the admitted outermost source at rest, vacuum with zero mass inside it, a neutral outgoing radial null fluid in each gap, pressureless radiating source matter and the absorbing closed receiver with material pressure $p=e/3$. Use dimensionless AdS and critical-tension units. Let $s$ and $\tau$ denote source and receiver proper times. Let $R$ and $a$ be the source and receiver radii on one outgoing null slice, $v=dR/ds$, and $H=(da/d\tau)/a$. The argument stops at shell crossing, loss of timelike source matter or departure from the common untrapped exterior. The leading ray arrives at $a_1=1.78017652$, with $H<0$. The initial gap mass is 4. The source velocity obeys $v'<0$ and the receiver obeys $\ddot a/a=-\mu/a^4-2e-3e^2-F$ for total received power density $F\ge0$. Primes here denote derivatives with respect to $s$. [Gravitational equations and both clock conventions](finite/README.md)

Write $E=xE_0>0$, $P=-E'\ge0$, $\beta_i=\sqrt{1+R^2+v^2}$, $B_s=\beta_i+v-2E/R^2$, $B_w=a(1+e+H)$. These last two factors are positive in the exterior and determine the redshift and the separation of successive null cuts by

$$
g=\frac{B_s}{B_w}=\frac{ds}{d\tau},\qquad
D'=2Pg,\qquad (a^4e)'=2aPg,\qquad \mu'=-4P B_s .
$$

## Bounds on mass and redshift

The source equation gives
$$
(B_s/E)'=-R/E-2(\beta_i-v)/R^3<0 .
$$
Consequently $B_s\le B_{s0}x$ and $\mu\ge4-2E_0 B_{s0}(1-x^2)\ge m=3.17311250$. This also preserves contraction of the already contracting receiver. Each exterior radius is at least $h=1.16196624$, the positive root of $1+h^2-m/h^2=0$. Up to the first contact of the surfaces, $R<a\le a_1$ and $R\le R_0=1.27713013$.

Set $A_\mu(r)=r+\mu/r^3$. Differentiating the source junction and receiver field equations gives $B_s'=2EB_s/R^3-A_\mu(R)-B_s P/E$ and $dB_w/d\tau=(1-3e)B_w-A_\mu(a)$. Thus

$$
\frac{d}{ds}\log(g/x)
=\frac{2EB_s/R^3-(1-3e)B_w-[A_\mu(R)-A_\mu(a)]}{B_s}.
$$

The last difference is positive. For $\mu=m$ the function is decreasing up to $R_0$, convex on positive radii, and $A_m(R_0)-A_m(a_1)=0.45777>0$. Convexity bounds it on $[R,a_1]$ by its endpoint values. Increasing $\mu$ increases $A_\mu(R)-A_\mu(a)$ for $R<a$.

Initially $g/x=g_0$. As long as $g\le g_0x$, integrating the local energy ledger gives $a^4e\le a_1 E_0g_0(1-x^2)$. At a putative first upward crossing of the bound we would have

$$
3e+\frac{2Eg}{R^3}
\le \frac{3a_1E_0g_0}{h^4}(1-x^2)+\frac{2E_0g_0}{h^3}x^2
\le\max(0.955150,0.415634)<1 .
$$

The two displayed constants are rounded upward. The logarithmic derivative is then strictly negative. This holds initially as well, excluding an upward crossing. Integrating $D'=2Pg\le2Pg_0x$ proves the stated result. The margin is benchmark dependent. Recalibrating the launch requires checking these inequalities again.

## Sharpness and the gravitational contribution of local radiation

Shrink the pulse duration at fixed emitted fraction below one. The radii stay at their initial null-cut values to leading order. The regular source rapidity relative to the interior static observer becomes $\ln x$, hence $B_s=B_{s0}x$. The sum $1+e+H$ at the receiver remains continuous across the limiting flash because the source terms in $\dot e$ and $\dot H$ cancel. Therefore $g=g_0x$ and the limiting received energy equals the bound. The independent finite-width checks take this limit from positive durations at fractions 0.5 and 0.9. The $f=1$ coefficient describes a supremum as remaining timelike rest energy approaches zero.

The Friedmann relation gives $H^2+a^{-2}=e^2+(2C+\mu)/a^4$, where $C=a^4e$. Combining the preceding bounds gives, on any admitted receiving cut,

$$
\frac{2C}{2C+\mu}\le
\frac{2a_1 E_0g_0}{2a_1 E_0g_0+4-2E_0B_{s0}}
=0.26783961\quad\text{(rounded upward).}
$$

This is the maximum share of local radiation in the **two terms proportional to the inverse fourth power of radius when the flux has ended**. It is also an upper bound on $2e/(H^2+a^{-2})$, since $e^2\ge0$. The gas constitutes all the modeled matter above tension on the receiver by assumption. The other term in this comparison, $\mu/a^4$, comes from the geometry of the bulk. If the emitter stops and the shell continues freely, $C$ and $\mu$ stay constant. No equilibrium temperature or fraction of thermalized particles follows from this bound.
