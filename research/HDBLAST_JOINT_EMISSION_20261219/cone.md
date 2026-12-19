# Selecting frequency and angle together

[Study](README.md) · [Calculation](cone.py) · [Local entropy accounting](modes.md)

Free massless radiation can carry substantial energy in directions close to the outward normal. Can a passive source do that **and** lose a prescribed amount of entropy per emitted energy? In this local continuum example, demanding a temperature-weighted entropy ratio of 2 while keeping the mean normal momentum shortfall below or equal to 1% leaves at most about **0.00461%** of the unfiltered hemispheric power. Allowing the angular cone to vary with frequency transmits about 57% more power than the best fixed cone with an independent frequency cutoff.

The calculation is a local test of outgoing currents in **four spatial dimensions**. Oblique rays carry tangential stress and modify propagation. The result cannot be substituted directly into a radial Vaidya solution.

## Available modes

Work in the emitter rest frame in units with $c=\hbar=k_B=1$. Take $N$ independent real massless bosonic species with thermal occupation $n(x)=1/(\exp x-1)$, $x=\omega/T$, at zero chemical potential. Use a locally planar surface and a continuous distribution of directions on the outward hemisphere. At angle $\theta$ from the normal, put $v=\sin\theta$, $D(v)=1-\sqrt{1-v^2}$. For energy flux through the surface the phase space weight includes the normal velocity. Since $d\Omega_3=4\pi\sin^2\theta\,d\theta$,
$$
 J_{\rm all}=\frac{4\pi N T^5}{(2\pi)^4}
 \int_0^\infty x^4 n(x)\,dx\int_0^1 v^2\,dv
 =\frac{2\zeta(5)}{\pi^3}N T^5 .
$$
Thus the normalized energy weight and entropy ratio for a fully passed port are
$$
 dW=\frac{x^4n(x)}{24\zeta(5)}\,dx\,3v^2\,dv,\qquad
 r(x)=\frac{s(n(x))}{x n(x)}
     =1-\frac{(\exp x-1)\log(1-\exp(-x))}{x},
$$
where $s(n)=(1+n)\log(1+n)-n\log n$. Integrating over all frequencies gives $\int r\,dW=5/4$ by integration by parts. Also $\int D\,dW=1-3\pi/16$. The normal momentum flux divided by the energy flux is the energy-weighted mean of $1-D$. In particular the small quantity constrained here is a **mean deficit**. Individual directions may be more oblique.

The ratio $r$ decreases strictly from infinity to one. Indeed with $z=\exp(-x)$ the sign of $r'$ equals that of $(x-1+z)[-\log(1-z)]/z-x$. This is negative by $-\log(1-z)<z/(1-z)$ and $(1+x)z<1$.

## A sharp bound for passive selection

Impose the [independent thermal ports and local access assumptions](modes.md). For a port with power transmission $\tau$, the entropy available to be removed locally is bounded by $s(n)-s((1-\tau)n)\le\tau s(n)$ by concavity. The latter inequality is an equality at $\tau=0$ and $1$. This uses the source-side entropy. The escaping marginal entropy $s(\tau n)$ alone would give a different problem. Treat the reversible entropy allowance as usable for this upper limit.

Set $\delta=0.01$ and prescribe a minimum mean entropy ratio $C\ge5/4$. Let $F=J/J_{\rm all}$. Any qualifying transmission satisfies
$$
 F=\int\tau\,dW,\qquad
 \int\tau(r-C)\,dW\ge0,\qquad
 \int\tau(\delta-D)\,dW\ge0 .
$$
For all nonnegative $\beta,\lambda$,
$$
 F\le\int \tau h\,dW\le\int [h]_+\,dW,\qquad
 h=1+\beta(r-C)+\lambda(\delta-D).
$$
A filter that passes exactly the modes with $h>0$ attains this bound if each positive multiplier corresponds to equality of its constraint and the other constraints hold. The transmitted modes are fully occupied at their thermal input and the blocked modes are returned. This proves sharpness for the ideal port allowance, subject to finding the multipliers.

To see that they exist, minimize the final integral over the closed positive quadrant. It is continuous and grows without bound as the multipliers grow, since $r>C+1$, $D<\delta/2$ holds on a set of positive measure. Its partial derivatives are the two constraint integrals of the indicator filter. Differentiation is valid by integrability and the zero measure of $h=0$. At a minimum each derivative is zero for a positive multiplier and nonnegative otherwise. Necessarily $\lambda>0$, since at $\lambda=0$ the selected directions still cover the full hemisphere with mean deficit exceeding $\delta$. At $\beta=0$ the entropy ratio remains $5/4$, so $C>5/4$ requires $\beta>0$. At $C=5/4$ the angular solution with $\beta=0$ suffices. Equality in the bound fixes the maximizing transmission up to sets of zero weight. Physical realization of the entropy allowance remains a separate question.

## Angular integration and numbers

At each $x$ let $d$ be $\delta+[1+\beta(r(x)-C)]/\lambda$ clipped to $[0,1]$. Transmit $0\le v< v_m=\sqrt{d(2-d)}$. The accepted energy and deficit weights after integrating over $v$ are
$$
 A=v_m^3,\qquad
 A_D=A-\frac38\left[\arcsin v_m-v_m(1-d)(1-2v_m^2)\right].
$$
For $\beta>0$ in the examples, the normal direction stops transmitting at $x_0$ where $h(x_0,0)=0$. The unclipped threshold is $(\beta/\lambda)[r(x)-r(x_0)]$. Low frequencies can use wider cones. The cutoff of the power-only cone is $d\simeq0.016706915$.

| Required $C$ | $x_0$ | $\beta$ | $\lambda$ | Maximum $F$ | Best fixed cone and low-pass |
|---:|---:|---:|---:|---:|---:|
| 1.25 | unbounded | 0 | 149.09986 | 0.00603149 | 0.00603149 |
| 2 | 1.482423 | 6.085602 | 148.64783 | $4.60513\,10^{-5}$ | $2.93116\,10^{-5}$ |
| 4.13796790411 | 0.0904495 | 4.317950 | 148.71492 | $1.29190\,10^{-9}$ | $8.52309\,10^{-10}$ |

For a fixed cone times an independent frequency interval the two constraints separate. Keep the smallest angles and lowest frequencies until each respective mean reaches its bound. The ratio of optimized power to this reference is about 1.571 at $C=2$ and 1.516 at the largest displayed $C$. That last value of $C$ is the [earlier thermal benchmark](../HDBLAST_SOURCE_PRESSURE_20261219/entropy.md). Its use in this table is illustrative. A requirement on the maximum allowance somewhere along a trajectory is distinct from a requirement at the instant of maximum power.

## Physical normalization

Let $R$ denote the anti-de Sitter radius and $\kappa_5^2=8\pi G_5$. With the [shell normalization](../HDBLAST_STATIC_EMITTER_20261218/source.md) of six for the dimensionless gravitational coupling, the current per emitting area at first return is $J_*=6f_*/(8\pi G_5 R^2)$ with $f_*\simeq0.17837454171$. At $T=T_*$ write $\epsilon=N G_5 T_*^3$ and $X=RT_*$. Then
$$
 \frac{F J_{\rm all}}{J_*}
 = \frac{8\zeta(5)}{3\pi^2 f_*} F\,\epsilon X^2
 \simeq1.5706688 F\,\epsilon X^2 .
$$
The two identical gaps double both currents if counted together. To carry $J_*$ **while requiring the listed $C$ at this same temperature and flux**, the formal continuum conditions are

| Required $C$ | Minimum $\epsilon X^2$ | Minimum $X$ at $\epsilon=0.01$ |
|---:|---:|---:|
| 1.25 | 105.56 | 102.74 |
| 2 | 13,825 | 1,175.81 |
| 4.13796790411 | $4.9282\,10^8$ | $2.2200\,10^5$ |

An exact radial monopole has zero measure in this continuum. Finite spheres have discrete angular harmonics. The continuum needs many populated angular modes at the frequencies that dominate the integral. Finite size, dispersion, correlations, dissipation and time dependence may change these numbers. Neither the tolerance nor the example coupling comes from observation. This test fixes no cosmological temperature and gives no proof that an emitter can implement the filter.

## Verification

Run **python3 -IB cone.py** with NumPy and SciPy. The calculation uses the angular expressions above, a positive series for $A_D/A$ at small $v_m$, and composite Gauss–Legendre integration in $y=\sqrt{\log(x_0/x)}$ through $y=6$ for the two finite cutoffs. For $a=x_0\exp(-36)<2\exp(-36)$ the omitted power is at most $a^4/[96\zeta(5)]$ since $n(x)\le1/x$. On that omitted interval $r(x)\le 1+2\log(2/x)$, so its entropy-weighted contribution is bounded by this same power bound times $1+2\log(2/a)+1/2$. The code checks angular moments against direct quadrature, both mean constraints, the dual value, unfiltered normalization and the separable reference. Orders 20 and 40 changed the nonzero reported optimizer parameters and power by less than $10^{-10}$ in relative terms. This is a floating-point check and does not enclose integration or root-finding error.
