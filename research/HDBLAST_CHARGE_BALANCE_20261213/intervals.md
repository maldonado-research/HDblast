# How the time of a hypothetical energy transfer sharpens the bound

A field that reaches a given impulse early has less time to transport particles away from their birth positions. The [spherical-current analysis](https://github.com/maldonado-research/HDblast/blob/9dd1013e978b88463b0fa2d10e7855c845f89d27/research/HDBLAST_SPHERICAL_CURRENTS_20261213/motion.md) bounded the travel time by the full observing period while using the smallest trial impulse in the entire period. Retaining the time dependence of both quantities gives a stronger estimate.

The upper limits below apply to the combined wave and particle density in shell units through proper model time $t=.002$. In each case the scalar speed is above .118 from $s=300000$ to the deadline. At cutoff 1024, the cap on density is below $10^{-17}$ of the scalar kinetic density on that late interval. At cutoff 1450 the cap is looser but still excludes the earlier control turn. The cutoff labels the possible modes in a proof. The [numerical constraint test](README.md) uses four fields.

| Cutoff $N$ | Growth $a$ | $\rho$ | Minimum cost divided by maximum available energy at a putative hit, rounded down | Density cap |
|---:|---:|---:|---:|---:|
| 900 | 3 | .36 | 1.44 | $1.8\times10^{-20}$ |
| 1024 | 4 | .65 | 1.86 | $6.7\times10^{-20}$ |
| 1280 | 6 | 3.2 | 1.52 | $2.1\times10^{-18}$ |
| 1450 | 10 | 100 | 1.52 | $2.3\times10^{-15}$ |

## Scope

Use the same two incident histories, contact data, equations, shell enclosures, zero initial particles, transverse seed cap and global work assumptions as the [parent calculation](https://doi.org/10.5281/zenodo.25141685). Allow both curl signs through $N$ and longitudinal fields through scalar degree $N$. Particles undergo collisionless Lorentz motion with zero conditional mean of the signed initial momenta. Every particle is retained. Require the full fresh local production floor with its stated absolute rate allowance. The proof is conditional on these hypotheses. It gives no limit for an unbounded spectrum and no estimate of thermalization.

## Retain the possible time of a first hit

Let $T_*=906000$, $\tau=T/T_*$, $S=1/(4.699\cdot452540941)$, $w=S T_*(N+1)$, $X_0=3.17\times10^{-18}$. Suppose the impulse norm first hits $R(T)=\rho T_*\exp[a(\tau-1)]$. For every pair of consecutive hundredths $l,b$ with $\tau\in[l,b]$ put
$$
 r=\rho T_* e^{-a(1-l)},\qquad m_b=\frac{e^{wb}-1}{wb}.
$$
Here $r$ denotes a lower bound for the hit radius, distinct from the density in the parent notation. In the accessible-ball estimate the terminal derivative integral is bounded by $b m_b$. For the derivative at earlier times, the normalized integral at the actual $w_0=\sigma T_*(N+1)\le w$ is
$$
 \int_0^\tau e^{w_0 z-a(\tau-z)}\,dz
 \le \int_0^b e^{w z-a(b-z)}\,dz
 =\frac{e^{wb}-e^{-ab}}{w+a}\le\frac{e^{wb}}{w+a}.
$$
The exact integral increases in both arguments, as seen by differentiating its closed form in time and its integrand in $w_0$. Replace both arguments **before** dropping the negative term. The looser final expression need not increase in $w$.

The relative root mean square impulse error therefore obeys
$$
 h\le T_*\left[S(N+2)\left(bm_b+\frac{e^{wb}}{w+a}\right)+\frac{X_0 b m_b}{r}\right].
$$
Take a positive lower bound $f$ for $1-h$. The effective travel in momentum space is at least $fR(T)$ in root mean square. The [record argument](https://github.com/maldonado-research/HDblast/blob/9dd1013e978b88463b0fa2d10e7855c845f89d27/research/HDBLAST_SPHERICAL_CURRENTS_20261213/excursion.md) uses the conformal time available to produce the particles. The argument works on any shorter interval. Divide both the particle cost and the total work budget by $R(T)^2$. The lower estimate increases with radius and decreases with the allowed time, while the upper estimate decreases with radius. Consequently
$$
 \frac{D}{R(T)^2}\ge
 \frac{.00147 f^3 r}{2.72 T_*b}\exp\left(-\frac{.258 T_*b}{fr}\right)
 -\frac{10^{-23}T_* b}{r},\qquad
 \frac{Q}{R(T)^2}\le
 \frac{5.01\times10^{-36}}{r^2}+1.98\left(\frac{2X_0}{r}+\frac{5.65\times10^{-9}N}{12}\right).
$$

The [rational checker](intervals.py) verifies that the lower cost exceeds 1.4 times the upper budget over every one of the 400 intervals. This contradicts $D\le Q$ and excludes the first hit. Use the maximum radius $\rho T_*$ in the undivided work bound over the entire period. Multiplication by $2.001\times10^{-25}/.9999^4$ gives the conservative density cap. Each cap closes the same shell estimate.

The checker bounds the increasing exponential using ten series terms and a geometric remainder. For negative exponents it uses $e^{-v}\ge(1-v/2^m)^{2^m}$ on the checked domain, with downward rounding at every squaring. It likewise rounds the lower effective fraction down. The intervals cover continuous times including their endpoints. No interpolation of a simulation enters these inequalities.
