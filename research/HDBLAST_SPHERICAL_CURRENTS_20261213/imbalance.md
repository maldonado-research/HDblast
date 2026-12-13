# Why the two sides must produce different numbers of particles

**Exact statement for the nonlinear cold projection.** During monotone growth of the short wave's accumulated impulse on a contracting shell, a negative scale-factor-weighted work on the long wave requires unequal pair production at reflected angles. Moreover, some of the work must involve particles born when the long electric coefficient had the opposite sign to its value during acceleration. The long wave may have arbitrary amplitude. The result applies to the continuous angular average or a positive quadrature that pairs reflected angles with equal weights.

This is a property of the two retained electric modes with particles born at zero momentum, a fresh source increasing with field magnitude, and acceleration by the local electric vector. It assumes no initial particles, transport between points, collisions or magnetic forces. It needs the short coefficient $y$ to stay nonnegative throughout the population history being tested, including at the birth times. A fixed negative sign can be absorbed into the short basis. If this condition fails, the argument cannot simply be restarted at the zero with an existing population. Negligible preliminary fields before the first retained births do not enter. A continuous model with nonzero production at earlier times needs to account for that population separately.

Use $d\eta=ds/\alpha$, $A'=y$, $B'=w$ for the short and long potentials and comoving electric coefficients. The radius ratio $\alpha$ is positive and nonincreasing. Write $m=\mu\alpha$ with $\mu>0$. At any fixed volume coordinate, the short and long profiles have lengths $\beta$ and $l$. Pair the two orientations of the long profile whose cosines with the short profile are $\pm c$, $0\le c\le1$. A cohort born at $b$ has

$$
 P=\beta(A-A_b)\ge0,\qquad z=l(B-B_b),\qquad
 \omega_\pm=\sqrt{m^2+P^2+z^2\pm2Pzc}.
$$

Here $P$ is nondecreasing. Put $Q_\pm$ equal to the local production rates at birth, counting both charges per unit $\eta$. Define

$$
 Q_e=\tfrac12(Q_++Q_-),\qquad Q_o=\tfrac12(Q_+-Q_-),\qquad
 U=\tfrac12(\omega_++\omega_-)-\sqrt{m^2+P^2},\qquad
 V=\tfrac12(\omega_+-\omega_-).
$$

The pair-mean contribution to long-wave power per unit birth time is exactly $z'(Q_e U_z+Q_o V_z)$. The subtraction in $U$ removes energy independent of the long impulse. There are three useful signs.

## 1. The even part cannot give net weighted energy to the long wave

First, $U\ge0$ by convexity of the relativistic energy in momentum. One can flip the transverse direction of one member of the pair without changing its energy, making the two momenta the short impulse plus and minus a single vector.

Second, $U_P\le0$. Set $M^2=m^2+z^2(1-c^2)$ and $F_M(r)=r/\sqrt{M^2+r^2}$. Then

$$
 U_P=\tfrac12[F_M(P+zc)+F_M(P-zc)]-\frac{P}{\sqrt{m^2+P^2}} .
$$

Since $F'_M$ is even and decreasing in $|r|$, the half-sum decreases as $|zc|$ increases at fixed $M$. It is at most $F_M(P)$, which is at most $P/\sqrt{m^2+P^2}$.

Third, at fixed impulses $\partial_\alpha(\alpha U)\ge0$. This derivative is the same two-point convexity gap as $U$, with the energy function replaced by

$$
 L(r)=\sqrt{m^2+r^2}+\frac{m^2}{\sqrt{m^2+r^2}},\qquad r\ge0 .
$$

The radial derivative $r^3/(m^2+r^2)^{3/2}$ is nonnegative and nondecreasing, so $L$ of the momentum norm is convex.

At birth $U=0$. Thus

$$
 \int_b^T \alpha z' U_z\,d\eta
 =\alpha(T)U(T)
   -\int_b^T \left[\alpha P' U_P+\alpha'\partial_\alpha(\alpha U)\right]d\eta
 \ge0.
$$

Multiplication by $Q_e\ge0$ and integration over the birth time and all spatial weights preserve the inequality. Unequal numbers produced at different radii can alter this contribution. They cannot change this sign if the reflected birth weights are equal at each radius and time.

## 2. The odd part records a reversal of the long field

Let $N^2=m^2+P^2(1-c^2)$. Then

$$
 V_z=\tfrac12[F_N(z+Pc)-F_N(z-Pc)],\qquad
 0\le V_z\le\frac{Pc}{\sqrt{m^2+P^2}}\le c .
$$

The first inequality uses monotonicity of $F_N$. The maximum is at $z=0$ because $F'_N$ decreases with absolute argument. The birth magnitudes squared differ by $4\beta y_b l w_b c$. For a rate increasing with magnitude, $Q_o w_b\ge0$, and $Q_o=0$ when $w_b=0$. Consequently a negative contribution requires $w_b w<0$.

## 3. The cost of creation is nonnegative in the projected long mode

The cold birth current is $j_b(E)=m Q(|E|)E/|E|^2$, extended by zero at the origin. For the local Schwinger rate $Q(v)=C v^2 e^{-\pi m^2/v}$ its magnitude is increasing in $v$. The vector map is monotone, with nonnegative radial and tangential differential eigenvalues. At zero long field its long projection averages to zero over a reflected pair. Adding the long field and taking the inner product of the change with that field gives nonnegative work. This step needs the monotone birth **current**, in addition to the monotone production rate used above.

## Consequence

Writing $J_3$ for the full projected current including creation and brackets for the mean over the reflected pairs and volume, we obtain

$$
 -\int^T\!\alpha w J_3\,d\eta
 \le
 \int^T\!\alpha |w|\,\left\langle
 l c\!\int_{b<\eta:\,w_b w<0}\!|Q_o|\,d\eta_b
 \right\rangle d\eta .
$$

In particular the right side vanishes if either reflected births are equal or the long field does not change sign. Even instantaneous work cannot be negative before the first long-field reversal under these assumptions, since $U$ is even and convex in $z$, and $z'$ and $z$ then have the same sign. A reversal and unequal rates are necessary for net weighted gain. Neither guarantees it.

The numerical ledger usually reports ordinary work $K_3(T)=\int^T w J_3\,d\eta$. The exact weighted quantity is $\alpha(T)K_3(T)-\int^T\alpha' K_3\,d\eta$. For example, the difference in magnitude between ordinary and weighted work is bounded by $(1-\alpha(T))\int^T |w J_3|d\eta$ when $\alpha$ starts at one. The [linear calculation](response.md) computes both conventions and extends the sign mechanism to isotropic transverse birth rings at first order in the current.

## Direct replay of the imbalance

The [replay](imbalance.py) uses [sampled paths](paths.npz) from the nonlinear calculation. From s = 384000 through 525600 both short fields remain positive at the sampled points for both geometries. We start this replay without particles, before the first retained production. Differences of the magnetic coefficients give the two impulses using $\Delta A_n=(a_0\lambda/n)\Delta x_n$. We reconstruct the cold source and accelerated velocities at all earlier and later sample pairs. The quadrature uses 24 volume nodes, eight angles in four reflected pairs and trapezoidal time integration, omitting volume nodes where the minimum possible production exponent exceeds 90 by the triangle inequality. These are estimates of continuous expressions on decimated trajectories.

At s = 525600 the four weighted columns below use the finer available spacing $\Delta s=240$. Units are $10^{-11}$ of scaled comoving work. The last column is the right side of the inequality, a ceiling on the net gain under the hypotheses.

| Maxima | Pulse | Even | Odd | Creation | Gain ceiling |
|---|---:|---:|---:|---:|---:|
| Coincident | 0 | .89515 | −2.40873 | .000348 | 2.87529 |
| Coincident | 1 | 2.51109 | −3.74970 | .000288 | 4.40185 |
| Disjoint | 0 | .36054 | .65591 | .000065 | 0 |
| Disjoint | 1 | .71968 | .87475 | .000047 | 0 |

Run **python -I -B imbalance.py** after preparing inputs. At $s=470400$ and $525600$ the replay compares its ordinary work with the main [checkpoints](results.json). The relative discrepancy is below .4% at spacing 240 and .9% at spacing 480. No sign test here extends through a later short-wave reversal.
