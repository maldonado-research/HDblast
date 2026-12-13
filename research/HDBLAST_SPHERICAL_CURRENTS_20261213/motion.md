# How far can the field spectrum extend?

**For either incident history, the scalar keeps climbing through both earlier stopping times even when the model includes both signs of curl through magnitude 1200 and gradients through degree 1200.** In this case the density of the waves and particles is less than $1.85\times10^{-15}$ in shell units through $t=.002$. On the late interval starting at $s=300000$, the ratio to scalar kinetic density is less than $2.7\times10^{-13}$. The proof uses a local lower bound on production and the physical relation between the magnetic field and particle motion. It does not simulate a large set of modes.

The key distance is very small. Before the deadline, no particle can travel farther than .000427 radians on the unit three-sphere. A field can vary sharply within such a ball at a few birth locations. To bound the total particle energy, it suffices to control these variations in root mean square over **birth** locations. An estimate uniform at every location would discard that advantage.

## Assumptions and results

Use the [transported shell model](band.md), [clocks and field equations](model.md) and [impulse and shell estimates](excursion.md). Allow any orthonormal subset of coexact modes with $2\le |n|\le N$ and gradients of degrees 1 through $N$. Use only transverse magnetic seeds. Assume the full local electric magnitude enters the fresh production floor, with multiplier $\xi$ on that floor and the same absolute allowance $10^{-23}$. Keep all particles, with zero conditional mean of their charge-signed birth momentum. Count their work including birth cost consistently in the global balance. Impose the Lorentz force along the same causal trajectory used to transport momentum. The scalar, radius, and incident histories meet the same conditions as in the shell estimates.

Here $R$ is a hypothetical first magnitude of the electric impulse, $T_*=906000$ is the upper time in conformal units, and $h$ bounds the fractional root mean square momentum error derived below. Every row excludes its proposed first hit. The fixed boundaries below reach 900. Section 4 uses increasing boundaries to reach 1200. The resulting density bounds hold from contact through $t=.002$, and $u>.118$ from $s=300000$ through that deadline.

| Cutoff $N$ | Rate fraction $\xi$ | $R/T_*$ | $h$ | Density upper bound |
|---:|---:|---:|---:|---:|
| 16 | 1 | .037 | .016 | $3.4\times10^{-24}$ |
| 128 | 1 | .057 | .114 | $6.4\times10^{-23}$ |
| 256 | 1 | .08 | .233 | $2.6\times10^{-22}$ |
| 512 | 1 | .17 | .49 | $2.3\times10^{-21}$ |
| 512 | .001 | 10 | .49 | $7.9\times10^{-18}$ |
| 800 | 1 | 1 | .815 | $1.3\times10^{-19}$ |
| 900 | 1 | 10 | .937 | $1.4\times10^{-17}$ |

A wider band leads to a weaker guarantee. No growth of the actual energy with cutoff is inferred. The row with $\xi=.001$ allows the stipulated lower production rate to be reduced by a factor of a thousand. It leaves the force per particle unchanged.

## 1. Bound the field in small neighborhoods

Let $\|\cdot\|_2$ denote normalized spatial root mean square. For scalar or ordinary array-valued $f$, write $S_a f(z)=\sup_{d(z,w)\le a}|f(w)|$. Use the orthonormal invariant Killing frame $X_i$ on the unit sphere and its fixed component convention. As shown in the [band calculation](band.md), each component of a field in the chosen space has scalar harmonic degree at most $N$. For any such array put $K=N+1$. Then
$$
 \|S_a f\|_2\le e^{aK}\|f\|_2 .
$$

Indeed the frame derivatives preserve each scalar degree, and $\sum_i\|X_i f\|_2^2\le N(N+2)\|f\|_2^2$ by integration by parts. Induction bounds the sum of squared norms of all ordered derivatives of length $m$ by $K^{2m}\|f\|_2^2$. From a fixed center each geodesic has constant unit coefficients $d_i$ in this frame. The derivative of order $m$ along it is $(\sum d_i X_i)^m f$. Its pointwise norm at the center is bounded by the square root of the sum of squares over all words of length $m$, by Cauchy–Schwarz and $(\sum d_i^2)^m=1$. The Taylor series is exact since restriction of a finite harmonic sum to a great circle is a trigonometric polynomial. Bound each term by this same direction-independent estimate times $a^m/m!$, take the supremum and apply the triangle inequality in $L^2$. This proves the claim for all radii needed here.

For a vector field $F$ with component array $f$, use the operator norm of the covariant derivative. The connection contribution in any unit direction is a cross product of norm at most $|f|$. Thus $\|\nabla F\|_{\rm op}\le |(X_i f)_i|+|f|$ pointwise. Apply the preceding estimate to the two arrays separately to obtain
$$
 \|S_a(\|\nabla F\|_{\rm op})\|_2\le (K+1)e^{aK}\|F\|_2 .
$$

## 2. Combine the forces before bounding them

Write $\sigma=1/(a_0\lambda)$, $A'=y$ with $A(0)=0$, $F=P A$ and $X=P x(0)$. Then $\partial_\eta F=E$ and $B_{\rm mag}=-X-\sigma\operatorname{curl} F$ by the magnetic equation. For a particle with actual velocity $v$ on $q'=\sigma v$, $|v|\le1$, let $p$ be comoving momentum multiplied by the sign of the charge. In a parallel frame along the path,
$$
 \frac{D p}{d\eta}= E+v\times B_{\rm mag}
 =\frac{D F}{d\eta}-\sigma(\nabla F)^\top v-v\times X .
$$
In fact $v\times\operatorname{curl} F=(\nabla F)^\top v-\nabla_v F$ for $(\nabla F)v=\nabla_v F$. The velocity in both terms is the actual velocity, including for the negative charge.

Suppose $|A|$ first reaches $R$ at time $T$. For a particle born at $z$ and time $b\le T$, compare the integrated force to $F(T,z)-F(b,z)$ in the birth frame. Compare the final vector to its birth-site value by transporting **along the actual path**, applying the derivative to the spatial field frozen at time $T$. At every time $\eta\ge b$ the particle lies within distance $\sigma\eta$ of $z$. Thus the norm of the difference for every such particle is bounded by the same nonnegative function of $z$,
$$
 H(z)=\int_0^T\left[
 \sigma S_{\sigma\eta}(\|\nabla F(T)\|_{\rm op})
 +\sigma S_{\sigma\eta}(\|\nabla F(\eta)\|_{\rm op})
 +S_{\sigma\eta}X\right] (z)\,d\eta .
$$
The lower limit 0 makes this usable for all birth times. No bound on focusing of trajectories or the final spatial density is needed. By step 1, $\|F(\eta)\|_2=|A(\eta)|\le R$, and $\|X\|_2\le X_0=3.17\times10^{-18}$,
$$
 \frac{\|H\|_2}{R}\le
 [2\sigma(K+1)+X_0/R]\,T_*\frac{e^w-1}{w},\qquad w=\sigma T_*K.
$$
The checker uses $\sigma\le 1/(4.699\cdot452540941)$, which bounds the right side from above.

## 3. Compare particle cost to available work

At the birth site put $L(z)=|F(T,z)|$ and $L_{\rm eff}=(L-H)_+$. Conditional averaging of the energy at observation removes the zero-mean initial momentum and costs at most $H$ in the impulse estimate. Thus the [record argument](excursion.md) counts just the first projected advances up to $L_{\rm eff}$ in the direction of $F(T,z)$. Where $L=0$, count nothing. Since $\|L\|_2=R$, the triangle inequality gives $(1-h)R\le\|L_{\rm eff}\|_2\le R$. This argument needs one envelope for all birth times at a given location. An estimate for an average particle trajectory would not suffice.

Use the same convexity and work inequalities with $d=(1-h)R$ and both curl signs. At a hypothetical hit,
$$
 D \ge \frac{\xi\cdot.00147\,d^3}{2.72\,T_*}e^{-.258 T_*/d}-10^{-23}T_*R,\qquad
 Q\le 5.01\times10^{-36}+1.98\left(2X_0R+\frac{5.65\times10^{-9}N}{12}R^2\right).
$$
For $N=900$ this requires particle energy above 73 million while the entire sector has less than 69 million in the same comoving units. Since $D\le Q$, no hit occurs. The work upper bound therefore applies throughout, and its density equivalent in each row closes the same shell bootstrap.

## 4. Extend the range with an increasing trial radius

For a fixed $R$, the preceding argument bounds the whole past by the impulse allowed at the end. It is possible to count less of the earlier impulse. Test for a first hit at $T$ of the increasing boundary
$$
 R(\eta)=\rho T_*\exp[a(\eta/T_*-1)],\qquad a>0 .
$$
Now $R_{\min}=\rho T_*/2.72^a<R(\eta)\le R_{\max}=\rho T_*$. Before a first hit, the earlier field satisfies $\|F(\eta)\|_2\le R(T)\exp[-a(T-\eta)/T_*]$. Only the term with the earlier field receives this factor. The frozen terminal field still costs the original estimate.

Let $w=\sigma T_*(N+1)$ and $m=(e^w-1)/w$. In units of $T_*$, the integral for the historical term at $\tau=T/T_*$ is
$$
 \int_0^\tau e^{wz-a(\tau-z)}dz
 =\frac{e^{w\tau}-e^{-a\tau}}{w+a}\le\frac{e^w-e^{-a}}{w+a}.
$$
The integral at $\tau=1$ increases with $w$, so the same upper bound on $\sigma$ suffices. Together this gives
$$
 \frac{\|H\|_2}{R(T)}\le \sigma T_*(N+2)\left(m+\frac{e^w-e^{-a}}{w+a}\right)
 +\frac{X_0 T_*m}{R_{\min}}.
$$
Use this to choose $h$. In step 3 with $R=R(T)$ and $d=(1-h)R$, divide both sides of the cost comparison by $R^2$. The lower expression for $D/R^2$ is increasing in $R$, including its negative omission term. The upper expression for $Q/R^2$ is decreasing. It suffices to verify the contradiction at $R_{\min}$, then use $R_{\max}$ for the final energy budget.

| $N$ | $a$ | $\rho$ | $h$ | Lower bound on required cost divided by available energy at a hit | Density upper bound |
|---:|---:|---:|---:|---:|---:|
| 1024 | 2 | 8 | .802 | 1.42 | $1.01\times10^{-17}$ |
| 1200 | 3 | 100 | .905 | 1.19 | $1.85\times10^{-15}$ |

Both rows use $\xi=1$. The ratios show why a hit is impossible. The tighter result at 1024 than at 900 comes from changing the trial boundary, and it holds for subsets of the larger space too. The cutoff 1200 is a checked example, with no claim of optimality.

Run [excursion.py](excursion.py) followed by [motion.py](motion.py). The new checker bounds $(e^w-1)/w$ by a ten-term rational sum plus a geometric tail and bounds the decreasing exponential from below by a rational power. Figures printed as decimals are for inspection. Comparisons use exact rationals.

The argument is conditional on solutions of this projected system with the specified source and work properties. It gives no bound uniform as $N$ tends to infinity, no result on the sign of one mode's work, and no justification of the production floor in quantum field theory. It does not construct a charge-conserving evolution or determine whether these particles thermalize.
