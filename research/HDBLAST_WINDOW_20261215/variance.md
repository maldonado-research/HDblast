# A sharp bound on how scattering changes a weak source

[Overview](README.md) · [Two-family example](scattering.md) · [Exact pulse checks](variance.py) · [Constant interactions](strength.md)

For a source with fixed phase, a collision that first acts on two pairs can only **reduce or leave unchanged** the fourth-order contribution to the total yield relative to the same source without collisions. This holds at arbitrary collision strength. The most suppressive control reverses the phase of the two-pair amplitude after three quarters of the source exposure. Reversing the **source** phase instead can invalidate the sign.

The expansion parameter here is the strength of production, with the time and collision history fixed. The [earlier sixth-order calculation](scattering.md) expanded in elapsed time with both interactions fixed. The two agree where their regimes overlap.

## 1. Setup

Work on a finite-dimensional invariant sector graded by a nonnegative integer count $N$. Start in a unit state $\psi$ with count zero. Let $A$ raise the count by one. Take

$$
 H(t)=\epsilon\,g(t)(A+A^\dagger)+S(t).
$$

Here $\epsilon$ is real, $g\ge0$ is integrable, and $S(t)$ is an integrable Hermitian generator preserving the count and zero in sectors zero and one. These restrictions can also hold in a resonant interaction picture. A constant phase of the drive can be included in $A$. Write $X=\int_0^Tg(t)dt>0$ and use cumulative exposure $s=\int_0^tg(u)du$ as the coordinate for source insertions. In the interaction picture of $S$ define

$$
 v=A\psi,\quad w=A^2\psi,\quad z_s=U_2(t(s))^\dagger w ,
$$

where $U_2$ is the propagator of $S$ in the two-pair sector. Pauses in the source can implement rotations between exposure intervals. The choice of inverse at a flat segment does not affect an exposure integral. Unitarity fixes $\|z_s\|=\|w\|$.

Write $\mathcal K$ for the fourth-order loss in the total mean due to scattering, so that

$$
 \langle N\rangle_S-\langle N\rangle_0=-\epsilon^4\mathcal K+O(\epsilon^6).
$$

The quadratic terms agree since a single pair is unaffected. Odd orders vanish by conjugation with $(-1)^N$. The subscript zero denotes the same drive with $S=0$. Define $W_s=s z_s-\int_0^s z_u du$ and $\bar W=X^{-1}\int_0^X W_s ds$. Then

$$
 \boxed{0\le\mathcal K=\frac X2\int_0^X\|W_s-\bar W\|^2ds
 \le\frac{27}{128}X^4\|w\|^2.}
$$

Both endpoints are sharp in this class. This concerns a coefficient. The sign can change at larger production strength or longer times at fixed strength.

## 2. Why the sign is fixed

The second-order amplitude in sector two in the scattering interaction picture is $-\int_0^X s z_s ds$, omitting $\epsilon^2$. Its squared norm enters the mean twice. In sector one the first-order amplitude is $-iXv$. Of the third-order paths only $0\to1\to2\to1$ senses scattering. Pairing that amplitude with the first-order one contributes

$$
 -2X\int_{0<u<s<X}u\,\operatorname{Re}\langle z_s,z_u\rangle\,du\,ds.
$$

Combining the two sectors and subtracting the result at constant $z$ gives

$$
 \mathcal K=\int_{0<u<s<X}u(2s-X)\|z_s-z_u\|^2\,du\,ds .
$$

The weight changes sign. Pointwise comparison cannot settle the result. Instead test the quadratic form on step functions written as a constant plus increments at positions $a$. Two increments at $a,b$ have cross kernel, before the usual polarization factor,

$$
 \int_0^{\min(a,b)}u\,du\int_{\max(a,b)}^X(2s-X)\,ds
 =\tfrac12\min(a,b)^2\max(a,b)(X-\max(a,b)).
$$

An increment at $a$ in $z$ gives a step of size $a$ times that increment in $W$. Subtracting its mean and integrating the product of two such steps with the factor $X/2$ gives exactly the same kernel. Both forms are continuous on $L^2[0,X]$, so density proves the identity. Equality at zero requires $W$ constant almost everywhere, hence zero because $\|W_s\|\le2s\|w\|$. Then the derivative of $s^{-1}\int_0^s z_u du$ is zero almost everywhere on each interval away from zero. Thus $z$ is constant in exposure almost everywhere. Rotations while the source is off can remain invisible to this test.

## 3. Sharp upper bound and an observable constraint

For $w\ne0$, rescale to $X=\|w\|=1$. Write $I_s=\int_0^s u z_u du$ and $r=\|I_1\|\le1/2$. The ratio of the leading two-pair probabilities with and without scattering is $4r^2$. Integration by parts of $(2-1/s)(\|I_s\|^2)'$ gives

$$
 \mathcal K=\frac16-r^2+\int_0^1\frac{\|I_s\|^2}{s^2}ds .
$$

The triangle inequality from either end bounds $\|I_s\|$ above by $\min(s^2/2,r+(1-s^2)/2)$. Set $a=\sqrt{r+1/2}$. A fixed unit vector until $a$ followed by its negative attains the upper envelope at every $s$. Its loss is $2a^3(1-a)$ by the step formula. Maximizing gives $a=3/4$ and $27/128$. A pause of the source permits a finite-duration phase rotation by $\pi$. Without a pause the bound is approached by faster rotations. If $w=0$ the result is immediate.

There is also a sharp lower constraint at fixed $r$. With $b=\sqrt{1-2r}$ the reverse triangle inequality gives $\|I_s\|\ge(s^2-b^2)_+/2$. Integration yields

$$
 \frac{b^3(4-3b)}{6}\le\mathcal K\le 2a^3(1-a)
$$

in the normalized units. For $b>0$, on $[0,b]$ multiply a fixed unit vector by $e^{2\pi i j s^2/b^2}$ with integer $j>0$, then use the unrotated vector. Its weighted integral vanishes at $b$ and tends uniformly to zero before $b$ as $j$ grows. Dominated convergence gives the lower endpoint as an infimum. At $b=0$ the constant vector suffices. Restore the factor $X^4\|w\|^2$ for the loss.

For a mixed initial state in sector zero the argument holds after purification, or with $z_s=U_2^\dagger A^2\rho_0^{1/2}$ in the Hilbert–Schmidt norm. For the two-family density limit the general upper bound alone can grow too rapidly in volume. [The constant-interaction calculation](strength.md) resolves that case directly.

## 4. A way to reverse the sign

Take a three-state ladder $A=|1\rangle\langle0|+|2\rangle\langle1|$ and a phase flip on level two between source intervals. For two signed areas $a,X-a$, direct multiplication gives a fourth-order **change** of $-2a^3(X-a)$. Areas $1,-1/2$ give a positive change of one. Even keeping the cumulative area inside $[0,1]$ is insufficient. Use $3/4,-1/2,3/4$ with flips between intervals. The change is $+3/16$. The [rational checks](variance.py) test these examples as well as the constant-phase theorem. A changing phase, a mismatch in the one-pair energies or a collision acting already on one pair requires a fresh analysis.

### A converse for real drives

If $w\ne0$ and arbitrary sector-two phase controls are allowed, a real source of one sign almost everywhere is also **necessary** for universal nonpositive fourth-order changes. A global sign can be absorbed in $A$, so take $X\ge0$. For signed $g$, keep the two-time formula in chronological order, integrating with $dx=g(t)dt$ at each insertion. The Dyson calculation up to that formula still holds. The ordinary nonnegative variance argument requires monotone exposure.

For $X=0$ and a nontrivial source, flip the sector-two phase at a nonzero intermediate cumulative area $a$. The change is $2a^4\|w\|^2>0$. For $X>0$, if the cumulative area ever decreases, choose two times in order with cumulative values $a$ and $b=a-\delta$, $a\ne0$, $\delta>0$ arbitrarily small. Continuity permits this by a level crossing inside a decrease. Flip at both times. Only pairs of times with exactly one between the flips contribute. Integrating $x\,dx$ and $(2x-X)\,dx$ on the three segments gives the fourth-order change

$$
 2\delta\|w\|^2\left[a^2(a+b-X)+(a+b)b(X-b)\right].
$$

The bracket tends to $a^2X>0$. For an integrable real drive with negative part of positive measure, absolute continuity implies that some decrease occurs. Finite smooth phase profiles can approximate the ideal steps. The chronological integral converges by domination against the product of $|g|$ at the two times. Even an arbitrarily small positive bound on the generator norm suffices. Approximate the step indicator by a smooth profile $h$, use a phase $\theta h(t)$ and divide the change by $\theta^2$. The squared phase distance divided by $\theta^2$ tends to $(h(t)-h(u))^2$, bounded by one for $0\le h\le1$. First choose a profile giving the strict sign, then take $\theta$ small enough to bound the generator $\theta h'(t)$.

The code compares 27 positive-drive schedules using noncommuting rotations. It obtains the same fourth coefficient from direct propagator multiplication, ordered integrals and the variance. For the signed three-interval example at $\epsilon=1/4$ it finds a positive change of about 0.0006002013. The degree-12 wave calculation bounds the error in the change by $10/13!$ via the product derivative bound in [variance.py](variance.py). These are controlled phase interventions. An expanding background need not generate them.
