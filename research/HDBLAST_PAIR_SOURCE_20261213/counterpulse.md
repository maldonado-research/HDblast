# Can a constant factor correct the local pair source?

**Two fields with exactly the same peak give opposite answers.** For one pulse, the final Dirac population exceeds 6.53 times the fresh local estimate. For a train of pulses, it is below 0.0000349 times that estimate. These are bounds on integrals over all three momentum components. The fields have different shapes and durations. The long train is an extreme mathematical test of counting each crossing as fresh.

## Comparison

Use the [spherical-current normalization and two local birth rules](https://github.com/maldonado-research/HDblast/blob/c0154edeb586fdc53ddcbb0115c034c8e57459cb/research/HDBLAST_SPHERICAL_CURRENTS_20261213/model.md) with fixed scale factor one, in flat space, with a prescribed spatially homogeneous electric field on one axis. Set $\mu=0.28611890789888017$, $q=0.303$, $\kappa=q^2/(2\pi^3)$. The potential $A$ includes the charge and returns to zero at both ends. Use $F=|A'|$ in scaled time $\eta$. Start in the free vacuum. Omit collisions, magnetic fields and backreaction.

At longitudinal canonical momentum $k$ and transverse momentum $p_\perp$, write $M^2=\mu^2+|p_\perp|^2$ and $\omega^2=M^2+k^2$. The longitudinal Dirac matrix and the mass plus transverse term divided by $M$ anticommute and square to the identity. A constant change of basis gives two copies of

$$
H=M\sigma_z+(k-A)\sigma_x.
$$

Let $P$ be the probability to go from the negative to the positive free level. Counting both spins and both charges, define the final count $C$, final excitation energy $D$, and fresh local count $L$ by

$$
\frac{C}{\kappa}=\int P\,d^3p,\qquad
\frac{D}{\kappa}=\int \omega P\,d^3p,\qquad
\frac{L}{\kappa}=\int F^2 e^{-\pi\mu^2/F}\,d\eta .
$$

The local integrand is zero at $F=0$. Both local rules use zero longitudinal kinetic momentum at birth. With either cold or Gaussian transverse momentum at birth, the final local energy $D_L$ obeys

$$
\mu L\le D_L\le L\sqrt{\mu^2+\|A\|_\infty^2+\|F\|_\infty/\pi}.
$$

The longitudinal impulse remaining at the end has magnitude $|A_{\rm birth}|$. The width prescription gives mean transverse momentum squared $F_{\rm birth}/\pi$, so the upper bound follows by concavity. Always $D\ge\mu C$.

## A single pulse with excess production

Take $A=(a/T)\operatorname{sech}(\eta/T)$, $a=1/2$. At $k=0$ the Rosen–Zener solution gives

$$
P(0,M)=\sin^2(\pi a)\operatorname{sech}^2(\pi MT).
$$

For a short derivation, factor out the free phases and put $x=(1+\tanh(\eta/T))/2$. The negative-level amplitude $u$ solves

$$
x(1-x)u_{xx}+(1/2+iMT-x)u_x+a^2 u=0 .
$$

The incident vacuum selects the regular solution $u={}_2F_1(-a,a;c;x)$, $c=1/2+iMT$, since the second branch has nonzero incident positive amplitude. Gauss summation yields $u(1)=\Gamma(c)^2/[\Gamma(c+a)\Gamma(c-a)]$. Reflection gives the probability above. See also [Ahmadiniaz et al., section VII, equation 44](https://arxiv.org/abs/2205.15946) for a special case. An integer $a$ gives a zero on this slice. This alone says nothing about the integrated yield.

**Extending off the slice matters.** In each free eigenbasis, the coupling matrix rotates from its $k=0$ direction by $|\arctan(k/M)|\le |k|/\mu$. Passing to the interaction picture adds an operator norm difference bounded by $2|\eta|(\omega-M)\le |\eta|k^2/\mu$. By the unitary Duhamel formula the transition amplitudes differ by at most the time integral of these bounds weighted by $|A|$. Using $\int\operatorname{sech}(s)ds=\pi$ on the real line and $\int |s|\operatorname{sech}(s)ds\le4$ gives

$$
\sqrt P\ge\left[\operatorname{sech}(\pi MT)-\frac{a}{\mu}(\pi |k|+4T k^2)\right]_+ .
$$

The bracket denotes positive part. In the local integral use $v=\tanh(\eta/T)$ on the positive half,

$$
\frac{L}{\kappa}=\frac{2a^2}{T^3}\int_0^1 v^2
 \exp\!\left[-\frac{\pi\mu^2T^2}{a v\sqrt{1-v^2}}\right]dv.
$$

Divide $\mu\le M\le\mu+0.35$ and $0\le |k|\le K$ into 64 equal bins each. Lower-bound the amplitude on each box at both upper endpoints. Its volume is $2\pi\Delta |k|\,\Delta(M^2)$ including both signs. For the local upper bound use the largest $v\sqrt{1-v^2}$ on each of 64 bins and integrate $v^2$ exactly.

| $T$ | $K$ | $C/\kappa$ exceeds | $L/\kappa$ below | $C/L$ exceeds | $D/D_L$ exceeds |
| --- | --- | --- | --- | --- | --- |
| 2.36 | 0.04 | 1.327e-4 | 2.03e-5 | 6.53 | 4.98 |
| 5 | 0.003 | 4.67e-8 | 2.49e-15 | 1.88e7 | 1.74e7 |

The large second ratio accompanies a very small local yield. In fact there is no finite upper factor over this family. For large $T$ take $M-\mu\le 1/T$ and $|k|\le \mu e^{-\pi(\mu T+1)}/10$. The amplitude bound is at least $e^{-\pi(\mu T+1)}/2$ there. The resulting count lower bound scales as $T^{-1}e^{-3\pi\mu T}$, while $L/\kappa\le 2a^2 e^{-2\pi\mu^2T^2/a}/(3T^3)$.

## A train with suppressed final production

Let $u=\eta/T$, $A=B(u)/T$, $B(u)=a\sin^n(u/2)$ for $0\le u\le2\pi N$ and zero otherwise. Take even $n>4$, positive $T,a$ and a positive integer $N$. The derivatives of $B$ through order $n-1$ vanish at the joins. With primes now denoting $u$ derivatives,

$$
\frac L\kappa=\frac N{T^3}\ell,\qquad
\ell=\int_0^{2\pi} |B'|^2 e^{-\pi(\mu T)^2/|B'|}du>0.
$$

The quantum count has a sublinear upper bound. Set $r=T\omega$, $x=1/r$, $\rho=TM/r$, $\nu=Tk/r$. Diagonalize $TH$ about the $y$ axis using angle $\arctan((\nu-xB)/\rho)$. The transformed Hamiltonian has diagonal coefficient $r d_0$ and a transverse coefficient $x b_1$ from differentiating the rotation, with

$$
d_0^2=1-2\nu xB+x^2B^2,\qquad b_1=\pm\rho B'/(2d_0^2).
$$

At step $j$ diagonalize $r d_{j-1}\sigma_z+x^j b_j\sigma_\perp$ with angle $\arctan(x^{j+1} b_j/d_{j-1})$ about the other transverse axis. The next transverse coefficient is $x^{j+1}b_{j+1}$. Differentiating the angle and dividing by two yields

$$
d_j^2=d_{j-1}^2+x^{2j+2}b_j^2,\qquad
b_{j+1}=\pm\frac{d_{j-1}b'_j-d'_{j-1}b_j}{2d_j^2}.
$$

The signs depend on orientation and drop out of the bounds. Stop with $x^n b_n$. Each extra rotation is the identity at both endpoints since $b_j$ vanishes there for $j<n$. The first rotation agrees with the free basis. For $r\ge R_0>a$, all $d_j\ge1-a/R_0>0$, so each period has a common finite bound $|b_n|\le c_n$ independent of $N$ and momentum. In the final diagonal interaction picture unitarity gives

$$
P\le\min\{1,(2\pi N c_n/r^n)^2\}\qquad (r\ge R_0).
$$

Use $P\le1$ below $R=\max(R_0,(2\pi N c_n)^{1/n})$. The radial measure satisfies $|p|^2d|p|=r\sqrt{r^2-(\mu T)^2}\,dr/T^3\le r^2dr/T^3$. Integration gives

$$
\frac C\kappa\le\frac{4\pi R^3}{T^3}\left(\frac13+\frac1{2n-3}\right),\qquad
\frac D\kappa\le\frac{4\pi R^4}{T^4}\left(\frac14+\frac1{2n-4}\right).
$$

Hence $C/L=O(N^{3/n-1})$ and $D/D_L=O(N^{4/n-1})$ both tend to zero. The argument keeps the entire ultraviolet tail. The bound $P\le1$ alone would fail on unbounded momentum space.

### Concrete equal-peak check

For $T=10$, $n=12$, $N=10^{12}$ choose $a$ by

$$
\frac{a\sqrt n}{2 T^2}\left(\frac{n-1}{n}\right)^{(n-1)/2}
=F_*=\frac{1}{4(2.36)^2}\simeq0.04488653.
$$

This matches the first sech example exactly. Squaring gives $4<a<4.2$. The checker proves $c_{12}<237000000$ for $R_0=60$ and $\ell>0.02968$. Thus $R=60$ works and

$$
C/L<3.49\times10^{-5},\qquad D/D_L<5.76\times10^{-4}.
$$

## Verification and limits

Run [counterpulse.py](counterpulse.py) with Python 3.9 or newer. It uses only the standard library. The checker uses exact rational comparisons and rounded displays. It uses $3.14159<\pi<3.1416$, square roots bounded by integer square roots, and directed rounding to multiples of $10^{-24}$. For $z\ge0$, $e^{-z}$ lies between $[1-z/65536]_+^{65536}$ and the reciprocal of the degree-40 Taylor sum of $e^z$. To bound $\ell$ below use $z=\sin^2(u/2)$, $|B'|^2=(na/2)^2 z^{n-1}(1-z)$ and measure $2dz/\sqrt{z(1-z)}$ over one period. On each of 200 bins use the smaller endpoint field at $a=4$ and the largest denominator.

For $c_n$ the checker propagates upper bounds on $|f^{(j)}|/j!$ by convolution, starting with the finite Fourier series bound

$$
\frac{|B^{(j)}|}{j!}\le\frac{4.2}{2^n j!}\sum_{k=-n/2}^{n/2}\binom n{n/2-k}|k|^j .
$$

For reciprocal and square root, isolate the highest derivative in $f(1/f)=1$ and $(\sqrt f)^2=f$ with $f=d_j^2$. Bound the divisors below by $(1-4.2/60)^2$ and $2(1-4.2/60)$, respectively. The calculation uses no momentum cutoff approximation or time integration over the train.

These tests concern final excitations in external fields. They exclude a universal positive lower fraction of the fresh local source over arbitrary repeated histories. Each period after the first reuses the same impulse range, so this argument leaves a source restricted to first crossings open. An actual shell calculation still needs spatial variation, a compatible renormalized current and stress during the pulse, and feedback on the field and geometry.
