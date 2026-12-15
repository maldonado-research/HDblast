# A finite quantum source can give or receive energy

[Study guide](README.md) · [Scattering calculation](clock.py) · [Sign check](certificate.py) · [Smooth interaction](clock.csv) · [Contact interaction](contact.csv)

**Changing how long a source interacts can reverse the direction of mean energy transfer.** We give an example with a time-independent Hamiltonian. A freely moving auxiliary coordinate passes through a region in which a parent particle can convert into a pair. A loss of energy in that coordinate equals a gain by the internal particles. The reverse transfer is possible too. The total energy is conserved throughout scattering.

This is a static test of the [pair spectrum](../HDBLAST_SOFT_20261215/window.md). It isolates recoil, which is missing when one prescribes the interaction as a function of time. It is separate from the [expanding examples](ramps.md). The coordinate has no proposed identification with a cosmological field or extra dimension. The example cannot replace a calculation of the plasma or the source of the Big Bang.

## 1. The system

Set $\hbar=1$ and use the field mass as energy unit. Hold the parent's momentum $P$ and energy $\Omega>P$ fixed in the absence of interactions. A continuum state $|\sigma\rangle$ has energy $P+\sigma$ and delta normalization in $\sigma$. Define

$$
 d=\Omega-P,\qquad v=P/\Omega,\qquad c=dv,\qquad
 g_\sigma^2=\frac{\eta}{2\pi}(\sigma+c),\quad 0\le\sigma\le\Lambda .
$$

Here $\eta$ is the dimensionless width parameter of the earlier experiment. In a static background the two helicity amplitudes have a common phase and constant relative weights. Taking the one linear combination coupled to the parent gives this spectral density. The orthogonal combination is decoupled. This follows by inserting $b_\pm^2=1\pm v$ into the [angular reduction](../HDBLAST_SOFT_20261215/window.md), where $P(1-v)=c$. The cutoff $\Lambda$ keeps the coupling vector square integrable.

Introduce an **internal clock** with coordinate $Q$, momentum $p$ and quadratic kinetic energy $p^2/(2M)$. The Hamiltonian is

$$
 H=\frac{p^2}{2M}+\Omega |i\rangle\langle i|
 +\int_0^\Lambda(P+\sigma)|\sigma\rangle\langle\sigma|d\sigma
 +h(Q)\int_0^\Lambda g_\sigma
 (|\sigma\rangle\langle i|+|i\rangle\langle\sigma|)d\sigma .
$$

The incident state is the free parent $|i\rangle$ with clock momentum $p_i=M=2K$ from the left. Its kinetic energy is $K>0$. The incident coordinate speed is one by choice of units. This coordinate is an abstract mechanical degree of freedom. Its speed is unrelated to the speed of light. Varying $K$ at fixed incident speed varies $M$. The sign test below holds $M$ fixed.

Use scattering probabilities per unit incident flux. The final pair channel is open for $0\le\sigma<D=K+d$ if $\Lambda\ge D$, assumed below. The outgoing clock momentum has magnitude $p_f=2\sqrt{K(D-\sigma)}$, with speed $u=p_f/M$. Both directions carry flux. The final kinetic energy and the mean internal energy change obey

$$
 K_f=D-\sigma,\qquad K-K_f=\sigma-d,\qquad
 \Delta=E-\Omega N=\int_0^D(\sigma-d)dN,\qquad
 -dN\le\Delta\le KN .
$$

In the last inequality $N$ denotes total conversion probability, and $E$ is the total probability-weighted pair energy. The unchanged internal channel contributes zero kinetic energy change even if reflected. The inequality is kinematic, valid beyond perturbation theory in this channel model. In particular the mean excess per transition cannot exceed $K$. A 25.3% excess of the kind found in the [earlier imposed-pulse bound](../HDBLAST_SOFT_20261215/cost.md) would require at least $0.253\,\Omega$ from this coordinate in a static setup with no other sources. The bound from that study does not apply to this Hamiltonian.

Scattering as an energy source is established in quantum thermodynamics. [Jacob et al.](https://arxiv.org/abs/2108.13369) relate the change of internal energy to the change in kinetic energy and discuss conditions under which the process approximates external driving. Our calculation addresses the HDblast continuum and counts both directions of motion. A change in energy alone need not be usable thermodynamic work. We do not assume the internal map preserves entropy.

## 2. Smooth finite interaction region

In the first Born approximation replace the parent wave in the outgoing Green function by $e^{ip_iQ}$. The open-channel Green function is $-i e^{ip_f|Q-Q'|}/u$. Multiplying the squared wave amplitudes by the outgoing speed gives

$$
 \frac{dN^{(1)}}{d\sigma}=
 \frac{g_\sigma^2}{u}\left(
 |\widehat h(p_i-p_f)|^2+|\widehat h(p_i+p_f)|^2\right),\qquad
 \widehat h(x)=\int h(Q)e^{-ixQ}dQ .
$$

Take $h$ real. The threshold singularity is integrable. With $x=p_i\mp p_f$ the two branches join into one interval, and $|d\sigma/dx|=u$ cancels it. Thus

$$
 \boxed{\displaystyle
 dN^{(1)}=\frac{\eta}{2\pi}(\sigma_K(x)+c)|\widehat h(x)|^2dx,\qquad
 \sigma_K(x)=d+x-\frac{x^2}{4K},\quad
 |x-2K|\le 2\sqrt{KD}.}
$$

This is the first nonzero probability term, of order $\eta$. The extra quadratic term is the kinetic energy of recoil. For fixed $h$, the domain grows and $\sigma_K$ increases pointwise with $K$. Taking a sequence of cutoffs at least $K+d$, the Born count and pair energy increase to those of the [static prescribed pulse](static.md) by monotone convergence. This statement concerns coefficients computed before taking the limit. It does not take an infinite-cutoff limit of the full Hamiltonian.

### Short and long interactions

Use $h(Q)=w(Q/L)$ on $0<Q<L$ with $w(s)=\sin^2(\pi s)$, zero elsewhere. $L$ also equals the unperturbed transit time. In the short limit at fixed $K$, $|\widehat h(x)|^2=L^2/4+O(L^4)$ uniformly over the allowed interval. Under a uniform distribution of $x$, the first two moments of $\sigma_K$ are $2D/3$ and $8D^2/15$. Weighting by $\sigma_K+c$ gives, with $r=K/d$,

$$
 \frac{\Delta^{(1)}}{d N^{(1)}}\ \longrightarrow\
 \frac{8r^2+(6+10v)r-(2+5v)}{15[v+2(1+r)/3]} .
$$

Both the count and pair energy vanish as $L^2$ at finite $K$. If one instead takes the external-source limit first, the short Hann pulse has energy $\eta\pi^2/(4L)$ to leading order by the [static identity](static.md). The limits in the Born energy do not commute.

At fixed $K$ and large $L$, the excess integrand contains

$$
 (\sigma_K+c)(\sigma_K-d)
 =(d+c)x+\left(1-\frac{d+c}{4K}\right)x^2
 -\frac{x^3}{2K}+\frac{x^4}{16K^2}.
$$

The two endpoints of the $x$ interval stay away from zero. Since $\widehat w(z)=O(|z|^{-3})$, extending this polynomial integral to both infinities costs $O(L^{-4})$ for fixed $K,d$. Odd moments cancel. Parseval gives

$$
 \frac{\Delta^{(1)}}{\eta}=
 \frac{\pi^2}{2L}\left(1-\frac{d+c}{4K}\right)
 +\frac{2\pi^4}{16K^2 L^3}+O(L^{-4}).
$$

The leading term is negative for $r<(1+v)/4$. The short-limit numerator is positive above its unique positive root. For $v=\sqrt{0.9996}$ the two boundaries are about 0.3693 and 0.49995. There is a range of source energies in which a reversal must occur. At very large $L$ the Born count itself grows, so this asymptote concerns a perturbative coefficient only.

### A reversal at finite coupling

Set $v=\sqrt{0.9996}$ as at birth in the earlier model, choose $r=0.42$, $\Lambda=4d$ and $\eta=10^{-6}$. These are static test parameters. With $\mu=0.01$ the reference gap at birth at $a=1$ is $d=(1-v)/2$. No cosmological expansion over these long intervals is implied.

| $dL$ | $N^{(1)}/\eta$ | $\Delta^{(1)}/(\eta d)$ | Born mean shift in units of $d$ | Upper bound on error in $\Delta/(\eta d)$ |
|---:|---:|---:|---:|---:|
| 8 | 5.51459 | +0.146574 | +0.0265794 | 0.00077 |
| 16 | 11.81415 | −0.041285 | −0.0034945 | 0.01228 |

**The sign remains opposite after allowing for repeated transitions.** These shifts are small compared with the full parent energy. The Born means correspond to roughly +5.32 and −0.70 parts per million of $\Omega$. The Born approximation has a zero near $dL=11.54856$. We do not claim this location for the full theory or uniqueness of the zero.

To bound the error eliminate the continuum waves in the outgoing integral equations. On the interaction region the parent Green function has modulus one, while the other kernels are bounded by $1/u$ in open channels and $1/u_c$ in closed channels, $u_c=\sqrt{(\sigma-D)/K}$. Set

$$
 Y_0=\int_0^D g_\sigma^2\frac{d\sigma}{u}
 =\frac{\eta\sqrt{KD}}{\pi}(2D/3+c),\qquad
 Z_0=\int_D^\Lambda g_\sigma^2\frac{d\sigma}{u_c}
 =\frac{\eta\sqrt{K(\Lambda-D)}}{\pi}[D+c+(\Lambda-D)/3].
$$

The sup norm of the resulting parent integral operator is bounded by $B=\|h\|_1^2(Y_0+Z_0)$, with $\|h\|_1=L/2$. When $B<1$, the Neumann series bounds the departure from the incoming wave by $B/(1-B)$. Each bare Fourier overlap has magnitude at most $\|h\|_1$, and its error is at most $\|h\|_1 B/(1-B)$. Bounding the difference of squares and adding both directions gives

$$
 |\Delta-\Delta^{(1)}|\le
 2\max(K,d)Y_0\|h\|_1^2[(1-B)^{-2}-1] .
$$

[Interval calculation](certificate.py) gives $B<0.000101$ at both lengths and throughout the interval between them. The Born entries for the excess lie in $(0.14657,0.14658)$ and $(-0.04129,-0.04128)$ in the table's units. Together the bounds imply $\Delta/(\eta d)>0.1458$ at 8 and $<-0.0290$ at 16. Continuity follows by rescaling the integral equations to a fixed interval and using uniform convergence of the Neumann series. The open-channel overlap cannot vanish throughout an interval of momenta for a nonzero compactly supported $h\psi_i$. Hence the mean also changes sign.

For reproducibility, the interval program expands the centered real Hann transform $\int_0^1 w(t)\cos[z(t-1/2)]dt$ through degree 100 in $z=Lx$. The largest argument in the cosine is at most $L x_{\max}/2$, so the Taylor error is at most $(L x_{\max}/2)^{102}/(2\cdot102!)$. It integrates the squared polynomial times the two spectral factors exactly up to interval rounding with 260 decimal digits. The bound on the squared transform error is $\epsilon(1+\epsilon)$ since its true magnitude is at most $1/2$. This is a computational enclosure under the stated assumptions and arithmetic implementation. It supplies no cutoff-uniform error estimate.

## 3. An exact test at strong coupling

Replace the spatial profile by a point interaction with operator

$$
 \delta(Q)\left[U |i\rangle\langle i|+
 b\int_0^\Lambda |\sigma\rangle\langle\sigma|d\sigma+
 \lambda\int_0^\Lambda g_\sigma
 (|\sigma\rangle\langle i|+|i\rangle\langle\sigma|)d\sigma\right].
$$

Use real $U,\lambda$, nonnegative $b$. This is a different scattering problem. Wavefunctions are continuous at zero with derivative jump given by $2M$ times the bracket acting on their common value. A pair amplitude at zero is $\lambda g_\sigma A/(iu-b)$ in an open channel, or $-\lambda g_\sigma A/(u_c+b)$ in a closed one, where $A$ is the parent value. Define

$$
 Y=\lambda^2\int_0^D g_\sigma^2\frac{u}{u^2+b^2}d\sigma,\qquad
 Z=\lambda^2\left[\int_0^D g_\sigma^2\frac{b}{u^2+b^2}d\sigma+
 \int_D^\Lambda \frac{g_\sigma^2}{u_c+b}d\sigma\right].
$$

Solving the parent jump condition gives

$$
 A=\frac1{1+Y+i(U-Z)},\qquad
 N=2Y|A|^2,\qquad |A|^2+|A-1|^2+N=1 .
$$

Thus $N\le1/2$ for one-sided incidence in this point model. Choosing $\lambda$ for $Y=1$ and $U=Z$ gives equality. This conversion efficiency requires tuning. The normalized distribution of the pair energy depends on $b$ through the integrand of $Y$. At $b=0$ the conditional mean shift equals the short-interaction expression above at any nonzero coupling.

For example, fix $r=1/2$. At $b=0$ the shift in units of $d$ is $1/[5(1+v)]>0$. At $b=1$ substitution of $u$ from zero to $\sqrt3$ gives

$$
 \frac{\Delta}{dN}=
 \frac{(6/5+v/2)\sqrt3-(2+v)\pi/3}
 {(3/2+v)\sqrt3-(2+v)\pi/3}<0.
$$

The denominator is a positive integral. The numerator is negative at zero and decreases with $v$. At $v=\sqrt{0.9996}$ these shifts are **+0.100010** and **−0.165828**. The sign changes even at fixed $U,\lambda\ne0$. One may separately tune the two models to the same conversion probability of one half. Knowing the conversion probability alone cannot fix which way energy flows.

There is an important failure in the zero-range model. For $b=0$, $Y=\lambda^2 Y_0$ and $Z=\lambda^2 Z_0$ grows as $\Lambda^{3/2}$ at fixed $K$. With fixed bare parameters and $\lambda\ne0$, the conversion probability then vanishes as $\Lambda^{-3}$. The conditional mean at finite cutoff is insensitive to closed channels, but no conditional observation exists at zero probability. One-energy tuning is no proof of renormalization over a range of incoming momenta. Neither the point model nor the finite-width sign example establishes a microscopic regulator-independent source.

## 4. Reproduction

Run **python3 -I -B clock.py** and **python3 -I -B certificate.py** with the numerical dependencies in the [guide](README.md). The former supports **--write**. It checks 112 Hann rows at two Gauss orders and compares a subset at phase range at most 90 with independent outgoing-speed integration and direct quadrature of the spatial amplitude. It also solves the full matching equations for a quadrature discretization of the contact continuum and compares 120 rows with the reduced formulas. The matching code integrates open and closed channels in speed coordinates. The two optimized conversions are additional tests.

* [clock.csv](clock.csv) lists $v,K/d,dL,N^{(1)}/\eta,\Delta^{(1)}/(\eta d),\Delta^{(1)}/(dN^{(1)})$ and $E^{(1)}/(\Omega N^{(1)})$. Each row assumes the cutoff covers the open channels. Only the two rows in the interval check have finite-coupling error bounds here.
* [contact.csv](contact.csv) lists $v,K/d,\Lambda/d,b$, whether $U$ is set to $Z$ (otherwise zero), $U,Y,Z,N,\Delta/(dN)$, parent transmission and parent reflection. The table fixes $\lambda^2\eta d^2=1$. A cutoff above the open channels affects the virtual contribution in the denominator.
