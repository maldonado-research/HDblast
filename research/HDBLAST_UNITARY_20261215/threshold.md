# A short release with a strict energy budget

[Study guide](README.md) · [Exact checks](threshold.py) · [A positive example](example.md) · [Adding a store](reservoir.md)

How efficiently could a single parent release free pairs if the source supplied no net energy? In the channel below, any complex time dependence is allowed. At the chosen duration the answer is **less than $4\times10^{-43}$ per unit exposure**. A small amount of extra energy, uncertainty in the spectral shape or a longer duration can change the bound considerably.

## Physical assumptions and normalization

Use the [model and units](energy.md) with $E=1/2$, $Q=\sqrt{0.9996}/2$, $\delta=E-Q$ and duration $U<98.064$. The continuum starts empty. Each pair has energy $s=Q+d$ for $d\ge0$. The time dependence of its production amplitude separates from its spectral weight. In the single parent case integration of the pair equation gives, up to a phase,

$$
 f(t)=g h(t)p(t)e^{-i\delta(t-U/2)},\quad
 F(d)=\int_0^U f(t)e^{id(t-U/2)}dt,\quad
 P=\|F\|_w^2=\int_0^\infty w(d)\|F(d)\|^2\frac{dd}{2\pi}.
$$

Here $p$ is the exact parent amplitude in the rotating frame. With exposure $\mathcal A=\int_0^U|g h|^2dt>0$, probability conservation gives $\|f\|_2^2\le\mathcal A$. Define $Y=P/\mathcal A$. A bound on $P/\|f\|_2^2$ also bounds $Y$ whenever $P>0$. **This ratio is not a probability.** The exposure convention holds the spectral normalization fixed at $w(\delta)=1$.

Assume $w(d)=(2Q+d)/(E+Q)$ for $0\le d\le b$. Above $b$ allow any nonnegative weight such that number and energy are finite. Define the conditional mean $\bar d=\|\sqrt d\,F\|_w^2/P$. We first bound $Y$ if $\bar d\le D$. With the interaction off at release, no other energy sources and no positive net work, the [balance](energy.md) gives $\bar d\le\delta<0.000100011$. A positive premium of $r$ percent means allowing $\bar s\le E(1+r/100)$, where $\bar s=Q+\bar d$.

| Allowed premium (% of $E$) | Required band $b$ | Order $m$ | Floor $\mu$ | Strict upper bound on $Y$ |
|---:|---:|---:|---:|---:|
| 0 | 0.02 | 16 | 0.00010598 | $4\times10^{-43}$ |
| 0 | 0.5 | 84 | 0.00010122 | $4\times10^{-114}$ |
| 0 | 1.75 | 158 | 0.00010070 | $10^{-131}$ |
| 0.1 | 0.02 | 6 | 0.0006753 | $6\times10^{-11}$ |
| 0.2 | 0.02 | 4 | 0.0013886 | $4\times10^{-6}$ |
| 0.4 | 0.02 | 3 | 0.0022540 | 0.008 |
| 0.5 | 0.046 | 4 | 0.0031938 | 0.0071 |
| 0.7 | 0.042 | 3 | 0.0047334 | 0.099 |

Thus if the channel is trusted to $b=0.046$, a yield of 0.01 requires over 0.5% extra mean energy per pair, and a yield of 0.1 requires over 0.7%. These are necessary conditions. The orders were chosen for useful bounds, with no claim of optimality. A [17-bin construction](example.md) shows the zero-premium condition can have a tiny positive yield for an abstract complex pulse with a hard cutoff.

## Why it is so costly to stay close to threshold

Over a short time, $F$ can be approximated accurately on a short band by a low-degree polynomial. A polynomial of that degree cannot put enough of its squared norm near zero to meet the specified mean. Thus the whole accepted signal has to be comparable in size to the approximation error.

**1. Polynomial floor.** Interpolate $F$ on $[0,b]$ at the $m$ shifted Chebyshev zeros by a polynomial $J$ of degree below $m$. Set $J=F$ outside. In the unweighted orthonormal shifted Legendre basis, compression of multiplication by $d$ to degrees below $m$ gives a real symmetric tridiagonal matrix. Its leading $j$-dimensional characteristic polynomial is the monic shifted Legendre polynomial of degree $j$, by the identical three-term determinant recurrence with initial constant 1. Hence each leading minor after subtracting $\mu I$ has the sign of $P_j(1-2\mu/b)$, with $P_j(1)=1$.

All these signs are positive for the listed rows. [Exact recurrence](threshold.py) checks this by multiplying $P_j(p/q)$ by $j!q^j$. [Independent checks](example.py) use binomial expansion and, through order 16, exact elimination of the monomial Gram matrix. Positive definiteness gives the unweighted mean floor $\mu$. Weighting by a nondecreasing $w$ can only increase the mean, since the covariance of $d$ and $w(d)$ under the measure proportional to $\|J(d)\|^2 dd$ is nonnegative. Above $b$ one already has $d\ge b>\mu$. Thus $\|\sqrt d\,J\|_w\ge\sqrt\mu\|J\|_w$.

**2. Error.** The triangle inequality, with $F-J$ confined to the band, gives

$$
 (\sqrt\mu-\sqrt D)\|F\|_w\le(\sqrt\mu+\sqrt b)\|F-J\|_w .
$$

By Cauchy–Schwarz, $\|F^{(m)}\|_\infty\le \sqrt{U/(2m+1)}(U/2)^m\|f\|_2$. The interpolation error is bounded pointwise by this derivative bound times the absolute nodal product divided by $m!$. For a complex or Hilbert-valued transform, project onto the real direction of the error at the point in question and apply the real scalar remainder theorem. The nodal product is $2(b/4)^m T_m(2d/b-1)$ with $T_m$ the Chebyshev polynomial of the first kind. Its Chebyshev factor squared has uniform mean $(1-1/(4m^2-1))/2<1/2$ by elementary integration. The normalized affine-weight mean is identical by symmetry. With $\bar w=b^{-1}\int_0^b w(d)dd$, this gives for $D<\mu$

$$
 \boxed{Y\le
 \left(\frac{\sqrt\mu+\sqrt b}{\sqrt\mu-\sqrt D}\right)^2
 \frac{Ub\bar w}{\pi(2m+1)}
 \left[\frac{(bU/8)^m}{m!}\right]^2.}
$$

The script uses rational arithmetic with integer square-root brackets, a lower bound on $\pi$ from Machin's formula and outward bounds on $U$ and $\delta$. For $b=0.02$ at zero premium the computed upper bound is below $3.369\times10^{-43}$.

## Extensions and sensitivity

* **Expansion of one level.** In the lab frame let the parent energy be $\Omega(t)=\sqrt{Q^2+0.01^2 a(t)^2}$ with $a(t)=(1+10\gamma t)^2$, $\gamma=5.1\times10^{-7}$. Keep fixed massless comoving pair energies, the same separable vertex and no storage. Include the parent phase in $f$ and count **all** explicit time dependence in the interaction as vertex work. The work from the varying diagonal is $\int\dot\Omega(1-P(t))dt$. Subtracting the surviving parent's energy at the end gives
  $$
  P(U)(\bar s-\Omega(U))=W_{\rm vertex}-\int_0^U\dot\Omega(t)P(t)dt .
  $$
  Thus for nonpositive vertex work and zero endpoint interaction energies, $\bar d\le\Omega(U)-Q<0.000100212$. The first row still gives $Y<4\times10^{-43}$, now with a computed bound below $3.611\times10^{-43}$. This projected single level omits the negative-frequency component of the [earlier Dirac calculation](../HDBLAST_FEEDBACK_20261215/spin.md). The statement concerns comoving energy in a prescribed background.
* **Several final channels.** A direct sum works with a common $\mu$ and the largest bound on $\bar w$ among the channels, even if only the combined mean is known. For the opposite spin weight $w=d/\delta$ the mean weight at $b=0.02$ is below 100. With each channel normalized on shell and exposures summed, the static zero-premium upper bound becomes $4\times10^{-41}$.
* **Auxiliary dynamics.** If the pair equation is $i\dot c=(x+H_A(t))c+v(d)G(t)p(t)$ with an energy-independent auxiliary propagator $V_A$, replace $g h p$ in $f$ by $V_A(U,t)G(t)p(t)$. For $\|p(t)\|\le1$ use $\int\|G(t)\|_{\rm op}^2dt$ as exposure. The Fourier bound still applies at fixed mean. The energy condition must now count work, interaction and any [loss of stored energy](reservoir.md).
* **An imperfect spectral model.** Suppose the physical transform is $F+R$ with $\|R\|_{w,[0,b]}\le0.001\|f\|_2$. Impose the same static zero-premium condition on the total. Interpolate $F$ on the band and take $J=F+R$ outside. The error bound gains $0.001\|f\|_2$ before applying the triangle inequality. For $b=0.02$, $m=4$, $\mu=0.0013886$, the square-root prefactor is below 6.555 and the resulting bound is only $Y<0.0000465$. This is a worst-case guarantee. It predicts no particular enhancement.

Preexisting pairs, multiple collisions, an energy-dependent drive, or changes in the continuum dispersion can alter the Fourier representation. No small residual has been established for a cosmological plasma.

## For an ordinary pulse of one sign, positive work is unavoidable

For real $\lambda(t)=g h(t)$ of fixed sign (or constant complex phase with its conjugate in the reverse vertex), put $M=\int_0^U|\lambda|dt>0$ and $k=\|v\|M$. Assume a fixed square-integrable coupling vector, the same one-level model with constant or monotonically increasing energy as above, no store, and zero endpoint interaction energies. Then the external interaction must do **strictly positive mean work**, even at very small yield, in each of these ranges.

| Upper limit on $k$ | Required band $b$ | Lower bound $D$ on $\bar d$ | Lower bound on $W_{\rm vertex}/(PE)$ |
|---:|---:|---:|---:|
| 1 | 0.020 | 0.0069 | 1.35% |
| 1.5 | 0.020 | 0.0052 | 1% |
| 2 | 0.015 | 0.0024 | 0.45% |

To see this, remove the free parent phase and choose the overall vertex phase so $\lambda\ge0$. In this frame $|p(t)-1|\le\|v\|^2(\int_0^t\lambda)^2/2$ by integrating the pair equation, then the parent equation. Thus $\int\lambda|p-1|\le Mk^2/6$. On $D\le d\le b$ the phase measured from the midpoint is the integral of $d-(\Omega(t)-Q)$ from $U/2$ to $t$. Its magnitude is at most $d U/2$ there. Take the real projection and use $\cos y\ge1-y^2/2$. Then

$$
 |F(d)|/M\ge 1-k^2/6-1203 d^2>0
$$

on that interval. Below $D$ use $|F|\le M$. Since $w$ increases up to $b$, divide the signed first moment about $D$ by $M^2 w(D)$ and omit the nonnegative contribution from $d>b$. Apart from the common factor $1/(2\pi)$ it is at least

$$
 \int_D^b (d-D)(1-k^2/6-1203d^2)^2\,dd-D^2/2>10^{-7}.
$$

[Exact integration](threshold.py) verifies all three inequalities. This also ensures $P>0$. The work bounds follow from $\bar d>D$ and $\Omega(U)-Q<0.000100212$. Unlike the general yield bound, this argument relies on a common sign and an upper limit on integrated coupling. The [cutoff-2 squared sine result](driven.md) exploits the full prescribed spectrum and pulse for a sharper lower bound.
