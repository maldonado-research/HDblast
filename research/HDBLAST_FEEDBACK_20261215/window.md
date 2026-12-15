# What happens below the old low-momentum cutoff?

[Study guide](README.md) · [Response tests](response.md) · [One-dimensional check](window.py) · [Direct quadrature](window_verify.py)

**Opening new final states changes the answer.** A finite emission interval can lower the initial inverse momentum per emitted pair while making its next statistical correction singular. Whether that correction is finite depends on the distribution of scattering exposure since the first emission.

This calculation concerns a prescribed pulse and one subsequent evaluation on a waiting population. It neither predicts an infinite collision count nor selects a physical emission law for HDblast.

## 1. A specified finite-time amplitude

Use a frozen background with the initial comoving parent energy $E=1/2$, momentum $Q=\sqrt{0.9996}/2$ along the positive third axis and mass $0.01$. Use the [same time unit](response.md) and interval length

$$
 U=\frac{2(e^{0.001/2}-1)}{20g}=98.06373\ldots,\qquad g=5.1\times10^{-7}.
$$

Freeze the energies and vertex over this interval. This is a separate flat-space benchmark. There is no bound here on errors from expansion during production. Work at leading order in a weak external coupling with **real switching function** $b(u)$ supported in $[0,U]$, nonzero and square integrable. Assume an initially empty final sector. Take two massless outgoing particles with scalar momentum magnitude $k$ and lepton momentum magnitude $r=|\mathbf Q-\mathbf k|$. Choose the spin channel with weight $r+p_z$ for lepton longitudinal momentum $p_z$. For example, project the two-component spin sum $rI+\boldsymbol\sigma\cdot\mathbf p$ onto the positive third-axis spinor. All other vertex factors are constant. This channel reproduces the chosen on-shell angular law. A general parent ensemble need not select it.

The spatially uniform interaction enforces three-momentum conservation. The first-order time integral gives a line in the mismatch $s-E$, where $s=k+r$. Divide its square by $2\pi\int b^2du$ to compare per unit integrated squared coupling. The normalized line is

$$
 \mathcal L(\omega)=\frac{|\int_0^U b(u)e^{i\omega u}\,du|^2}{2\pi\int_0^U b(u)^2du}.
$$

It is even and has unit integral. Require $\int_Q^\infty s^2\mathcal L(s-E)ds<\infty$ so that the final energy is finite. A smooth pulse vanishing at both ends can satisfy this. Abrupt rectangular switching gives a squared sinc tail with divergent number and energy in this model. The external drive can do work. Free daughter energy alone need not equal the energy of the lost parents.

Integrate the momentum delta function in $d^3k\,d^3p/(4kr)$ and substitute $|d\cos\theta|=r\,dr/(Qk)$ for the scalar angle relative to the parent. The remaining measure is proportional to $dk\,dr$. Put $x=k-r$. The domain is $s\ge Q$ and $-Q\le x\le Q$. Since $p_z=(Q^2+r^2-k^2)/(2Q)$, the spin weight is

$$
 r+p_z=\frac{(s+Q)(Q-x)}{2Q}.
$$

The Jacobian from $s,x$ is $1/2$. At fixed $s$ the integral of the spin weight over $k$ equals $Q(s+Q)/2$. Compare to the energy-conserving line $\delta(s-E)$. With $d=s-Q$, the yield ratio $R_N$ and the normalized probability density $f$ for $d$ are

$$
 R_N=\int_0^\infty\frac{2Q+d}{E+Q}\,\mathcal L(d+Q-E)\,dd,\qquad
 f(d)=\frac{(2Q+d)\mathcal L(d+Q-E)}{(E+Q)R_N}.
$$

At fixed $d$, write $k=d/2+q$ and $r=d/2+Q-q$, with density $2(Q-q)/Q^2$ on $0\le q\le Q$. Setting $s=E$ gives exactly the marginal $w_H$ of [the immediate law](optical.md). The two marginal densities at a common momentum sum to $2/Q$ throughout the allowed band. Consequently the mean inverse sum per pair at fixed $d$ is

$$
 J(d)=\mathbb E[1/k+1/r\mid d]=\frac{2}{Q}\log(1+2Q/d).
$$

## 2. A bound independent of the pulse shape

By Cauchy–Schwarz, $\mathcal L\le U/(2\pi)$. The allowed half-line starts at $Q-E<0$ in the line coordinate and therefore contains at least half the mass. Before multiplying by $2Q+d$ the conditional density is bounded by $1/w$, where $w=\pi/U$. Reweighting by the increasing function $2Q+d$ can only decrease the probability of $d\le y$ for every $y$. Thus the final cumulative distribution satisfies

$$
 F(y)=\int_0^y f(d)\,dd\le\min(1,y/w).
$$

In particular $d$ is stochastically at least uniform on $[0,w]$. Apply the ordering to $s=Q+d$ and the decreasing $J(d)$. On this interval use $\log(1+2Q/d)\le\log(1+2Q/w)+\log(w/d)$. The uniform average of the last term is one. Hence

$$
 \mathbb E s\ge Q+w/2>0.5159,\qquad
 \frac{\mathbb E J(d)}{J(E-Q)}
 \le\frac{1+\log(1+2Q/w)}{\log((E+Q)/(E-Q))}<0.488 .
$$

This compares **per emitted pair**, allowing the number emitted to change. The positive energy excess exceeds 3.18% of $E$ per pair. A closed model would have to account for this energy. A drifting carrier phase, a complex envelope or an angle-dependent switching time could invalidate the half-mass step.

For a momentum $y<Q$ the summed marginal density is $2F(2y)/Q\le4y/(Qw)$. Below $Y=0.000600072$, the scale of the [band of special interest](scales.md), the expected number of daughters per pair is less than $0.000045$ and their contribution to the mean inverse sum is less than $0.15$. This first inverse integral is finite all the way to zero momentum.

## 3. Numerical example and an independent integration

Take $b(u)=\sin^2(\pi u/U)$ on the specified interval. With $v=(s-E)U/(2\pi)$ the line measure is

$$
 \mathcal L(s-E)\,ds=\frac{2}{3}
 \left[\frac{\sin(\pi v)}{\pi v(1-v^2)}\right]^2dv ,
$$

using continuous limits at the removable singularities. The first calculation uses this expression, resolves the logarithm at $d=0$ by a fourth power substitution and changes the upper limit in $v$ from 64 to 256. The second integrates the time envelope directly, samples both daughter orientations in the logarithm of the smaller momentum and refines the time, energy and daughter quadratures independently of the first method. Both give the following estimates.

| Quantity | Energy-conserving line | Smooth pulse |
|---|---:|---:|
| Pair yield relative to local emission | 1 | 0.515958 |
| Mean total free energy per pair | 0.500000 | 0.530235 |
| Mean inverse sum per pair | 36.84793 | 15.67467 |
| Inverse sum per pair relative to local emission | 1 | 0.425388 |
| Total inverse input relative to local emission | 1 | 0.219482 |

The two methods agree within $10^{-6}$ relative in the reported quantities. The quadratures are numerical checks. The shape-independent inequalities in §2 follow from the analytic argument and rational comparisons.

## 4. One statistical insertion can still be singular

Form an illustrative batch of $N_b=2C(0.001)^2$ pairs with $C=0.000663201231$, in the [earlier count units](model.md). This fixes the number by choice. Its energy is $N_b\mathbb E s$. Use isotropically distributed parent axes, uniform populations within each species and independent sampling of occupied modes. We evaluate a second source of the same spectral shape on this population once. For this diagnostic alone impose the [matched statistical bracket](optical.md) with constant $0.01\le P\le1$, even away from $s=E$. The pulse amplitude by itself supplies no derivation of that closure.

Let $\phi_H,\phi_L$ denote scalar and lepton probability densities. For momentum $p$, integrate from $d_-=\max(0,2(p-Q))$ to $2p$ to obtain

$$
 \phi_H(p)=\frac1{Q^2}\int_{d_-}^{2p}(2Q+d-2p)f(d)\,dd,\qquad
 \phi_L(p)=\frac1{Q^2}\int_{d_-}^{2p}(2p-d)f(d)\,dd.
$$

Assume $f(0)>0$. This holds for every nonzero nonnegative window here, because $(E-Q)U<0.01$ and the phases in the threshold transform lie in a common open semicircle. Compact support gives smoothness in frequency. As $p$ approaches zero,

$$
 \phi_H(p)=\alpha p+O(p^2),\quad \alpha=4f(0)/Q,\qquad
 \phi_L(p)\le Q^{-2}\int_0^{2p} F(d)\,dd\le 2p^2/(wQ^2).
$$

The lepton bound holds at all momenta by extending its integral down to zero. The scalar second inverse moment diverges logarithmically. For the ballistic batch define

$$
 h(p)=10\beta N_b\phi_H(p)/p^2,\qquad
 \ell(p)=(40\beta N_b/12)\phi_L(p)/p^2,\qquad \beta=1.4773856488888 .
$$

Thus $\ell<0.000002<P$ but $h$ grows as $1/p$. With $G=1-\ell(r)+h(k)(1-\ell(r)/P)$ the mean pair multiplier stays finite. In contrast, impose a small scalar cutoff $\varepsilon$ only on the second sample. Its inverse input behaves as

$$
 \mathbb E\left[\mathbf 1_{k>\varepsilon}(1/k+1/r)G\right]
 =10\beta N_b\alpha^2(1-\ell(Q)/P)\log(1/\varepsilon)+O(1).
$$

Indeed $|r-Q|\le k$ and $\ell$ is locally Lipschitz at $Q$. The scalar contribution per $dk$ from the stimulated term is the displayed coefficient divided by $k$, up to a bounded error. The lepton corner $r\to0$ has $k$ bounded away from zero and is integrable. For the smooth pulse and $P=0.01$ the coefficient is about $0.0005101$. A mathematical divergence at arbitrarily small momenta can have a modest effect at a finite cutoff. Finite rescaling to fix the net count cannot remove this logarithm.

## 5. A criterion for the effect of prior scattering

Allow different batches with the **same spectral shape**, and a probability distribution $\mu$ of accumulated optical depths $z\ge0$, independent of momentum at birth. Survival at momentum $p$ for a batch is $e^{-z/p}$ as in the [first collision model](optical.md). Multiply both occupations above by the appropriate survival average $S(p)=\int e^{-z/p}d\mu(z)$. Keep the second source unchanged apart from these occupations.

The inverse input is now finite **if and only if**

$$
 \int\log_+(1/z)\,d\mu(z)<\infty .
$$

Here $\log_+ x=\max(0,\log x)$ and an atom at zero gives infinity. To prove the criterion, $\ell<P$ with a uniform margin and $\phi_H(k)/k\to\alpha>0$ reduce finiteness to $\int_0^\epsilon S(k)\,dk/k$ for any sufficiently small $\epsilon>0$. Interchanging nonnegative integrals yields the $\mu$ average of $E_1(z/\epsilon)=\int_{z/\epsilon}^\infty e^{-x}dx/x$. This equals $\log(1/z)+O(1)$ near zero and is bounded away from that endpoint. This proves both directions.

A bounded density of depths near zero suffices. For example, continuous bounded injection up to observation and a strictly positive continuous optical rate there give this property if the earlier population has already accrued positive depth. Absence of an atom alone is insufficient. A probability density $1/[z\log^2(1/z)]$ on $0<z<e^{-1}$ has infinite mean logarithm.

This result identifies a missing check for extending a fixed-band calculation to a finite-width source. It does not show that a kinetic equation with a time-dependent spectrum, memory, inverse reactions or a medium mass has this divergence. Such an equation must derive emission and survival consistently and include the energy budget of the interaction.
