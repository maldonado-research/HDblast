# Can timing and conversion counts tell us which way energy flows?

Ricardo Maldonado · HDblast · 15 December 2026 · Research addendum · [Earlier scattering study](../HDBLAST_WORK_20261215/clock.md) · [Interval calculation](certificate.py) · [Independent numerical test](scattering.py)

**Even perfect knowledge of when the source would arrive freely and how many particles convert can leave the direction of energy transfer undetermined.** Here are two incoming quantum states for one fixed, energy-conserving interaction. They have identical free arrival-time distributions at the entrance, the same mean and variance of kinetic energy and exactly equal total conversion probabilities. One supplies a little energy to the particle pairs. The other takes the same amount back.

| Quantity | Source + | Source − |
|---|---:|---:|
| Mean incoming kinetic energy in gap units | 0.42 | 0.42 |
| Free arrival-time standard deviation in inverse gap units | 6.266 | 6.266 |
| Conversions per billion incident parents | 65.22 | 65.22 |
| Mean energy change per conversion, parts per billion of parent energy | +3.39 | −3.39 |

The entries are rounded estimates. The equalities follow from the state construction. The estimated size of the effect is tiny. The interval calculation bounds its absolute magnitude between **3.22 and 3.55 parts per billion** within this model. The two states have distinct energy spectra. The result concerns free entry statistics and asymptotic conversion totals measured on equivalent preparations. It imposes no equality on transit times, decay times, joint timing and energy measurements or exit distributions.

This example identifies a limitation of using a prescribed pulse duration and particle yield to estimate heating in HDblast. The independent quantity we need is the energy carried by the products or the recoil of the source. A temperature also requires a model of how those products scatter and redistribute energy. This AI-assisted study is theoretical. No observation of a higher-dimensional event enters the calculation.

## 1. Same Hamiltonian, two inputs

Use the [finite quantum source](../HDBLAST_WORK_20261215/clock.md) with $\hbar=1$. A parent of energy $\Omega=1/2$ and momentum $P=v\Omega$, $v=\sqrt{0.9996}$, can convert into a pair of energy $P+\sigma$. The gap is $d=\Omega-P$. A source coordinate $Q$ has kinetic energy $K=p^2/(2M)$, $M=md$ and $m=0.84$. The spatial coupling is $\sin^2(\pi Q/L)$ for $0<Q<L$ and zero elsewhere. Fix $q=dL=8$. The continuum has squared coupling $\eta(\sigma+dv)/(2\pi)$ for $0\leq\sigma\leq4d$ and $\eta=10^{-8}$. The cutoff, coupling and mass stay fixed.

Write $y=K/d=r+hx$, where $r=0.42$, $h=0.415$ and $-1\leq x\leq1$. All incident momenta are positive. For an incident energy $y$ let $N$ be the conversion probability, and $\Delta$ the total probability-weighted pair energy less $\Omega N$. Define the exact functions

$$
 n(x)=N/\eta,\qquad t(x)=\Delta/(\eta d).
$$

The time-independent scattering operator preserves total energy. Different incident energies contribute orthogonally to the outgoing channel probability and its energy integral. Average $N$ and $\Delta$ separately over the source, then divide. The monochromatic probabilities already include incident flux normalization. The energy change per conversion for a packet is bounded above by the incoming kinetic energy averaged **among converters**, since $\Delta(y)\leq K N(y)$ for each energy $K=d\,y$.

Use the unnormalized moments

$$
 \langle F\rangle=\int_{-1}^1 (1-x^2)^2 F(x)\,dx,\qquad
 \langle x^{2j}\rangle=\frac{16}{(2j+1)(2j+3)(2j+5)}.
$$

The odd polynomials $h_3=x^3-x/3$ and $h_5=x^5-5x/33$ are both orthogonal to $x$ in these moments. Define

$$
 A=-\frac{\langle t\rangle}{\langle x^2t\rangle},\qquad
 C=\frac{\langle n h_3\rangle}{\langle n h_5\rangle},\qquad
 H=h_3-C h_5,\qquad Z=\langle 1+A x^2\rangle .
$$

The two incident probability densities in $dx$ are

$$
 p_\pm(x)=\frac{(1-x^2)^2}{Z}\left[1+A x^2\pm20H(x)\right].
$$

The exact moment ratios specify the model-dependent preparations. Rounding these ratios makes the match approximate. Section 3 checks the denominators and establishes $27<A<29$ and $1<C<1.2$. For $z=x^2$ the expression $z-Cz^2$ lies between $-0.2$ and $0.25$. Thus $|H|\leq0.382|x|$, and both brackets exceed $1-(20\cdot0.382)^2/(4\cdot27)>0.45$. These are positive inside the band. Oddness and orthogonality to $x$ give unit normalization and mean $y=r$. Reflection about the mean gives identical even central moments.

## 2. What the measurements miss

Choose real nonnegative energy amplitudes $f_\pm(y)=\sqrt{p_\pm((y-r)/h)/h}$, zero outside the band. They vanish linearly at its endpoints and have square-integrable first derivatives. Use the right-moving free Kijowski arrival law at $Q=0$ with dimensionless time $\theta=d\,t_{\rm entry}$, as reviewed by [Roncallo et al.](https://arxiv.org/abs/2205.02219). The energy representation absorbs the speed factor of the momentum representation. The arrival density in $\theta$ is the squared magnitude of

$$
 B_\pm(\theta)=\frac{1}{\sqrt{2\pi}}\int f_\pm(y)e^{-iy\theta}\,dy .
$$

Because $f_-(y)=f_+(2r-y)$, one has $B_-(\theta)=e^{-2ir\theta}B_+(\theta)^*$. This proves equality of the entire free timing distribution. It is specific to the chosen reference point and observable. The second moment of this distribution is $\int |f_\pm'(y)|^2dy$ by Parseval.

The total conversion probabilities agree since $\langle nH\rangle=0$. The even part of the transfer vanishes since $\langle t(1+A x^2)\rangle=0$. Hence

$$
 \frac{N_\pm}{\eta}=\mathcal P=\frac{\langle n(1+A x^2)\rangle}{Z},\qquad
 \frac{\Delta_\pm}{\eta d}=\pm\frac{20J}{Z},\qquad J=\langle tH\rangle .
$$

Only a nonzero $J$ gives the required ambiguity. The interval test yields $2.83\times10^{-5}<J<3.11\times10^{-5}$ and $6.515<\mathcal P<6.530$. Consequently the choice of sign matters even after every listed measurement is specified. The fractional energy shift is $\Delta_\pm/(\Omega N_\pm)=\pm(1-v)20J/(Z\mathcal P)$.

## 3. How the sign is bounded

The [interval program](certificate.py) computes the first Born moments and bounds all further conversions. Here $u=\sqrt{2y/m}$, $D=1+y$, and $z$ is the signed outgoing momentum divided by $d\sqrt{2mD}$. Set $S=D(1-z^2)=\sigma/d$ and $\xi=q\sqrt{2m}(\sqrt y-z\sqrt D)$. The centered transform is $W(\xi)=\int_0^1\sin^2(\pi s)\cos[\xi(s-1/2)]ds$. Summing the two outgoing directions in the earlier study at incident speed $u$ gives

$$
 (n_1,t_1)=\frac{m q^2}{2\pi}\sqrt{\frac{D}{y}}
 \int_{-1}^1(S+v) W(\xi)^2(1,S-1)\,dz .
$$

For the error use

$$
 Y=\frac{\sqrt{2mD}}{2\pi}(2D/3+v),\qquad
 R=\frac{\sqrt{2m(4-D)}}{2\pi}[D+v+(4-D)/3],\qquad
 b=\frac{\eta q^2(Y+R)}{4u}.
$$

In gap units $Y,R$ bound the open and closed channel propagators after spectral integration and removal of $\eta$. The parent Green function contributes $1/u$ and the integrated spatial profile is $q/2$. The resulting integral operator has sup norm at most $b<2\times10^{-5}$. Its Neumann series bounds the parent-wave correction by $b/(1-b)$. Multiplying this correction by the integrated profile bounds the error in each outgoing overlap. Taking the difference of squared magnitudes and including both directions gives

$$
 \max(|n-n_1|,|t-t_1|)\leq\frac{2Y(q/2)^2}{u}[(1-b)^{-2}-1].
$$

The same bound applies to transfer because $|S-1|\leq1$ on this band. The program integrates an upper bound for each moment error on 2,048 interval cells, multiplying by the absolute moment weight. It then evaluates the exact moment ratios with these errors included.

### Quadrature control

Substitute $\tau=\sqrt y$ to remove the inverse speed. Map $\tau$ affinely from the standard interval with radius $\ell=(\sqrt{0.835}-\sqrt{0.005})/2$. The transformed prefactor is $m q^2\ell\sqrt D/(\pi h)$. The code encloses all 112 Legendre roots by sign changes on disjoint intervals and encloses their weights by the recurrence. It integrates each variable by that rule using 135 decimal digits of interval arithmetic.

On the product of the two Bernstein ellipses of parameter 2 in the standardized variables one has $|z|\leq1.25$, $|\tau|<1.03$, $|\operatorname{Im}\tau|<0.32$, $\operatorname{Re}D>0.89$ and $|\sqrt D|<1.44$. Thus $|S|<5.3$, $|x|<3.57$ and $|\xi|<30$. The integral representation makes the transform entire and gives $|W|^2\leq e^{30}/4$. The four moment multipliers, including $(1-x^2)^2$, have modulus below $1.2\times10^5$. The prefactor is below 104. A conservative common integrand bound is $e^{110}$.

The univariate Chebyshev tail after degree $2k-1$ is bounded by $4e^{110}2^{-2k}$ using the geometric series at ellipse parameter 2. Integration and the positive Gauss rule each have norm 2. Polynomial exactness and a sum of two one-coordinate errors bound the tensor error by $64e^{110}2^{-2k}$ at $k=112$. This error is included before division. Decimal endpoints printed by the code are for orientation. The comparisons are made on intervals. The result depends on the model and the numerical implementation.

## 4. Independent numerical test and limits

[The second program](scattering.py) integrates the spatial profile directly for a Born comparison. It then solves the coupled second-order channel equations, discretizing the open and closed spectra in speed. Each constant slab uses an exact map from endpoint values to outward derivatives, with outgoing or decaying exterior solutions. Matching slabs and extrapolating four midpoint meshes gives the probabilities. The finer pass uses 88 incident energies, 22 nodes in each sector and up to 128 slabs. It gives $A\approx28.306751$, $C\approx1.16445913$, $J\approx2.970515\times10^{-5}$. Refinement changed $\Delta_+/(\eta d)$ by about $2.01\times10^{-12}$. This calculation estimates magnitudes independently of the interval procedure.

Run the following in this directory using Python 3.12 and the dependencies pinned by [the workflow](../../.github/workflows/timing.yml).

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B certificate.py
OPENBLAS_NUM_THREADS=1 python3 -I -B scattering.py
~~~

The printed shifts are in parts per million. Multiply by 1,000 for parts per billion. This supplement follows the [archived study](https://zenodo.org/records/25228049) and was prepared separately. It uses a static auxiliary source and a fixed high-energy cutoff. Exact matching is a constructed example, with no claim that a natural source would prepare this pair. A different spectrum, measurements of recoil or energy-resolved counts could distinguish the inputs. A next step is to bound how well a finite-resolution recoil measurement can determine the transfer under changes of the source spectrum.
