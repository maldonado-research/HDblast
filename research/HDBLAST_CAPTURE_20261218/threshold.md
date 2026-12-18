# How a small donor mismatch destroys a threshold state

**HDblast • 18 December 2026 • Internal spectrum**

An initially antisymmetric excitation can retain more than half its probability on two perfectly matched donors. A 1% shift in each bare energy in opposite directions reduces the long-time donor probability below 0.023%. Yet at least 9.5% survives on the donors throughout the first 100 model time units. How can both statements be true?

A pole at the bottom of a continuum loses its exact symmetry protection. The remaining narrow resonance has an energy displacement of order $h^2$ and a width of order $h^3$, where $h$ is the half-splitting. The limits of large time and small splitting need not commute. This note gives a scaling limit for the donor probabilities, an exact finite-time bound, and a test by energy-resolved quadrature.

This is a separate one-excitation experiment. A shared free pair lattice replaces the separate relative coordinates of the mobile-pair study. We omit the passing particle and its two environments. There is no simultaneous second pair, expansion or plasma. The bare energies, preparation and contact law are assumptions. In particular the coupling is tuned exactly at $h=0$.

## A common field and two distinguishable paths

Work in $\mathbb C^2\oplus\ell^2(\mathbb Z^3)$ with unit lattice spacing and $\hbar=1$. The donor states are $D_1,D_2$. Write $u,v$ for the pair states at the origin and at a nearest neighbor. Use
$$
 a=6J=0.48,\quad d=1/8,\quad g=\sqrt{ad},\quad
 K=J(6I-\mathcal A),\quad V=(u,v),
$$
where $\mathcal A$ is nearest-neighbor adjacency. In this note $d$ denotes **energy**. The companion parity calculation uses $\delta$ for the same energy and $d$ there denotes $a$ here. Hold $g$ fixed while changing $0\le h\le 0.0025$. The Hamiltonian, initial state and measured probability are
$$
 H_h=\begin{pmatrix}
 \operatorname{diag}(d+h,d-h)&gV^*\\gV&K
 \end{pmatrix},\qquad
 D_-=(D_1-D_2)/\sqrt2,\qquad
 S_h(t)=\|P_D e^{-itH_h}D_-\|^2 ,
$$
with $P_D$ the projection onto **both** donors. This bounded self-adjoint operator conserves total probability. The pair band is $[0,2a]$.

Let $\mu$ be the spectral probability measure of $K$ at the origin. It is the law of $2J\sum_{i=1}^3(1-\cos k_i)$ for uniform momentum in $[-\pi,\pi]^3$. All six mixed measures with a nearest neighbor agree by symmetry. Averaging their contact vectors gives $(1-K/a)u$. Thus the contact measures of $(u\pm v)/\sqrt2$ are
$$
 d\mu_\pm(E)=[1\pm(1-E/a)]d\mu(E).
$$
This interference factor distinguishes a shared field from two independent copies with the same one-point spectrum.

Use the normalized one-site transform
$$
 W(z)=\int \frac{a}{E-z}\,d\mu(E),\qquad
 W_0=W(0-),\qquad 1.516386059146<W_0<1.516386059152.
$$
The walk-counting proof and rational checker are in watson.md and watson.py. In the basis of even and odd donors, elimination of the pair gives the donor block of $(H_h-z)^{-1}$ as $F(z)^{-1}$ with
$$
 F(z)=\begin{pmatrix}F_+(z)&h\\h&F_-(z)\end{pmatrix},
 \qquad
 \begin{aligned}
 F_+(z)&=d-z-d[(2-z/a)W(z)-1],\\
 F_-(z)&=-z[1+(d/a)W(z)] .
 \end{aligned}
$$
These formulas follow by integrating $g^2/(E-z)$ against the two weighted measures. The physical boundary value approaches from $\operatorname{Im}z>0$.

## Which terms can remain forever?

Set $A=1+dW_0/a$, $B=2d(W_0-1)$. Both are positive. Below and above the band $F'(E)\le-I$, since differentiating the eliminated term contributes a negative semidefinite form. At the lower edge
$$
 F(0-)=\begin{pmatrix}-B&h\\h&0\end{pmatrix}.
$$
For $h>0$ this matrix has one negative and one positive eigenvalue. Since $F$ is positive far below the band, there is exactly one negative energy $-y$. At $h=0$ the negative-energy state is even. The additional zero at the edge is a genuine odd eigenstate. For odd donor amplitude one its lattice part is $-gK^{-1}(u-v)/\sqrt2$. The squared norm of that part is
$$
 g^2\int E^{-2}\,d\mu_-(E)=(d/a)W_0<\infty.
$$
The threshold eigenstate has donor probability $Z_-=1/A$. For $h>0$ the invertible edge matrix precludes it. A pure lattice eigenvector cannot occur because the free dispersion has no level set of positive volume.

At $2a+$ use $W(2a+)=-W_0$. The two diagonal entries are $2(d-a)$ and $2dW_0-2a$. Both remain strictly negative even after adding $|h|$. This excludes an upper pole.

Inside the band the two weighted measures have positive densities. On each compact interior interval they have a uniform positive lower bound, since each energy has a regular momentum patch, even at an internal critical energy. The negative imaginary part of $F$ therefore dominates a positive multiple of the identity as the boundary is approached. This bounds $F^{-1}$ locally, which by the Poisson integral representation excludes singular donor mass there. At an endpoint any singular mass would have to be atomic. The pole analysis has treated both. The donor amplitudes of the continuous part tend to zero by the Riemann–Lebesgue lemma. This reasoning requires no assumption of exponential decay.

For $h>0$ write the unit donor direction of the negative-energy eigenstate as $p=(1,q)^T/\sqrt{1+q^2}$ and its total donor probability as $Z$. Then
$$
 q=-h/F_-(-y),\qquad
 Z=\big[1+g^2\|(K+y)^{-1}Vp_{\rm site}\|^2\big]^{-1}.
$$
Here $p_{\rm site}$ is $p$ transformed back to the two original donor sites. The state initially occupies $D_-$. Its overlap squared with the bound state is $Zq^2/(1+q^2)$. Measuring donors once more gives
$$
 S_h(\infty)=Z^2q^2/(1+q^2)\quad (h>0),\qquad
 S_0(\infty)=A^{-2}.
$$
The notation denotes a probability limit. Since $y$ approaches the nonzero even binding energy as $h$ tends to zero, the former tends to zero quadratically. At fixed finite time $H_h$ tends to $H_0$ in norm. Hence the two orders of limits give different results.

## A finite-time check independent of spectral fitting

The initial odd state at exact symmetry has spectral mass $1/A$ at zero. All remaining mass is $1-1/A$. By the reverse triangle inequality, and then the Duhamel bound $\|e^{-itH_h}-e^{-itH_0}\|\le h|t|$,
$$
 S_h(t)\ \ge\ \max(0,2/A-1-h|t|)^2 .
$$
At $h=0.00125$ this exceeds $0.095$ through time 100. In contrast, $S_h(\infty)<0.00023$. The latter inequality follows from a short positive series estimate, without solving for the pole. Put $y_0=0.047$, $x=y_0/a$ and
$$
 L=\sum_{k=0}^{13}\frac{\langle u,(\mathcal A/6)^{2k}u\rangle}{(1+x)^{2k+1}}\le W(-y_0).
$$
The even entry $F_+(-y_0)$ is strictly negative by replacing $W(-y_0)$ by $L$, so $y>y_0$. The odd entry increases with $y$, giving $|q|\le h/(y_0+dxL)$. The pole equation, $\|Vp_{\rm site}\|=1$ and Cauchy–Schwarz imply
$$
 Z\le [1+(d+y_0-h)^2/g^2]^{-1}.
$$
Indeed $g^2\langle Vp_{\rm site},(K+y)^{-1}Vp_{\rm site}\rangle\ge d+y-h$. Using $Z^2 q^2$ as an upper bound proves the claim by rational arithmetic in shared.py.

| Half-split $h$ | Negative pole | Threshold donor weight | Late donor probability from $D_-$ |
|---:|---:|---:|---:|
| 0 | −0.047228806 | 0.71690128 | 0.51394744 |
| 0.0000125 | −0.047228807 | 0 | $1.36945\times 10^{-8}$ |
| 0.000125 | −0.047228952 | 0 | $1.36945\times 10^{-6}$ |
| 0.00125 | −0.047243430 | 0 | $1.36864\times 10^{-4}$ |

The table uses numerical quadrature. The check at $h=0$ with independent lattices gives $0.36038073$. A bound pair component is distinct from a freely traveling excitation. The complement of donor probability counts both.

## How long does the transient last?

For fixed $T>0$, the weak-splitting limit is
$$
 \boxed{\displaystyle
 \lim_{h\downarrow0}S_h(T/h^3)=A^{-2} e^{-2\gamma T}.}
$$
Here
$$
 c=\frac{3\sqrt6}{2\pi},\qquad
 \alpha=\frac1{AB},\quad
 C=c\sqrt{\alpha/a}\left(\frac{d\alpha}{a}+\frac{2d}{B^2}\right),
 \qquad \gamma=C/A.
$$
For this parameter set $\alpha\simeq5.55322$, $\gamma\simeq46.9041$. The result describes a particular order of limits. It neither applies at $T=0$ nor predicts pure exponential decay forever at fixed $h$.

### The spectral shape

With $r=E/a$, the free dispersion near the lower edge is $r=\sum(1-\cos k_i)/3$. The local substitution $s_i=\sqrt{2/3}\sin(k_i/2)$ gives $r=|s|^2$ and the momentum Jacobian at zero is $6^{3/2}$. Thus the density in $r$ is $(c/\pi)\sqrt r[1+O(r)]$ with an analytic factor near zero. Stieltjes inversion yields
$$
 W(E+i0)=W_0+i c\sqrt{E/a}+O(E/a).
$$
For the real part split the integral at a small fixed positive cutoff. The part away from zero is analytic. For the leading square root below that cutoff subtract the value at zero, then substitute the square root of the integration variable. The real principal value reduces to $2r\operatorname{PV}\int_0^b (s^2-r)^{-1}ds=O(r)$ at fixed $b>0$. The higher powers have the same or better real remainder by polynomial division and local analyticity.

The scalar odd resolvent is $1/F_{\rm eff}$, with $F_{\rm eff}=F_- -h^2/F_+$. Hence
$$
 F_{\rm eff}(E+i0)=\frac{h^2}{B}-AE
 -ic\sqrt{E/a}\left(\frac{dE}{a}+\frac{2dh^2}{B^2}\right)
 +O(E^2+h^2 E).
$$
The two absorptive terms come from different paths. Both are required at the moving peak. Substituting $E=\alpha h^2+h^3 x$ gives $h^{-3}F_{\rm eff}\to -Ax-iC$. The odd donor density $f_h=\operatorname{Im}(1/F_{\rm eff})/\pi$ obeys
$$
 h^3f_h(\alpha h^2+h^3 x)\longrightarrow
 L(x)=\frac{C}{\pi(A^2x^2+C^2)}.
$$
This Lorentzian has total mass $1/A$, exactly the donor spectral mass of the disappearing threshold state. The center scales quadratically in $h$. The half-width scales cubically.

### Why the density limit gives the time limit

Pointwise convergence near a peak alone would be insufficient. Extend $f_h$ by zero outside the band, and use $f_0$ for the **continuous** part at exact symmetry. Then $\int f_0=1-1/A$. By dominated convergence $\min(f_h,f_0)\to f_0$ in $L^1$, since away from zero the boundary values converge almost everywhere. The remainder $r_h=f_h-\min(f_h,f_0)$ is nonnegative. Its scaled form tends pointwise to $L$ because $f_0(E)=O(E^{-1/2})$ near zero. By Fatou the lower mass limit is at least $1/A$. Unit total mass gives the reverse upper bound. The integrals converge, so the scaled densities converge in $L^1$ by applying dominated convergence to their minimum with $L$. Consequently
$$
 \left\|f_h-f_0-h^{-3}L((\,\cdot-\alpha h^2)/h^3)\right\|_1\to0 .
$$

At $t=T/h^3$ the old continuous background vanishes under Fourier transformation by Riemann–Lebesgue. The negative pole has odd spectral weight tending to zero. Taking the Fourier transform of the Lorentzian leaves the odd amplitude
$$
 \langle D_-,e^{-itH_h}D_-\rangle
 = A^{-1} e^{-i\alpha T/h}e^{-\gamma T}+o(1).
$$
The phase need not have a limit. To control the even amplitude, first isolate a small interval about zero. Its mixed amplitude is bounded by the square root of the even spectral mass there by spectral Cauchy–Schwarz. Norm convergence $H_h\to H_0$ gives weak convergence of spectral measures, and the even measure has no atom at zero for $h=0$. Thus this term can be made arbitrarily small in the limit. On compact intervals in the open band away from zero, the mixed density tends to zero by the matrix inverse formula and the uniform resolvent bound. The remaining upper edge and exterior carry arbitrarily little limiting odd mass by the same weak convergence, since the unperturbed odd state has no upper or negative atom. This proves vanishing of the even amplitude. Adding the two squared moduli proves the boxed result.

## Numerical checks on the scale

For $0<E/a<1/3$ integrate over two momentum directions first. For $\xi>1$ the angular average of $(\xi-(\cos p+\cos q)/2)^{-1}$ equals $2\mathcal K(\xi^{-2})/(\pi\xi)$, with $\mathcal K$ the complete elliptic integral using the **parameter** convention. One way to see this is to expand in inverse powers of $\xi$. The normalized square-lattice return probability after $2n$ steps is $\binom{2n}{n}^2/16^n$, precisely the series of $2\mathcal K/\pi$. At $0<\xi<1$, continuing from $\xi-i0$ gives $2[\mathcal K(\xi^2)+i\mathcal K(1-\xi^2)]/\pi$. In the angular integral of $(\xi^2-\sin^2 t)^{-1/2}$, split at $\sin t=\xi$ and rescale the sine on the first piece and the cosine on the second. For the cubic integral set $\xi=[3(1-E/a)-\cos k]/2$, average over $0<k<\pi$ and multiply by $3/2$.

The independent boundary computation in width.py locates the zero of the real part of the inverse odd resolvent. It measures half the distance between two energies at half the density there. This differs in general from using the exact finite-$h$ maximum.

| $h$ | Dispersive zero | Measured half-width | Width divided by $\gamma h^3$ |
|---:|---:|---:|---:|
| 0.0025 | $3.469\times10^{-5}$ | $7.316\times10^{-7}$ | 0.99824 |
| 0.00125 | $8.676\times10^{-6}$ | $9.157\times10^{-8}$ | 0.99956 |
| 0.000625 | $2.169\times10^{-6}$ | $1.145\times10^{-8}$ | 0.99989 |
| 0.0003125 | $5.423\times10^{-7}$ | $1.431\times10^{-9}$ | 0.99997 |
| 0.00015625 | $1.356\times10^{-7}$ | $1.789\times10^{-10}$ | 0.99999 |

The last four doubling estimates for the width exponent are 2.99810, 2.99952, 2.99988 and 2.99997.

An independent imaginary-time integral for $W(-y)$ in shared.py uses $\int_0^\infty e^{-yt/a}[e^{-t/3}I_0(t/3)]^3dt$, by the Laplace transform of the free denominator. The tests of exact matching also use a finite real-space Hamiltonian and increasingly large antiperiodic grids. Infinite-time limits are taken in the infinite lattice. A fixed finite unitary lattice recurs.

## What a finite experiment would see

A direct time calculation finds that the two models look almost identical during the first 100 model time units. The table gives the probability of being on either donor, starting from the odd state. Only the last row takes the long-time limit.

| Time | Equal energies | Energies shifted by ±1% |
|---:|---:|---:|
| 0 | 1 | 1 |
| 20 | 0.546680 | 0.546622 |
| 40 | 0.534033 | 0.533815 |
| 60 | 0.529994 | 0.529631 |
| 80 | 0.527757 | 0.527371 |
| 100 | 0.526266 | 0.525976 |
| Limit | 0.513947 | 0.000137 |

### A check with exact integer arithmetic

The program times.py encloses $S_h(t)$ at every integer $t=0,\ldots,100$ directly on the infinite lattice. Center the Hamiltonian at $aI$, which changes only a common phase, and multiply by $L=2400$. Put $M=L(H_h-aI)$ and let $x_n$ be the two entries of $P_D M^n D_-$ in the parity basis. For $h=0$ or $0.00125$, the donor block $Q$ of $M$ has diagonal $-852$ and off-diagonal 0 or 3. The lattice block is $-192\mathcal A$. Eliminating the lattice part in the recursion for successive powers gives
$$
 x_{n+1}=Qx_n+\sum_{k=0}^{n-1} R_k x_{n-1-k},\qquad x_0=(0,1)^T .
$$
Here $R_k$ is diagonal. For $m_k=\langle u,\mathcal A^k u\rangle$ its two entries are
$$
 (R_k)_{\pm}=345600(-192)^k(m_k\pm m_{k+1}/6).
$$
Indeed $L^2g^2=345600$. Symmetry makes the weighted cross term the number of walks from the origin to one specified neighbor, $m_{k+1}/6$. All quantities are integers. The walk recurrence in watson.md computes $m_k$ without truncating space.

Use Horner evaluation of $\sum_{n=0}^{320}(-it/L)^n x_n/n!$ with rational real and imaginary parts. The centered operator has norm at most $0.48+\sqrt{0.06}<0.73$ by the diagonal and off-diagonal blocks. The integral Taylor remainder for a unitary exponential at the stated times is bounded in norm by $r=73^{321}/321!$. The error in its projected squared norm is at most $2r+r^2<10^{-50}$. The saved decimal interval endpoints round outward. For instance
$$
 0.525976333252726\ \le S_{0.00125}(100)\le\ 0.525976333252727.
$$

### A second time calculation

The program propagate.py uses a periodic momentum grid with 24, 32 or 48 points per direction. It groups permutations of the three cosines and their sign-related momenta, then uses a sparse matrix exponential on the resulting weighted modes. The largest absolute difference from the lower endpoints across both models and all 101 samples falls from $1.45\times10^{-5}$ to $1.07\times10^{-9}$ to below $4\times10^{-13}$. These are empirical comparisons. The infinite-volume arithmetic above supplies the finite-time bounds. This periodic grid is used only for finite-time propagation, separately from the antiperiodic binding calculation.

## A wider check on the tuning

Allow $q=g^2/a$ to vary between 0.05 and 0.15, and keep the mean donor energy $d=0.125$. Here $q$ is a coupling parameter, distinct from the earlier component ratio. Put $b=2W_0-1$. The lower-edge matrix now has diagonal entries $d-bq$ and $d-q$ and the same mixing $h$. Solving its determinant for zero gives two curves
$$
 q_{1,2}(h)=
 \frac{(b+1)d\mp\sqrt{(b-1)^2d^2+4b h^2}}{2b}.
$$
In this range the upper-edge matrix stays negative because $d-2a+bq+|h|<0$. The number of strictly negative levels is the number of negative eigenvalues of the lower-edge matrix by monotonicity. Thus below $q_1$ there are none, between the curves there is one, and above $q_2$ there are two. For any $h>0$ the null vector exactly on either curve has a nonzero even component. Its forced lattice component fails square integrability because $\int E^{-2}d\mu_+(E)$ diverges. A null vector of the edge matrix alone does not imply an eigenstate.

At $h=0.00125$, the curves pass through $q_1\simeq0.06148028$ and $q_2\simeq0.12501210$. The fixed value 0.125 is very close to the second transition. Raising $g$ by **0.005%** can move the second pole below the band. With two bound levels, late probabilities can oscillate. A time average may then be the appropriate quantity. The strong sensitivity makes a distribution of couplings a priority for further tests.

Near $h=0$ the second curve is $d+h^2/B+O(h^4)$. Thus changes of order $h^2$ in $q$ compete with the displacement of the peak already at leading order. This explains why the specified fixed-coupling experiment cannot be extrapolated to arbitrary donor spectra.

## Interpretation and background

At exact matching an antisymmetric contact suppresses the low-energy pair states strongly enough to support a threshold eigenvector. A small energy difference mixes in the symmetric sector. The excitation can then look stable on a short time interval even though most of it eventually leaves the donors. This is an obstacle to treating a temporary population plateau as evidence of permanent retention or thermalization.

Three-dimensional structured baths and collective emitter dynamics have substantial prior literature. See [González-Tudela and Cirac, Quantum 2, 97 (2018)](https://doi.org/10.22331/q-2018-10-01-97) and the different waveguide setting in [Terradas-Briansó et al. (2026)](https://arxiv.org/abs/2602.16032). The calculations here concern the specified one-excitation model. No priority, peer review, unique geometry or cosmological observation is claimed. The [static spread](spread.md) and [recoil study](README.md) examine sensitivity and energy supply. A smooth drive, collisions and expansion remain open.
