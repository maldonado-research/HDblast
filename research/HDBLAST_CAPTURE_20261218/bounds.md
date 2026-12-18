# Enclosing probabilities and energy transfers

[Study guide](README.md) · [Contact proof](scattering.md) · [Checker](capture.py) · [Intervals](capture.csv) · [Independent comparison](grid.md)

The 44 rows give outward decimal bounds for 11 real quantities at two splittings and two input choices. They enclose the infinite-volume calculation under the stated Hamiltonian. The physical model has much greater uncertainty than the arithmetic. In particular the choice of coupling has a large effect.

## Quantities and support

Use the notation of the contact proof with $\lambda=2$ and $\Omega=1$. For the odd spectral probability measure $\rho_h$ on internal energies $e$ define

$$
 p=\sqrt{E-1-e},\quad L=\int p^{-1}d\rho_h,\quad Y=\int p\,d\rho_h,\quad
 x=L/\sqrt E,\quad T=(1+x)^{-2},\quad C=2T/\sqrt E .
$$

$L$ is $N_h(E)$ in the contact proof. The following table defines each remaining column. The accessible internal atom has energy $e_b$, odd spectral mass $m_b$ and total donor weight $Z_b$. Its outgoing source momentum magnitude is $p_b$.

| Quantity | Definition |
|---|---|
| R, T | Elastic reflection $x^2T$ and elastic transmission $T$ |
| excited | $CL$ |
| bound | $Cm_b/p_b$ |
| free | excited minus bound |
| donor | $Z_b$ times bound, measured at late times |
| loss | $C(EL-Y)$ |
| bound_energy | $(1+e_b)$ times bound |
| free_energy | loss minus bound_energy |

Every average is per incident particle. The free channel contains a wave moving away in the **relative coordinate** of the pair. A nonzero donor probability at late times is only part of the bound probability. Both energy terms include the offset. The wave packet averages the final expressions over $E$, including all their correlations.

The [internal calculation](threshold.md) excludes any upper level above $0.96$. For $y=0.07$ the checker encloses both diagonal entries and the determinant of the eliminated matrix at energy $-y$. The odd entry and determinant are strictly positive, even at $h=0.00125$, so there is no level at or below $-0.07$ for either case. This uses strict monotonicity outside the band and the fact that the lattice block there is invertible. The support is therefore contained in $[-0.07,0.96]$ and $|e-a|\le0.55$ for $a=0.48$.

## Atom and its normalization

At symmetry the only accessible atom is at zero and $m_b=Z_b=(1+dW_0/a)^{-1}$, with $d=0.125$. The [Watson bound](watson.md) encloses $W_0$ with rational endpoints. At the nonzero half-splitting the determinant signs bracket the binding energy $y=-e_b$ between 0.0472434298547586 and 0.0472434298547590. The matrix has just one negative eigenvalue at the bottom of the band, so the root is unique below it.

For $s=y/a$, set $v=1/(1+s)$ and let $P_n$ be the probability of returning to the origin in $2n$ independent uniform nearest-neighbor steps. Direct expansion and differentiation give

$$
 W(-y)=\sum_{n\ge0}P_n v^{2n+1},\qquad
 B=-\partial_s W(-as)=\sum_{n\ge0}(2n+1)P_n v^{2n+2}.
$$

The recurrence in the Watson proof gives the integer counts. Through $n=320$ use the exact rational $P_n$. Bound the rest by setting $P_n=1$. The upper bounds for the two positive tails are $U=v^{643}/(1-v^2)$ and $vU[643+2v^2/(1-v^2)]$. Writing $W=W(-y)$, the even and odd diagonal entries are $d+y-d[(2+s)W-1]$ and $m=y+dsW$. With $r=h/m$ the odd-to-even amplitude ratio is $-r$. Normalizing the full eigenvector yields

$$
 Z_b=\left(1+\frac{d}{a}\frac{(2+s)B-W+r^2(W-sB)}{1+r^2}\right)^{-1},
 \qquad m_b=Z_b\frac{r^2}{1+r^2}.
$$

These expressions include the norm in the lattice. Squaring $m_b$ would give a different observable.

## The full spectrum without fine energy bins

Let $z=E-1-a$ and $m_n=\langle D_-,(H_h-a)^nD_-\rangle$. Then

$$
 L=z^{-1/2}\sum_{n\ge0} b_n m_n/z^n,\qquad
 Y=z^{1/2}\sum_{n\ge0} b_n m_n/[(1-2n)z^n],\qquad
 b_n=4^{-n}\binom{2n}{n}.
$$

[The moment recursion](times.py) uses the integer matrix scale 2400, as derived in the finite-time section of [threshold.md](threshold.md). It sums over paths of the infinite lattice. The checker divides by $2400^n$ and evaluates the polynomial exactly with rational arithmetic through $n=180$. Since $z\ge0.76$ and $|b_n|\le1$, each series before the square-root factor has omitted magnitude at most $(0.55/z)^{181}/(1-0.55/z)$. In particular a resonance narrower than any chosen bin cannot fall between sample points.

## An enclosure for the uniform energy average

Map $E=2.25+0.01u$. Integrate the Lagrange interpolant through 17 equally spaced points on $[-1,1]$, including both endpoints. The checker constructs the weights $w_j$ by exact integration of each basis polynomial for the **mean** and tests every monomial through degree 16. Some weights are negative.

To control this rule consider the closed complex disk $|E-2.25|\le0.20$. Both $E$ and $E-1-e$ have positive real parts, at least 2.05 and 0.09 respectively. Use principal roots. The integrands for $x$ have positive real part since the half-sum of the two arguments lies strictly between $-\pi/2$ and $\pi/2$. Thus $|1+x|\ge1$. The pole and its weight are independent of the incident energy. For analytic continuation use the squared transmission amplitude, which equals the transmission probability on the real axis. On the disk $|L|\le10/3$, $|Y|<2$, $|x|<2.4$. Excitation, bound and free terms integrate the same analytic factor $2T/(\sqrt E\,p)$ over subsets of a probability measure. Deposited-energy expressions include a factor $1+e\le1.96$. All 11 continuations are analytic nearby and bounded in magnitude by 32.

Cauchy estimates bound the Taylor remainder after degree 16 by $32(1/20)^{17}(20/19)$ throughout the real integration interval. Since the quadrature integrates the Taylor polynomial exactly, the additional error in the mean is bounded by

$$
 32(1/20)^{17}(20/19)\left(1+\sum_j |w_j|\right)<1.53\times10^{-19}.
$$

This is only the quadrature error. Node enclosures are propagated through the signed sum before adding the guard. All interval operations round outward on an integer grid of spacing $10^{-38}$. Square roots use integer floor and ceiling, and division requires a strictly positive lower endpoint. The table rounds outward once more at 16 decimal places. The argument applies to the specified flat density only. The [coupling-spread calculation](variation.md) has empirical numerical checks and a separate analytic limiting argument.
