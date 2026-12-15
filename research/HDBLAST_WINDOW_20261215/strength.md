# Constant scattering at any strength

[Variance bound](variance.md) · [Two-family Hamiltonian](scattering.md) · [Numerical check](strength.py)

Hold the duration $T$ and scattering strength $\lambda$ fixed and vary only the production coupling $\epsilon$. Use the same two independent donor families as in [scattering.md](scattering.md) and a constant drive $g=1$. Denote the leading loss of pairs and the gain of redirected fermions per mean initial donor by

$$
 L=-[\epsilon^4]\delta Y,\qquad D_4=[\epsilon^4]Z .
$$

For the same filling in both copies, $0<f\le1$, the comparison holds in every allowed grid and for the limits of these coefficients. For $T>0$ and $\lambda\ne0$,

$$
 \boxed{\quad D_4/5<L< f|\lambda|^2 T^6/45,\qquad L_B>L_F.\quad}
$$

The first comparison quantifies the minimum cost in production at this order. The second says that narrowing the boson momenta gives a **larger scattering loss** than narrowing the fermion momenta. This loss is measured relative to the corresponding system without scattering. It is separate from the enhancement in [the original resonant comparison](window.md). The statement is about a weak source. It cannot fix the sign at finite production strength for all times.

## 1. Scattering in each total momentum block

Fix the donor holes and spectator boson momenta for one conversion in each family. Let $P=p_1+p_2$ be the sum of the two daughter fermion momenta. Put

$$
 C_m(P)=\frac1V\sum_p P_{3/4}(p)P_{3/4}(P-p).
$$

The scattering vertex at fixed $P$ is an outer product. Its incoming and outgoing squared vector norms are $VC_m(P)$ and $V$, respectively. Indeed the second outgoing filter is one for all allowed $P$ and narrow first outgoing momenta. The generator couples only the normalized directions of these vectors, with angular frequency $\omega=|\lambda|\sqrt{C_m(P)}$. The initially produced $c$ pair projects onto the incoming direction with squared overlap $1/(VC_m(P))$. All other components are left alone. Different records of holes and bosons stay orthogonal.

Let $\mathbb E$ average two independent records. Draw $q$ uniformly from the input cube and, given $q$, draw $k$ with probability $w_{qk}$ from [window.md](window.md). Set $p=q-k$. For $y=\omega T$ define

$$
 k_0(y)=\frac16+\frac{2\sin y}{y^3}-\frac{4(1-\cos y)}{y^4},\qquad
 j_0(y)=\frac{(y-\sin y)^2}{y^4},
$$

with zero values at zero. Then

$$
 L=2fT^4\,\mathbb E\!\left[\frac{k_0(y)}{C_m(P)}\right],
 \qquad D_4=4fT^4\,\mathbb E\!\left[\frac{j_0(y)}{C_m(P)}\right].
$$

For the loss, a rotating unit vector has squared distance $2(1-\cos(\omega(s-u)))$ across two times. Its [ordered integral](variance.md) gives $T^4 k_0(y)$ by integrating first over $u$. For the redirected component the relevant integral is $\int_0^T s\sin(\omega(T-s))ds=T^2(y-\sin y)/y^2$. Squaring and counting two redirected fermions gives $2T^4 j_0(y)$. The two orders of the two emissions give amplitude factor two. Summing over donor holes, averaging and dividing by $2fV$ supplies the common weight $4(fV)^2/(VC_m\cdot2fV)=2f/C_m$. Contributions with both donors from the same family cancel from the difference.

On the occupied support $|P_i|\le3/2$. A cube of side $1/2$ about $P/2$ gives a uniform lower bound $C_m\ge(2/9)^3$ since each axis has at least $m/2$ nodes and each profile factor there is at least $2/3$. The bounded compact Lipschitz profiles give uniform quadrature convergence for the convolution on this support. Hence the two expectations converge by ordinary Riemann sums at any fixed finite $T,\lambda$. This takes the limit of the coefficient. At general durations it does not justify exchanging the full source series and the volume limit.

## 2. The one-fifth bound

Pointwise $5k_0(y)>2j_0(y)$ for $y>0$. Multiplying the difference by $2y^4$ gives

$$
 P(y)=5y^4/3-4y^2+28y\sin y-40+40\cos y-4\sin^2 y .
$$

At zero $P$ and its first three derivatives vanish. For $0<y\le\pi$,

$$
 P^{(4)}(y)=8(1-\cos y)(1-8\cos y)+28y\sin y
 \ \ge\ 36(1-\cos y)^2>0
$$

because $y\sin y\ge\sin^2 y$. For $y\ge\pi>3$, use $\sin y\ge3-y$ from the Lipschitz bound at $\pi$. This gives $P\ge5y^4/3-32y^2+84y-84$, positive and increasing from 3. This proves the claim. For small $y$, $k_0(y)\sim y^2/90$ and $j_0(y)\sim y^2/36$. Thus the factor one fifth is sharp. For large $|\lambda|$ at fixed $T$ the loss approaches $fT^4\mathbb E[1/C_m]/3$ while $D_4$ tends to zero. The result uses constant couplings. A late scattering pulse after the source shuts off could change $D_4$ without changing the total count.

## 3. Which model loses more?

Write $h(y)=k_0(y)/y^2$. It is strictly decreasing on the positive half-line from $1/90$ to zero. For $0<y\le5$ differentiate the convergent series

$$
 h(y)=\sum_{n=1}^\infty \frac{(-1)^{n+1}4(n+1)y^{2n-2}}{(2n+4)!}.
$$

The first nonzero derivative term is negative. The ratio of successive absolute derivative terms for $n\ge2$ is $n(n+2)y^2/[(n-1)(n+1)(2n+5)(2n+6)]\le4y^2/135<1$. For $y\ge5$,

$$
 y^7 h'(y)=-y^4/3+2y^2\cos y-14y\sin y+24(1-\cos y)
 \le-y^4/3+2y^2+14y+48<0 .
$$

This gives the stated strict upper bound on $L$ since $k_0(y)/C_m=|\lambda|^2 T^2 h(y)$.

In F each axis of $P$ is the sum of two independent narrow draws. In B it has the same law plus the independent sum of the two corresponding donor coordinates, by symmetry of the narrow distribution. The F sum has a symmetric distribution decreasing away from zero. A centered interval therefore captures at least as much probability as any translate of that interval. Conditioning on the added displacement shows that the absolute coordinate in B is stochastically larger. The axes remain independent.

The convolution $C_m$ is a product of symmetric one-dimensional convolutions decreasing with the absolute coordinate. These monotonicities follow by representing each nonnegative symmetric decreasing factor as a sum or integral of centered interval indicators and comparing overlaps. Thus the distribution of $C_m$ is smaller in B. The comparison is strict. On the grid F has strictly more mass at coordinate zero than B, and the autocorrelation defining $C_m$ has a strict maximum there by Cauchy–Schwarz. In the continuous limit the same strict comparison holds in a neighborhood of zero. The narrow sum density has a strict maximum at zero and the trapezoid autocorrelation decreases strictly for small positive displacements, by overlap of intervals with nearby lengths. Applying the strictly decreasing function $h$ proves $L_B>L_F$.

The [check](strength.py) tests the one-dimensional stochastic ordering, computes both expectations by factoring the three independent axes, and compares the scalar expressions to an independent time integral. The constant-phase result gives no observational measurement of the scattering strength.

## 4. A numerical distinction between the two measurements

At $m=32$, $f=1/4$ and $T=1$ the two observables respond differently to a stronger scattering vertex. Values are coefficients of $\epsilon^4$ per mean initial donor.

| Strength | B loss | B redirected | F loss | F redirected |
|---:|---:|---:|---:|---:|
| 1 | 0.00473460 | 0.01521701 | 0.00453005 | 0.01277682 |
| 4 | 0.01427734 | 0.00192508 | 0.01070530 | 0.00124814 |

In both models the loss is larger at strength four even though fewer redirected fermions remain at measurement. The counts include return from the additional channel. These two points do not establish monotonicity in scattering strength. The [script](strength.py) checks four grids and compares both response functions at seven frequencies with numerical quadrature, to an absolute tolerance of $2\times10^{-9}$.
