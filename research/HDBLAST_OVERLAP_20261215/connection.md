# An expansion bound including particle and antiparticle mixing

[Study guide](README.md) · [Chiral vertex](vertex.md) · [Earlier expansion proof](../HDBLAST_MIXING_BOUND_20261215/README.md) · [Rational checks](connection.py)

**The nine exclusion times survive the free Dirac mixing induced by redshift**, under the other assumptions of the expansion test. This term mixes particles with antiparticle holes even when all the masses agree. A bound using its absolute size alone would accumulate over 157 combinations. We control the effect by adding a small particle–hole correlation to the quantity being tracked. The correction vanishes from the final accounting up to explicit endpoint errors.

This extension keeps the signed production jump without incoming pairing correlations, the common kinetic stress and the specified expansion law. It allows pairing correlations between jumps. A microscopic calculation would have to justify the jump, including how any correlations arriving there are treated, and the stress separately.

## A corrected observable between jumps

Fix a comoving mode with shell label $y\ge1$, a helicity $\lambda$, and its opposite-momentum antiparticle partner as in [the spinor derivation](vertex.md). Use $n=\log a$, $p=\kappa y/(2a)$, $M_j=\mu r_j$, $h_j=\sqrt{p^2+M_j^2}$ and $\omega=H_{\rm Hub}/m=gq$. For the Nambu column $\mathcal C=(a_{\rm p},b^\dagger)^T$ collecting the $N=160$ annihilators and $N$ antiparticle creators, write $\mathcal F_{ij}=\langle\mathcal C_j^\dagger\mathcal C_i\rangle$. The canonical anticommutation relations imply $0\preceq\mathcal F\preceq I$. In particular its diagonal blocks are $F$ and $I-\bar F^T$.

Let $Q$ be the particle dark projector and $R=\bar Q^T$ the corresponding hole projector. The mean dark occupation of this charge pair is

$$
 d=\tfrac12(157+\operatorname{tr}(D\mathcal F)),\qquad
 D=\begin{pmatrix}Q&0\\0&-R\end{pmatrix}.
$$

In the real instantaneous spinor convention the free generator per e-fold splits into

$$
 H_0=\frac1\omega\begin{pmatrix}h&0\\0&-h\end{pmatrix},
 \qquad
 V=i\begin{pmatrix}0&\gamma\\-\gamma&0\end{pmatrix},
 \qquad
 \gamma_j=-\frac{\lambda pM_j}{2h_j^2}.
$$

Here $h,\gamma$ are diagonal. The free contribution to the derivative of the expectation of a matrix $X$ uses $X'+i[H_0+V,X]$. Retain $D'+i[H_0,D]$ for the usual flavour rotation and dispersion estimates. To handle the extra $i[V,D]$, introduce the Hermitian matrix

$$
 B=\omega\gamma h^{-1},\qquad
 K=i\begin{pmatrix}0&QBR\\-RBQ&0\end{pmatrix}.
$$

Both $D$ and $K$ are supported on $\operatorname{diag}(Q,R)$. Their quadratic observables commute with the full instantaneous portal, even in the presence of arbitrary visible interactions. Derivatives of $\operatorname{tr}[(D+K)\mathcal F]$ therefore require no assumption about a closed kinetic equation for $\mathcal F$.

The upper off-diagonal block of $i[V,D]$ is $Q\gamma+\gamma R$. In $i[H_0,K]$ the corresponding block is $-(hQBR+QBRh)/\omega$. Their sum cancels $2Q\gamma R$ exactly and leaves

$$
 X=Q\gamma(I-R)+(I-Q)\gamma R
   -[h,Q]\gamma h^{-1} R-Q\gamma h^{-1}[R,h].
$$

The diagonal blocks vanish. For any off-diagonal Hermitian matrix with blocks $X,X^\dagger$ the positive eigenvalues are the nonzero singular values of $X$. Its absolute trace against $\mathcal F$ is thus at most $\|X\|_*$, their sum. The charge average supplies another factor $1/2$.

## Why only the split masses enter the leading remainder

Write $R_m=(2+\Delta)/(2-\Delta)$, $\ell=\log R_m$ and $G=\max_j|\gamma_j|$. In one flavour block the normalized bright vectors for $I-Q$ and $I-R$ have the same phases and amplitude factors $\sqrt{1\pm\lambda p/h_j}$. The log of the ratio of these factors has derivative $-\lambda p/h_j$ in $\log M_j$, so its range is at most $\ell$. Interpolate the two unnormalized vectors geometrically in amplitude, keeping phases fixed, and normalize. The speed is the weighted standard deviation of that log ratio, at most $\ell/2$. The operator norm of the projector derivative is the same speed. Hence $\|Q-R\|\le\ell/2$.

The log derivative of $|\gamma_j|$ in mass has magnitude at most one. Thus the range of $\gamma$ is at most $G\ell$. Subtract the midpoint of its range in $Q\gamma(I-R)$. The centered part has norm at most $G\ell/2$ and the constant part contributes at most $G\|Q-R\|$. This matrix has rank at most one per block, so its nuclear norm is at most $G\ell$. The same holds for $(I-Q)\gamma R$.

For a rank-one complement, $\|[h,Q]\|_*$ is twice the energy standard deviation in its bright vector. It is bounded by $h_{\max}-h_{\min}\le (R_m-1)h_{\min}$, and the same applies to $R$. Thus the nuclear norm of $X$ per block is at most $4(R_m-1)G$. On any interval,

$$
 \int G\,dn\le \frac{\pi+\ell}{4}\le I_*,
 \qquad I_*=0.786+(R_m-1)/4.
$$

Indeed $|\gamma_j|=1/[4\cosh(\log(p/M_j))]$. Taking the supremum over a continuous mass range replaces the peak by a plateau of width $\ell$ between two half profiles. Summing the three blocks and dividing by two gives a contribution at most $6(R_m-1)I_*$.

## Small terms and endpoint costs

For $a\ge1$, $y\ge1$, use the earlier stress assumptions, $q\le20a^{-3/2}$ and $-2\le q'/q\le-3/2$. The latter follows from $0\le aY_{,a}\le Y$ and constant nonnegative hidden radiation. Then

$$
 \frac{\omega}{h_j}\le\frac{40g}{\kappa y\sqrt a}\le\epsilon=2.041\times10^{-5},
 \qquad \|B\|\le\epsilon G,\qquad
 B_j'/B_j=q'/q+3p^2/h_j^2-1 .
$$

In particular $G\le1/4$ and $\|B'\|\le3\epsilon G$. Integrating the corrected observable adds the following costs, all per charge average.

* Returning to $d$ at **both endpoints** costs at most $N\epsilon/4$, by the off-diagonal trace inequality.
* For $K'$ the derivative of $B$ costs at most $3N\epsilon I_*/2$. The two projector derivatives cost at most $9\ell\epsilon/8$. For the latter, $\int(\|Q'\|_*+\|R'\|_*)dn\le9\ell$ suffices. To see this, the logarithmic derivative in $n$ of either spinor amplitude is $(v^2\mp\lambda v)/2$, $v=p/h$. Its derivative in $v$ has magnitude at most $3/2$. The normalized vector speed is at most $3/4$ times the velocity range, whose integral over the whole line is $\ell$ by translation of the monotone velocity profile. Each of the six rank-one projector derivatives has two singular values equal to that speed.
* The traceless Hermitian $i[V,K]$ has norm at most $2\epsilon G^2$. In $2N$ dimensions the sum of its positive eigenvalues is at most $N$ times that norm. After averaging and integration the cost is at most $N\epsilon I_*/4$.

For $\Delta\le0.1$ these three costs sum to less than $0.006$. More precisely, between two endpoints enclosing **no production jump** the result bounds

$$
 \left|d(n_2)-d(n_1)-\tfrac12\int_{n_1}^{n_2}
 \operatorname{tr}\big[(D'+i[H_0,D])\mathcal F\big]dn\right|
 \le 6(R_m-1)I_*+0.006 .
$$

This is a bound on a **net change**. It gives no such estimate on the integral of the absolute instantaneous rate. Apply it once before crossing for the refill estimate, and once from just after crossing to any requested readout for the cumulative loss on each shell. Use the mean of both charge pairs over helicities in the shell and stress integrals. The [production inequality](vertex.md) applies to this mean of $d$ itself. For a first-contact proof use the whole post-crossing interval up to the contact. There is no need to pay a new endpoint cost every e-fold.

## Numerical margins

Run **python3 -I -B connection.py**. It checks the rational margins for the original [nine expansion limits](../HDBLAST_MIXING_BOUND_20261215/limits.csv). The three wider mass grids use the original capacity argument, the dispersion factor $0.62$, projector drift at most $9(R_m-1)/4$ per sector, and the extra bound above. For the six narrower grids the total of the drift and extra bound is below $0.007$ per shell on each side of production. This fits the earlier refill and loss budgets, even allowing the two charge sectors to have distinct projectors.

These checks do not justify the common kinetic mass approximation, neglect of the portal stress, vacuum subtraction, or the initial and production conditions. The argument concerns canonical mode occupations in the given model. It cannot by itself bound a renormalized stress tensor or establish an observable temperature.
