# The spectator threshold also bounds the complete two-slab residual

Use either the half-line mobile Hamiltonian in [mobile_bounds.md](mobile_bounds.md) or its [simple cubic variant](cubic.md) with a distinct relative lattice for each pair. Write $K$ for the residual operator at a distant A environment site, and $\beta(J)$ for the bottom of the isolated active A slab $T+b_J-\chi_A X$, using the corresponding daughter kinetic operator. For every $b\ge .98$, gap $d\ge0$ and $J\ge .038$ on the half-line or $J\ge .0128$ on the cubic lattice,

$$
 K+b+\delta\ \ge 0 \quad\Longleftrightarrow\quad \beta(J)+b\ge0 .
$$

For the easy direction put B's environment in its ground state and its pair in normalized long, nearly constant blocks far from the contact site. Their kinetic cost tends to zero and the B interaction annihilates them. Testing arbitrary A slab states proves $\inf\sigma(K)\le\beta(J)-\delta$.

For the harder direction the issue is whether occupying both interaction regions can lower the energy further. We assign opposite boundary terms to the inner faces of the two slabs. Each term depends on the two free kinetic energies and is positive on the side with the lower spectator energy. A trace estimate makes each half-line form nonnegative after this addition. The empty gap supplies the sum of the two boundary terms.

Here is the converse. Drop the positive B environment energy, split its reflection operator into signs and reverse a donor phase as necessary. Rescale the spatial coordinate by $\sqrt{20}$ so the kinetic operator becomes $-\partial_y^2$. With $g=b_J+\delta$ and $\alpha=b-\delta\ge .855$ we must bound below

$$
 -\partial_y^2+Q^2-\chi_A X_A-\chi_B X_B,\qquad
 Q^2=\alpha+g_A+g_B.
$$

The donor eigenvalue of $g$ is $\delta$. The daughter restriction is either the Dirichlet kinetic operator or the cubic kinetic operator with Fourier symbol $2J\sum_{i=1}^3(1-\cos p_i)$. Both have trivial kernel. The contact vector is site one on the half-line and the origin on the cubic lattice.

## An isolated slab inequality

Use a coordinate $x$ in the rescaled units, with the inner face at zero and the active slab extending from zero to $\ell=\sqrt{20}L$. At spectator energy $\lambda>0$ put

$$
 Q_\lambda=\sqrt{\alpha+g+\lambda},\qquad
 H_\lambda=-\partial_x^2+Q_\lambda^2-\mathbf1_{[0,\ell]}X
$$

on the whole line. Thus $H_0\ge0$ by hypothesis. Throughout, the internal potential of $H_0$ is at least $-\epsilon$ with $\epsilon=.005$. To see this first take $J=.09$ for the half-line or $.03$ for the cubic lattice. In the daughter contact spectral measure $\mu$, the kinetic energy $s$ has mean $.18$ and variance at most $.01$ by the squared hopping summed over neighboring bonds. With $c=.98$, $t=c-\delta$, $m=t+.18$, expansion about the mean gives

$$
 \int \frac{d\mu(s)}{t+s}
 =\frac1m+\int\frac{(s-.18)^2}{m^2(t+s)}d\mu(s)
 \le\frac1m+\frac{.01}{m^2t}<c.
$$

Eliminating the positive daughter block therefore gives $b_J-X+c\ge0$ at these two hoppings and at every larger value by form order.

For smaller $J$ call the active minimum $-C$. It suffices to consider $C\ge b$, when the level is below the free spectrum and has a normalized minimizing vector by finite rank perturbation. Here $C\le1+\delta$ and the same vector has exterior free expectation at most $.36-\delta=.235$ in either model. In the original spatial units test the scalar well with interior $\cos(qx)$ centered on the slab, $q=.314$, continued at both faces by exponentials of rate 6. In the form of $20(T+b_J-\chi X+C-q^2/20)$ the two exteriors together cost at most $12\cos^2(qL/2)$ since $20(.235+C)<36$. The interior contributes $-2q\tan(qL/2)\cos^2(qL/2)$, and $q\tan(qL/2)>6$. Hence $-b\le\beta(J)<-C+q^2/20$ as needed.

Define a decreasing weight on $s>0$,

$$
 w(s)=.73+.22\,\mathbf1_{s<.04}+.0067/s .
$$

We claim the half-line form on $x\ge0$, retaining the free exterior beyond the slab, is nonnegative after adding the boundary penalty

$$
 C_\lambda= Q_\lambda\frac{w(\lambda)-w(g)}{w(\lambda)+w(g)}
 \quad\text{at }x=0.
 \tag{1}
$$

All ratios here are bounded spectral functions. A value at $s=0$ can be chosen by a limit. Let $\tau$ be evaluation at zero and $G=\tau H_\lambda^{-1}\tau^*$. The trace is bounded in the form norm since $H_\lambda\ge\lambda I$ and its potential is bounded. It suffices to show

$$
 G\le \frac{1}{2Q_\lambda}\left(1+\frac{w(\lambda)}{w(g)}\right)=B^{-1}.
 \tag{2}
$$

Indeed (2) gives $\|B^{1/2}\tau H_\lambda^{-1/2}\|\le1$. Thus the whole-line form dominates $B$ on its trace. Extend any right half-line field by the minimizing free left exponential of penalty $Q_\lambda$. The half-line inequality follows from $Q_\lambda-B=C_\lambda$.

### Estimating the interacting Green function

Let $P$ project onto $D$ and the daughter contact vector, so $X=PXP$ and $\|X\|=1$. The contact weight satisfies $P w(g) P\le P$ as a quadratic form. Indeed $w(\delta)<1$. For the half-line the daughter contact spectral measure in the sine representation is $d\mu=2\sin^2\theta\,d\theta/\pi$, $s=2J(1-\cos\theta)$. Its mean of $1/s$ is $1/J$. For $s<.04$ and $J\ge.038$ the angle is below $\pi/3+.05$ since $\cos(\pi/3+.05)<1-.04/(2\cdot.038)$. The mass up to that angle is at most $1/3-\sqrt3/(4\pi)+.1/\pi<.25$. Hence the endpoint mean of $w$ is at most $.73+.22(.25)+.0067/.038<1$.

For the cubic lattice the contact measure is uniform momentum on $[-\pi,\pi]^3$. Inside radius $R=2.2$, $s\ge .65 J |p|^2$ by the decreasing squared sinc function and the alternating cosine bound at $R$. Beyond this ball $s\ge.65JR^2>.04$ by radial monotonicity within the cube. Beyond radius $\pi$ the same argument gives $s\ge4J$ since $2(1-\cos t)\ge4t^2/\pi^2$ on $[-\pi,\pi]$. The first ball has mass $m_R=R^3/(6\pi^2)<.18$. Integrating over the ball and the two outer regions yields

$$
 \int s^{-1}d\mu\le\frac{R}{2\pi^2(.65)J}
 +\frac{\pi/6-m_R}{.04}+\frac{1-\pi/6}{4J}<31.4 .
$$

Thus the cubic mean of $w$ is below $.73+.22(.18)+.0067(31.4)<1$.

Write $k=\sqrt{\alpha+\lambda}$ and $V=\mathbf1_{[0,\ell]}X$. The free resolvent $R=(-\partial_x^2+Q_\lambda^2)^{-1}$ has kernel $e^{-Q_\lambda|x-y|}/(2Q_\lambda)$. In

$$
 H_\lambda^{-1}=R+RVR+RVH_\lambda^{-1}VR
$$

test the trace on the vector $(2Q_\lambda w(g))^{1/2}u$ with $\|u\|=1$ and support bounded away from $s=0$. The free term gives $\langle u,w(g)u\rangle$. For $x\ge0$ the propagated vector $v(x)=e^{-Q_\lambda x}\sqrt{w(g)/(2Q_\lambda)}u$ obeys

$$
 \|P v(x)\|\le e^{-kx}/\sqrt{2k}
$$

by the endpoint weight bound. Thus the first correction is at most $1/(4k^2)$. The second is the quadratic form of $H_\lambda^{-1}$ on $Vv$, supported in the slab.

For $\lambda\ge\epsilon$ use the scalar lower comparison $-\partial_x^2+k^2$ on the left and $-\partial_x^2+a^2$ on the right, with $a=\sqrt{\lambda-\epsilon}$. The exterior for $x>\ell$ was also lowered. Eliminating the left exterior leaves Robin penalty $k$ on the right. For $a>0$ the resulting inverse kernel is nonnegative,

$$
 G_{a,k}(x,y)=\frac{1}{2a}\left[e^{-a|x-y|}+
 \frac{a-k}{a+k}e^{-a(x+y)}\right], \qquad x,y\ge0.
$$

The comparison uses the order of inverse forms on the same source, then Cauchy–Schwarz in the internal space. At $a=0$ use the limit $\min(x,y)+1/k$, obtained by adding a common positive constant to both operators and sending it to zero on compact sources. Integrating the scalar kernel gives

$$
 \int_0^\infty\!\int_0^\infty e^{-k(x+y)} G_{a,k}(x,y)\,dx\,dy
 =\frac{3k+a}{2k(k+a)^3}.
$$

Consequently the sum of both corrections is bounded by

$$
 F(k,a)=\frac{1}{4k^2}\left(1+\frac{3k+a}{(k+a)^3}\right).
$$

For $0<\lambda<\epsilon$, use $H_\lambda\ge(\lambda/\epsilon)H_\epsilon$ by $H_0\ge0$. Bound the left exterior rate of $H_\epsilon$ below by $k$, so the second correction costs at most $\epsilon/\lambda$ times the $a=0$ estimate. The sum is at most $(\epsilon/\lambda)F(k,0)$.

The function $F$ decreases in each variable. For $\lambda<\epsilon$, $\epsilon F(\sqrt{.855},0)<.0067$. The remaining comparisons use lower bounds on $k,a$ at the left endpoints and the smallest possible $w$ approached from inside each interval.

| Spectator energy $\lambda$ | Lower $k$ | Lower $a$ | Upper $F$ | Lower $w(\lambda)$ |
|---|---:|---:|---:|---:|
| $[.005,.015)$ | .9246 | 0 | 1.319 | 1.396 |
| $[.015,.04)$ | .9327 | .0999 | 1.044 | 1.117 |
| $[.04,.05)$ | .946 | .187 | .861 | .864 |
| $[.05,.075)$ | .9513 | .2121 | .815 | .819 |
| $[.075,\infty)$ | .9643 | .2645 | .727 | .73 |

Thus all corrections together are bounded above by $w(\lambda)$. Adding the free term gives exactly the bound in (2) tested on $(2Q_\lambda w(g))^{1/2}u$. The vectors with spectral support bounded away from zero are dense and the two operators in (2) are bounded. The trace-resolvent identities can equivalently be read in the $H^1,H^{-1}$ form pairing, or obtained by smoothing the evaluation functional.

## Rejoining the slabs

Apply (1) in the spectator spectral representation on each side. Neither spectator has an atom at zero. The two resulting penalties are bounded, commute with $Q$ and have opposite signs,

$$
 C_A=Q\frac{w(g_B)-w(g_A)}{w(g_B)+w(g_A)},\qquad C_B=-C_A .
$$

The ratios are defined jointly almost everywhere, with $|C_A|\le Q$. Across a gap oriented from A to B the free form dominates the left trace penalty $C_A$ plus the right trace penalty $-C_A$. Indeed completing the square with $u'+C_Au$ leaves the nonnegative potential $Q^2-C_A^2$ and exactly these endpoint terms. At contact the penalties cancel. This proves the converse for every gap.

## Consequences and scope

For $E\in[4.98,5.02]$, put $b=6-E$. At a residual zero $\beta(J)=-b$ the exact threshold $49/8+\inf\sigma(K)$ is $E$. The [brackets](cubic_edge.md) lie inside the hopping ranges of this theorem. For positive hopping below the crossing the [spectator construction](cubic.md) is available. Above it $\beta(J)+b>0$. A small decrease of $b$ preserves the comparison, giving a strict residual margin and hence the [uniform exponential environment bound](mobile_bounds.md). This also works at $b=.98$ by continuity since the test at $c=.98$, the low-energy constant and the five lower bounds on $k$ all have strict slack. At equality a normalized incoming $L^2$ packet supported up to $E$ still has uniformly vanishing environment tails. Truncate away the top energy strip, apply the strict result and let the omitted packet norm tend to zero. No uniform exponential rate at equality follows from this argument.

The [rational checks](sharp.py) verify the scalar constants. The argument concerns spectral availability and exclusion. It supplies no positive scattering amplitude into an available environment exit.
