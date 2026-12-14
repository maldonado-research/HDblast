# How many angular harmonics can resolve the early signal?

At one instant, suppose a reconstructed polarization reaches half its peak at the near receiver and drops to at most 1% at three nearby points beyond the causal front. Even the most favorable of the five families requires a maximum angular degree of at least **2,751,444,876** for that contrast. The requirement concerns direct angular reconstruction on the model shell. Timing a pulse or fitting a ratio from two time series is a different experiment.

## Width available to the signal

Start at channel clock $s=3.4$. Let $L$ denote elapsed conformal time, $\Theta(L)$ the maximum angular reach through the allowed bulk, and $\rho$ the angular radius of a fixed cap containing the source throughout its activity. Assume quiet initial data, no competing signals and causal propagation in the [specified geometry](../HDBLAST_ECHO_GEOMETRY_20261213/optics.md). A smooth compact seed acted on by the [local tensor source operators](../HDBLAST_FIRST_SIGNAL_20261214/signal.md) retains its support. Later emission cannot extend the earliest reach, since one may wait at a source point before departure.

By the triangle inequality, light confined to the shell reaches at most $\rho+L$ from the cap center. The bulk signal reaches at most $\rho+\Theta(L)$. Consider a [fixed receiver](../HDBLAST_FIRST_SIGNAL_20261214/fixed.md) at $\alpha=1/47$ or $5/47$ radians during the interval

$$
\rho+L<\alpha\le \rho+\Theta(L).
$$

Let $\ell_0=\Delta s/a_0$ be the nominal flight duration for $\Delta s=0.1$ or $0.5$, respectively. Since $a_0\le4.7$, $L<\alpha\le\ell_0$. Appending a shell light ray to a bulk path for the remaining time shows $\Theta(\ell_0)\ge\Theta(L)+\ell_0-L$. There is no angular saturation on these short paths. Thus

$$
0\le\rho+\Theta(L)-\alpha<\Theta(L)-L
\le\Theta(\ell_0)-\ell_0\le U .
$$

Here $U$ is the corresponding upper gain in [reach.csv](../HDBLAST_ECHO_GEOMETRY_20261213/reach.csv), converted from nanoradians to radians. The exact retarded field vanishes at angles $\alpha+U$ and farther along the same meridian up to $\pi$. A finite harmonic projection generally has tails there. A nonzero trigonometric polynomial cannot vanish on an open arc.

## From tensor degree to angular frequency

Embed the unit three-sphere in $\mathbb R^4$ with position vector $v$. View a tangential symmetric tensor $T$ as an ambient matrix annihilating $v$. Write $\Delta_0$ for the scalar Laplacian acting on each matrix entry and $\nabla^2$ for the intrinsic rough Laplacian. Differentiating in a geodesic orthonormal frame with ambient derivative $D_i e_j=-\delta_{ij}v$ at the point and $D_i v=e_i$ gives

$$
\Delta_0 T=\nabla^2 T-2T
-2(v\otimes\operatorname{div}T+\operatorname{div}T\otimes v)
+2(v\otimes v)\operatorname{tr}T .
$$

For a [transverse traceless harmonic](../HDBLAST_TENSOR_ECHO_20261212/equations.md) of degree $\ell$, the divergence and trace vanish and $\nabla^2 T=-[\ell(\ell+2)-2]T$. Each ambient entry is therefore a scalar spherical harmonic of degree $\ell$, the restriction of a homogeneous harmonic polynomial of that degree. On a great circle $v(\theta)=v_0\cos\theta+w\sin\theta$, each entry has trigonometric degree at most $\ell$. The two transverse unit vectors orthogonal to $v_0,w$ are constant in the ambient space and parallel along the circle. Contracting with either transported polarization preserves this degree bound.

## Three samples beyond the front

Let $p$ be a real polarization reconstructed with degrees through $N$ at the chosen time. Set $M=\max_{\theta\in[0,2\pi]}|p(\theta)|>0$ and $q(x)=p(\alpha+xU)/M$. The [trigonometric Bernstein inequality](https://arxiv.org/abs/2104.02348) gives $\|p'\|_\infty\le N M$. Applying it three times gives $\|q'''\|_\infty\le(NU)^3$.

Require $|q(0)|\ge\eta$ and $|q(x)|\le\varepsilon$ at $x=1,4/3,2$. Quadratic interpolation at those three points with its remainder evaluated at zero gives, for some $0<\xi<2$,

$$
q(0)=8q(1)-9q(4/3)+2q(2)-\tfrac49 q'''(\xi).
$$

Consequently $\eta\le19\varepsilon+4(NU)^3/9$. Choosing $\eta=1/2$ and $\varepsilon=1/100$ requires $(NU)^3\ge279/400$. The choices are illustrative. No lower bound on the actual signal amplitude is assumed outside this contrast test.

| Internal boundary | Minimum degree bound, near | Minimum degree bound, far |
| --- | ---: | ---: |
| Fixed | 15,552,148,434 | 133,734,856 |
| Negative partial | 9,671,374,647 | 75,076,479 |
| Matched | 7,348,555,408 | 55,153,448 |
| Positive partial | 5,334,634,916 | 38,905,593 |
| Free | 2,751,444,876 | 19,339,915 |

For $f=10^{15}U$ in integer femtoradians, [resolution.py](resolution.py) finds the smallest integer $N$ satisfying $400(Nf)^3\ge279\cdot10^{45}$. This is a necessary condition. A degree meeting the bound need not attain the target contrast.

## Uniform approximation error

Now take a bounded continuous causal target $F$ on the circle, with $|F(\alpha)|\ge\eta\|F\|_\infty>0$. For any degree-$N$ approximation $p$, let $\delta=\|F-p\|_\infty/\|F\|_\infty$. Since $F(\alpha+U)=0$, the two endpoint errors plus the change of $p$ between them give

$$
\eta\le2\delta+(1+\delta)NU,\qquad
\delta\ge\max\left(0,\frac{\eta-NU}{2+NU}\right).
$$

For $N=256$ and $\eta=1/2$, even the largest near value $U=3.22320\times10^{-10}$ gives $\delta>0.24999994$. A weak early feature relative to a large interior peak has smaller $\eta$ and a weaker bound. This estimate requires a finite supremum and does not apply directly to a singular point impulse.

## Fraction of the squared norm in the early annulus

Let $T$ be a nonzero tensor field of degrees through $N$ on the spatial slice. Define $E$ by $\rho+L<\theta\le\rho+\Theta(L)$. On each full great circle through the cap center, $g(\theta)=\sin\theta\,T_{AB}(\theta)$ has degree at most $N+1$ for each ambient entry. Cauchy–Schwarz on its $2N+3$ Fourier coefficients and Parseval give

$$
|g(\theta)|^2\le\frac{2N+3}{2\pi}\int_0^{2\pi}|g(t)|^2\,dt .
$$

The two arcs in $E$ have combined length at most $2U$. Integrate the bound over them, sum the entries and average over the initial direction $w$. The factor $\sin^2\theta$ supplies the spherical volume element. Both integrals cover the sphere twice, and the physical radius is constant on the slice. Therefore

$$
\frac{\int_E |T|^2\,d\Omega_3}{\int_{S^3}|T|^2\,d\Omega_3}
\le \min\left(1,\frac{(2N+3)U}{\pi}\right).
$$

At $N=256$ the near fraction is at most $5.2838\times10^{-8}$ across the five families. The far fraction is at most $7.51711\times10^{-6}$. [resolution.csv](resolution.csv) gives each upper bound rounded upward in trillionths. These fractions concern the spatial squared norm. Inferring wave energy or detector sensitivity would require additional physics.
