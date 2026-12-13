# Does an equal two-cell average represent waves on a three-sphere?

**No smooth orthonormal pair of wave profiles can give the two-cell pair production rates for both pure waves and a nontrivial mixture at the same root mean square field.** The two-cell rule gets the mean square exactly right. Its error for the local pair source can have either sign.

For example, at a root mean square strength of $.035E_0$ and a quarter of the mean square in harmonic 12, the two-cell source is 6.683 times the spatially uniform value. Two explicit sets of spherical harmonics with the same modal energies give 22.429 and 3.105 times that value. With only harmonic 12 present, one of these profiles gives **75.937 times** the uniform value.

This example tests the instantaneous, unsuppressed locally constant field approximation (LCFA) used as an ingredient in [Cloud 8](https://doi.org/10.5281/zenodo.25137494). It assumes an empty initial population, unit radius ratio, no spatial transport and no magnetic deflection. The test holds the field fixed across the comparison. The actual response can damp the strongest regions preferentially. None of the factors below should simply multiply a simulated yield or a peak field.

## What follows from smoothness alone

Use angle brackets for normalized volume average. Write the electric field in units of $E_0$ as $\mathbf e=r(aV_3+bV_{12})$, with $r>0$, $a^2+b^2=1$ and $\langle V_i\cdot V_j\rangle=\delta_{ij}$. The coefficients are the amplitudes **seen by the charge** divided by their root sum of squares. Any coupling reduction of mode 12 is already included. Write $c=b^2$ and $X=|\mathbf e|^2/r^2$. The two equal cells use $X=(a\pm b)^2$, each with probability one half. Both descriptions have $\langle X\rangle=1$.

Use the rounded trial mass $\mu=.28612$ and put $\kappa=\pi\mu^2/r$. After integrating over transverse momentum and omitting a common factor, the local pair rate is $r^2 F_1(X)$ where

$$
F_\beta(X)=X^\beta\exp(-\kappa/\sqrt X),\qquad F_\beta(0)=0 .
$$

The function $F_1$ is strictly convex. Hence $\langle F_1(X)\rangle\ge F_1(1)$ with equality only at constant $X$. The two cells give equality for either pure mode. Matching both pure rates therefore requires $|V_3|=|V_{12}|=1$ everywhere by continuity. For any mixture with $ab\ne0$ this would confine $X$ to $[1-2|ab|,1+2|ab|]$. The two-cell answer is the mean of the endpoint values, the upper bound from the chord of $F_1$ at mean one. Equality requires $X$ to take endpoint values only. A continuous function on a connected sphere taking only those values would be constant, contrary to mean one. This proves the obstruction. It does not set the error for a chosen history.

## Two explicit positive-helicity profiles

On the unit $S^3\subset\mathbb C^2$ use complex coordinates $z_1,z_2$ and the coframe

$$
\eta=\operatorname{Im}(\bar z_1\,dz_1+\bar z_2\,dz_2),\qquad
\theta=z_1\,dz_2-z_2\,dz_1 .
$$

The rows $(\bar z_1,\bar z_2)$ and $(-z_2,z_1)$ form a unitary matrix with determinant one. On tangent vectors the first row gives $i\eta$ and the second gives $\theta$. Thus $(\eta,\operatorname{Re}\theta,\operatorname{Im}\theta)$ is an orthonormal coframe. Use its orientation. Then $d\theta=2i\eta\wedge\theta$ and $*(i\eta\wedge\theta)=\theta$. If $P$ is holomorphic and homogeneous of degree $j$, Euler's identity gives $dP=ijP\eta+Q\theta$ on the sphere for some $Q$. Hence

$$
*d(P\theta)=(j+2)P\theta .
$$

The real one-form $V(P)=\operatorname{Re}(P\theta)$, identified with its metric-dual vector as needed, is a coexact curl eigenmode. It has norm $|P|$, with $V(P)\cdot V(Q)=\operatorname{Re}(P\bar Q)$. This directly realizes the [spherical curl convention](https://github.com/maldonado-research/HDblast/blob/15057b9f08b93f04a4c12185c173e15dee092b9a/research/HDBLAST_WAVE_CURRENT_20261212/study/model.md).

Take $V_3=V(\sqrt2 z_1)$ and either of the following for $V_{12}$.

* **Coincident maxima.** $V(\sqrt{11}\,z_1^{10})$ peaks on the same circle as $V_3$.
* **Disjoint maxima.** $V(\sqrt{11}\,z_2^{10})$ peaks on the other coordinate circle.

Set $t=|z_1|^2$. The sphere coordinates $z_1=\sqrt t\,e^{i\phi_1}$ and $z_2=\sqrt{1-t}\,e^{i\phi_2}$ have normalized volume $dt\,d\phi_1\,d\phi_2/(2\pi)^2$. Thus $t$ is uniform on $[0,1]$ and the angles are independent uniform phases. The squared lengths are $2t$ and $11h^{10}$ with $h=t$ or $1-t$, each with mean one. The relative angle $9\phi_1$ or $10\phi_2-\phi_1$ is uniform modulo $2\pi$, giving orthogonality. It follows that $X$ has the distribution of

$$
\left|\sqrt{2(1-c)t}+\sqrt{11c}\,h^5e^{i\psi}\right|^2
$$

with $\psi$ uniform and independent of $t$. For a pure harmonic 12 the amplitude profile is $\sqrt{11}\,h^5$, peaking at $\sqrt{11}$ times its root mean square. The field also vanishes on a circle. Smooth wave structure creates these variations even when the average energy is fixed.

## Why the current needs an extra projection

The instantaneous modal work is $\sum_i e_i\langle V_i\cdot\mathbf J\rangle=\langle\mathbf e\cdot\mathbf J\rangle$ when $\mathbf e=\sum_i e_i V_i$. For a pure mode with profile length $p$ and a current parallel to the local field, the modal projection weights the local magnitude by $p$. A spatial average of current magnitudes misses that factor.

For a separate diagnostic prescribe a time-independent electric field, unit radius ratio and zero initial population. Use the same unsuppressed local source throughout with no particles lost or scattered. A particle born at zero longitudinal momentum with transverse label $z$ and age $s$ has energy

$$
\omega(s)=\sqrt{\mu^2+|\mathbf e|z/\pi+|\mathbf e|^2s^2},
\qquad \text{weight }e^{-z}dz .
$$

At each point the energy is the constant creation rate counting both charges times the age integral of mean $\omega$. Its time derivative, including birth cost and acceleration, therefore equals that rate times the mean $\omega(s)$ at the age of the oldest particles. Dividing the power by elapsed time and letting the time grow gives the rate times $|\mathbf e|$. The error per unit creation rate is at most $\sqrt{\mu^2+|\mathbf e|/\pi}/s$. The spatially averaged limiting power slope is consequently proportional to $r^3\langle F_{3/2}(X)\rangle$. This limit is a projection check for a prescribed, continuously supplied field. A dynamical wave need not last that long.

There is a further constraint from Gauss's law. At switch-on the local birth current is proportional to $\mathbf e\,g(|\mathbf e|)$ where

$$
g(v)=e^{-\pi\mu^2/v}\int_0^\infty e^{-z}\sqrt{\mu^2+vz/\pi}\,dz .
$$

For $v>0$ this is strictly increasing with positive derivative. Even if the electric field has zero divergence, the current has a divergence term proportional to $g'(|\mathbf e|)\mathbf e\cdot\nabla|\mathbf e|$. For the pure first profile, on the real arc $(\cos\chi,\sin\chi)$ with $0<\chi<\pi/2$, the unit tangent has $\theta(\partial_\chi)=1$. There $V_3=\sqrt2\cos\chi\,\partial_\chi$ and $V_3\cdot\nabla|V_3|=-2\cos\chi\sin\chi\ne0$. Thus the full local current cannot generally remain in the two transverse modes. A spatial evolution needs a consistent charge density and longitudinal response or a compensating current. The modal work identity alone does not supply them.

## Checked ratios

Each number is divided by the corresponding result in a uniform field at the same root mean square $r$. The absolute error of each ratio is below .001 for the stated parameters. Fractions $c$ refer to the instantaneous field seen by the particles. They are independent of the initial magnetic seed split.

| $r$ | $c$ | Pair rate, cells | Coincident | Disjoint | Power slope, cells | Coincident | Disjoint |
|---:|---:|---:|---:|---:|---:|---:|---:|
| .030 | 0 | 1.000 | 4.625 | 4.625 | 1.000 | 6.004 | 6.004 |
| .030 | .25 | 9.279 | 43.669 | 4.236 | 12.675 | 100.344 | 5.925 |
| .030 | .50 | 12.316 | 86.742 | 26.150 | 17.418 | 229.394 | 53.733 |
| .030 | 1 | 1.000 | 165.128 | 165.128 | 1.000 | 466.569 | 466.569 |
| .035 | 0 | 1.000 | 3.529 | 3.529 | 1.000 | 4.548 | 4.548 |
| .035 | .25 | 6.683 | 22.429 | 3.105 | 9.129 | 50.507 | 4.228 |
| .035 | .50 | 8.604 | 41.409 | 14.229 | 12.168 | 107.547 | 28.783 |
| .035 | 1 | 1.000 | 75.937 | 75.937 | 1.000 | 212.019 | 212.019 |

## Verification with exact spatial moments

For the spherical profiles, expand the complex quantity raised to power $m$ and multiply by its conjugate power. Only equal phase powers survive. Thus

$$
\langle X^m\rangle=
\sum_{j=0}^m {m\choose j}^2[2(1-c)]^j(11c)^{m-j}
\int_0^1 t^j h^{10(m-j)}\,dt .
$$

With $k=10(m-j)$ the integral is $1/(1+j+k)$ for coincident maxima and $1/[(1+j+k){j+k\choose j}]$ for disjoint maxima. For the two cells retain only even powers in the signed binomial expansion, giving $\sum_{j=0}^m {2m\choose 2j}(1-c)^j c^{m-j}$. These moments are rational for every table entry.

In all cases $0\le X\le13$ by Cauchy–Schwarz. The [checker](spatial.py) uses NumPy to propose degree-40 polynomials on this interval. It rounds the Chebyshev coefficients to multiples of $10^{-15}$, then verifies each resulting polynomial $P$ independently with integer and rational arithmetic. For $z=\kappa/\sqrt X$,

$$
F_\beta''(X)=X^{\beta-2}e^{-z}
\left[\beta(\beta-1)+(\beta-3/4)z+z^2/4\right].
$$

Both functions extend smoothly by zero at $X=0$. Since $\kappa>7$ and $z^je^{-z}\le j!$, the absolute second derivatives are at most $30/(4\cdot49)$ and $3.75/7$ respectively. For the polynomials the checker verifies $|P''|<.3$ using the Chebyshev bound $\max_{[-1,1]}|T_j''|\le j^2(j^2-1)/3$ and the squared rescaling factor $(2/13)^2$. The bound follows by writing $T_j'(\cos\theta)=j\sin(j\theta)/\sin\theta$ as a nonnegative sum of cosines, differentiating once more in the polynomial variable and using $|T_i'|\le i^2$.

On the 16,385 equally spaced grid points the verified residual is below $5\times10^{-9}$. Square roots are bounded by integer square roots at spacing $10^{-24}$. The exponential check uses $3.14159265358979<\pi<3.14159265358980$ and $(1-z/L)^L\le e^{-z}\le(1+z/L)^{-L}$ for $0\le z<L=2^{40}$ with outward rounding after every squaring. The zero endpoint is handled separately. Since $|(F_\beta-P)''|<1$, linear interpolation of the residual adds at most $13^2/(8\cdot16384^2)$ between grid points. This uniform error survives averaging. The code averages the polynomial by exact moments, divides by the enclosed $e^{-\kappa}$ and checks both ends against the reported tolerance. Run it with Python and NumPy.

    python -I -B spatial.py

## Which current tests survive on the sphere?

The pair production rates can change substantially with geometry. A different property survives for both explicit spherical profiles. **An instantaneous current with antipodal symmetry has zero projection on harmonic 3 whenever only harmonic 12 is electric.** This does not require a uniform magnitude, a local conductivity or even a linear response.

Let $T$ pull a one-form back by the antipodal map $z\mapsto-z$. It is an isometric involution for the volume-averaged inner product. Because $T\theta=\theta$, a homogeneous polynomial of degree $j$ gives $TV(P)=(-1)^j V(P)$. In particular $TV_3=-V_3$ and $TV_{12}=V_{12}$. Take $E=aV_3+bV_{12}$, and at a fixed time let $J=\mathcal C(E)$ be a response on the space of fields. Assume

$$
 \mathcal C(TE)=T\mathcal C(E).
$$

Any other arguments of the response must be invariant under the comparison or transformed with the field. For example, a given anisotropic particle distribution can break this assumption. At $a=0$ we have $TE=E$, so $TJ=J$ and $J_3=\langle V_3,J\rangle=0$. For an actual measured or simulated current at this zero, the minimum root mean square change needed to make it antipodally symmetric is

$$
 \left\|\frac{J-TJ}{2}\right\|_2 \ge |J_3|.
$$

Indeed $(I+T)/2$ is the orthogonal projection onto the symmetric subspace. This statement also allows spatially nonlocal instantaneous operators.

For a monotone operator, meaning $\langle E-F,\mathcal C(E)-\mathcal C(F)\rangle\ge0$ for every pair, choose $F=TE$. The left side becomes $4aJ_3$, hence the long wave cannot gain energy through that response. If the response is also odd, choose $F=-TE$ to obtain $4bJ_{12}\ge0$. These are separate restrictions on the two work signs. Positive total dissipation alone does not imply them.

**A counterexample if symmetry is lost.** Put $d=V_3\cdot V_{12}$, choose $0<\rho<1$ and fix a conductivity $\sigma(z)=1-\rho d(z)/\sqrt{22}$. Since $|d|\le\sqrt{22}$ this is everywhere positive. The local law $J=\sigma E$ is odd and monotone. But $Td=-d$, so the operator does not commute with $T$. At $a=0$ it gives $J_3=-\rho b\langle d^2\rangle/\sqrt{22}$. The phase average of $\cos^2\psi$ is $1/2$, hence

$$
 \langle d^2\rangle=11\int_0^1 t h^{10}dt=
 \begin{cases}11/12 & h=t,\\ 1/12 & h=1-t.\end{cases}
$$

For positive $b$ the projected current remains negative at small positive $a$. Thus spatial variation alone can imitate the work sign of a current with memory. Measuring a nonzero projection at the long-wave zero would test a joint hypothesis of symmetry and instantaneous response. The two-cell simulation has memory by construction. This argument makes no prediction of the actual work sign for freely moving particles on the sphere.
