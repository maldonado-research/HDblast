# A transported bound with both helicities and longitudinal fields

In the [impulse estimate](excursion.md), the cost of a large excursion is controlled by the distance traveled in momentum space. What if projection onto only two waves has omitted much of the current? Under the same local production and global work assumptions, **the scalar keeps climbing through both control turn times even when the entire band below is allowed**. The quantitative bounds are

$$
 r < 3.9\times10^{-23}\quad(0\le t\le .002),\qquad
 u>.118\quad(300000\le s\le .002\lambda).
$$

Using the checker’s tighter bound of 3.830 × 10⁻²³, $r$ is below $5.6\times10^{-21}$ of the scalar kinetic density on that late interval. The proof leaves open how the individual waves share energy.

A [sharper transport estimate](motion.md) uses the Lorentz force identity and reaches cutoff 1200. The simpler proof here only needs a bound on the size of the magnetic force.

## Which fields and particles are included?

Take any volume-orthonormal set consisting of the following real one-forms on the unit three-sphere, identifying vectors and forms by the metric.

* Coexact curl modes of either sign, with $2\le |n|\le16$.
* Longitudinal modes obtained by taking gradients of scalar harmonics of degrees $1\le \ell\le16$. Their curl eigenvalue is zero.

Use fixed spatial profiles and global coefficients, with arbitrary mixtures within each eigenspace. The band includes the two original waves, the leading [additional harmonics](closure.md) and the indicated gradients. Use the contact initial conditions, seed cap, either incident signal and the shell bootstrap from [the impulse estimate](excursion.md). Use only transverse magnetic seeds. Take the electric field to be the full vector $Py$ in the chosen subspace and the corresponding magnetic field $-Px$.

At every position impose the fresh source floor of that estimate with $\xi=1$, calculated from the full local electric magnitude. The same rate omission allowance applies. Keep all particles, whose initial momentum offsets after multiplication by the sign of their charge have zero conditional mean at each birth point and time. Allow causal collisionless transport with the Lorentz force in those fields. The work of the current, projected at the particles' actual positions, must agree with the global particle energy change after including birth cost and the mass term. For longitudinal components take $x_i=0$ throughout, with electric work counted in the same budget. These assumptions concern a projected model. They do not establish Gauss's law, the accuracy of the local source in a magnetic field or the adequacy of a finite band.

## Uniform estimates on profiles

Use the orthonormal Killing frame of [the current decomposition](closure.md). Each component of any field in this band lies in the scalar harmonic space of degrees 0 through 16. In fact for a divergence-free curl eigenfield $F$ the identity for curl squared gives

$$
 -\Delta F=n(n-2)F
$$

componentwise in this frame. The scalar degree is $n-2$ for positive $n$ and $|n|$ for negative $n$. For a gradient the components are Killing derivatives of its scalar, which preserve scalar degree.

In degree $\ell$ put $k=\ell+1$. The scalar eigenvalue of $-\Delta$ is $k^2-1$ and the dimension is $k^2$. These follow by restricting homogeneous harmonic polynomials on four-dimensional Euclidean space to the sphere, using the radial Laplacian and subtracting the dimension in degree $\ell-2$ from that in degree $\ell$. For a real orthonormal basis in that degree, the sum of its squared values is rotation invariant and therefore constant. Its volume average gives $k^2$. The sum of squared derivatives in any unit direction is also constant on the unit tangent bundle. Summing over three orthogonal directions and integrating by parts gives the directional value $(k^2-1)k^2/3$.

By Cauchy–Schwarz, point evaluation and directional differentiation on this scalar space have norms bounded by

$$
 \sqrt{\sum_{k=1}^{17} k^2}<43,\qquad
 \sqrt{\tfrac13\sum_{k=1}^{17}(k^2-1)k^2}<330 .
$$

Apply these bounds to the three coefficients separately and add squares, using that their squared volume norms sum to the field's squared volume norm. The same evaluation bounds hold on vector coefficients. For the covariant derivative in a unit direction, the frame itself contributes at most the pointwise field norm. Indeed on this bi-invariant frame the connection on constant coefficient fields is half the bracket, a signed cross product with the direction. Thus for the local profile map one has

$$
 \|P\|_{\mathrm{op}}\le43,\qquad
 \|\nabla_v P\|_{\mathrm{op}}\le373\quad(|v|=1).
$$

## Contradiction at the first large excursion

Write $A'=y$ in conformal time, $T_*=906000$, $R=.125T_*$ and $c_*=(16/12)\,5.65\times10^{-9}$. Up to the first $|A|=R$, $|x|\le X_0+c_*R$ with $X_0=3.17\times10^{-18}$. The [transport argument](excursion.md) gives a combined impulse error, relative to $R$, at most

$$
 \frac{2\cdot373\,T_*}{a_0\lambda}
 +43T_*\left(\frac{X_0}R+c_*\right)<.612 .
$$

The first term comes from integrating the electric force by parts in a parallel frame. The second bounds the total magnetic impulse along the path. They use the largest **absolute** curl eigenvalue, 16. For the **range** of the signed quadratic work primitive, include both signs, giving $n_++n_-\le32$.

At a hypothetical first hit, define $L=|P A|$ at each birth position. As in the two-profile proof, the particle cost still counts projected record advances through $(L-.612R)_+$. Normalization implies that the root mean square of this effective distance is at least $d=.388R$. The lower particle cost and upper total work bounds are then incompatible.

$$
 D\ge \frac{.00147\,d^3}{2.72\,T_*}
 e^{-.258 T_*/d}-10^{-23}T_*R >246,
 \qquad
 Q\le5.01\times10^{-36}+1.98(2X_0R+c_*R^2)<192 .
$$

Hence no hit occurs. The work bound holds throughout, proving the stated density cap and closing the same shell bootstrap. This applies to solutions from contact. The separate numerical comparisons restarting with a prescribed drive do not independently solve that coupled problem.

Run the shared shell checks followed by the [band checker](band.py).

    python -I -B excursion.py
    python -I -B band.py
