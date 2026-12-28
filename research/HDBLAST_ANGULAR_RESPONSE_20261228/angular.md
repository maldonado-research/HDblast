# Angular disturbances with zero first-order stress

[Exact dimension check](angular.py)

The index-8 emitter uses the unit map $N=Y_7/8$ made of a complete real degree-seven scalar harmonic basis on the unit three-sphere, normalized in probability measure. Its 64 components obey $\Delta N=-63N$. Write the two bulk multiplets as $\Phi_i=\psi_i N$. A nonspherical perturbation can satisfy the linearized gravitational constraints even with zero metric perturbation. Here is a family for which this holds pointwise, without angular averaging.

## A polynomial construction

Take a vector $X$ of 64 real degree-$\ell$ harmonics. Extend each harmonic as a homogeneous harmonic polynomial on $\mathbb R^4$. Define
$$
K(x,y)=N(x)\cdot X(y).
$$
Use the subspace for which **all derivatives of total order at most two, including order zero, vanish at $x=y$**. Call this the diagonal two-jet condition. It implies, for all angular indices $a,b$,
$$
 N\cdot X=0,\qquad \nabla_a N\cdot X=N\cdot\nabla_a X=0,\qquad
 \nabla_a N\cdot\nabla_b X=0 .
$$
These are inner products in the 64-dimensional target. The last identity holds even before symmetrizing in $a,b$.

For $3\le\ell\le 7$, write $x=(z,w)$ and $y=(Z,W)$ as pairs of complex coordinates. One explicit choice is
$$
 K(x,y)=\operatorname{Re}\!\left[z^{7-\ell}(zW-wZ)^\ell\right].
$$
The holomorphic expression has harmonic real part separately in each argument, of degrees seven and $\ell$. Its expansion in the $N^A(x)$ basis uniquely defines real $X^A(y)$, for example by $X^A(y)=64\int N^A(x)K(x,y)\,d\mu(x)$. It is nonzero at $x=(1,0)$, $y=(0,1)$. Each of at most two derivatives leaves a determinant factor at the diagonal. For $\ell<3$ the test forces $K=0$ since the Taylor expansion in $y$ about $x$ already ends by order two.

## Why the gravitational equations allow these directions

Set $\delta N=\xi(u)X$ and $\delta\Phi_i=f_i(u,r)X$, with the clock, phase, metric and shell positions unperturbed. The unit constraint holds to first order. Every first variation of a canonical kinetic or gradient stress contracts a background $N$ or $\nabla N$ against $X$ or $\nabla X$. Each contraction vanishes. The potential depends on the angular vectors only through pairwise inner products, whose first variations also vanish. The same holds for the clock and phase forcing, scalar energy flux, normal force, mixed angular momentum fluxes and the stipulated receiver heating law when the reflection condition acts identically on every component. A zero metric perturbation therefore satisfies both linearized Einstein equations and shell junction conditions. No angular variation of the core or free gravitational wave needs to be added.

The angular Laplacian on $X$ is multiplication by $-\ell(\ell+2)$. The force perturbations remain proportional to $X$ since the background coefficients in the potential depend only on proper age. Consequently this subspace is preserved by the linearized matter equations with the same componentwise receiving boundary. A diffeomorphism changes the background $N$ only along $\nabla_a N$, orthogonal to $X$. A constant internal rotation of $N$ has degree seven and cannot generate any of the lower-degree modes. The test describes physical directions in the stated global-symmetry model.

At launch the interaction with the angular field vanishes and the emitter is at rest. For unit mean-square $X$, the second derivative of the surface gradient energy per area along a unit-length variation with tangent $X$ is
$$
 \frac{c_N}{s(0)^2}\big[\ell(\ell+2)-63\big].
$$
This follows by integrating $|\nabla X|^2$ by parts and using $N\cdot\delta^2N=-|X|^2$. The four degrees below seven in this family give negative initial curvature. This fact alone does not determine growth over the launch interval. Coupling to the evolving bulk, the time-dependent material and any later return must still be included. Quadratic stresses generally do not vanish.

## Counting the directions

| Degree $\ell$ | Input dimension | Rank of derivative test | Kernel dimension | $\ell(\ell+2)-63$ |
|---:|---:|---:|---:|---:|
| 0 | 64 | 64 | 0 | −63 |
| 1 | 256 | 256 | 0 | −60 |
| 2 | 576 | 576 | 0 | −55 |
| 3 | 1024 | 914 | 110 | −48 |
| 4 | 1600 | 1280 | 320 | −39 |
| 5 | 2304 | 1684 | 620 | −28 |
| 6 | 3136 | 2136 | 1000 | −15 |
| 7 | 4096 | 2646 | 1450 | 0 |

This gives **2,050 independent directions** with negative initial curvature, per emitter, counting angular patterns once. They are orthogonal across degrees and one may orthonormalize within each degree. The number is exact for the direct sum of the tested degree-by-degree kernels below seven. It is a lower bound on the number of negative directions if more general perturbations are admitted. The count does not multiply by initial velocities, radial profiles or field copies. It does not count growing solutions.

One way to anticipate the dimensions uses $S^3=SU(2)$. The degree-$p$ harmonics transform under left and right rotations as spins $(p/2,p/2)$, as seen by restricting the degree-$p$ matrix coefficients of the symmetric-power representation. Under simultaneous rotations of $x,y$, the usual addition of two spins gives spins
$$
 j_L,j_R\in\{(7-\ell)/2,(7-\ell)/2+1,\ldots,(7+\ell)/2\}
$$
independently, with each pair occurring once for $\ell\le7$. The subgroup fixing a point is the diagonal $SU(2)$. The smallest spin of a pair under that subgroup is $|j_L-j_R|$. Derivatives up to order two at the common point furnish at most spin two, since tangent vectors have spin one and radial components have spin zero. Thus every pair with $|j_L-j_R|\ge3$ passes the test by rotational covariance. Summing $(2j_L+1)(2j_R+1)$ over those pairs gives the displayed kernel dimensions. The following independent arithmetic check also proves there are no further directions for this particular test at the stated degrees.

## Exact check with no group theory input

Run **python3 -IB angular.py** with assertions enabled. It uses only standard-library integer arithmetic. Complexifying the real polynomial test preserves its rank. In the complex linear coordinates $a=z,b=w,c=-\bar w,d=\bar z$ the Euclidean Laplacian is $4(\partial_a\partial_d-\partial_b\partial_c)$. The coefficients of $u^i v^j$ in
$$
 (a+ub+vc+uvd)^p
$$
are harmonic by direct differentiation. Their disjoint monomial supports and nonvanishing give $(p+1)^2$ independent polynomials, the full dimension by subtracting the degree-$(p-2)$ homogeneous count from the degree-$p$ count. Negative degrees count as zero. Use separate bases for the two arguments of $K$.

It suffices to test all $y$ derivatives of order $\min(2,\ell)$ on the diagonal. Euler homogeneity recovers lower orders, and derivatives of the diagonal identities by $\partial_x+\partial_y$ then give the missing derivatives involving $x$. Vanishing on the unit sphere extends by homogeneity. The script forms the coefficient vectors of these derivatives, separates them into blocks by the sums of the two basis indices and checks that different blocks have disjoint output support. Integer elimination in each block gives the stated ranks. The spin-count formula enters only as a final comparison.
