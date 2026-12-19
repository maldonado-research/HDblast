# Extending the characteristic solution to the moving receiver

[Overview](README.md) · [Wall equations](wall.md) · [First reply](reflection.md) · [Metric code](wall.py)

**Fixed angular mode.** Under the assumptions below, the two-sided linear source solution extends uniquely in the stated affine gauge through the gap to an absorbing wall, up to any regular compact interval before the first signal back at the emitter. The additional data are the wall's initial round state and its material law. An angular part of a second derivative of the optical shear can have a jump across the first returning ray. Treat the two sides separately.

This statement concerns the retarded, piecewise smooth solution with no added front sources, one scalar harmonic at a time. It assumes the [source solution and front preparation](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md), a nondegenerate radial chart, identical gaps on the two faces of the receiver and an initially unperturbed, expanding wall. Its radiation is either a perfect fluid for any fixed $\ell\ge2$ or the [specified massless gas](kinetic.md) for $\ell=2$ with fixed finite rate. We use the reflection-symmetric Israel condition, tension $B=9/8$, no pressure from the other side beyond the identical copy, and no independent incident perturbation from the region ahead of the initial outgoing ray. All perturbations below are first order in amplitude.

## The two clocks

Use the source proper time on the background as emission label $u$, measured from launch. A radius on an outgoing ray is $R=e+b x$ in the [affine coordinates](../HDBLAST_UNEVEN_LAUNCH_20261219/metric.md). Here $e=1.8$, $b=\sqrt{1+e^2}-2e\Sigma$, $\mu=e^2(1+e^2-b^2)$ and $f(R)=1+R^2-\mu/R^2$. The Vaidya retarded coordinate increment is $du/b$. The [background clock and power equations](../HDBLAST_CAUSAL_REPLY_20261218/order.md) therefore give, with $r$ the receiver radius, $z=1/r$, $U=r^4\mathscr R$ and $y=B+\mathscr R+J$,
$$
 J=\sqrt{(B+\mathscr R)^2-1-z^2+\mu z^4},\quad
 z'=-yJ/b,\quad U'=2e^3 b\Sigma j/y,\qquad N=d\tau/du=ry/b .
$$
The initial radius is $r_1=2.4667481301482868$ with $U=0$ from [first-light timing](../HDBLAST_UNEVEN_LAUNCH_20261219/first_light.py). The receiver position is $X=(r-e)/b$. The metric coefficient $H=f(R)/b^2+2b'x/b$ obeys $H(u,X)+2X'=N^2$. For the cutoff $r=6$, $u_6=0.43696943498694$ and $\tau_6=1.79601877911$. The first inward signal sent at reception reaches the emitter at $u_*=0.50490940702548$. No source data in this study depend on a choice of receiver stress. Radius 6 is an evaluation convention on the background.

## Propagation on each side of the first return ray

Along an inward characteristic, $dx/du=-H/2$ or $dR/du=-f/(2b)$. In the inner part of the gap label these rays by their arrival time $v$ on the emitter. This gives the triangle $u\le v\le u_*$ restricted to $0\le u\le u_6$. All inward data there come from the original round front. The initial condition $R(v,v)=e$ is only a coordinate prescription. On the outer part label an inward ray by $s$, the emission label at the wall when it left. Then $R(s,s)=r(s)$, $0\le s\le u\le u_6$. The common ray has $v=u_*$ and $s=0$. Both label Jacobians are positive. With $\mathcal D=\partial_u-H\partial_x/2$ the corresponding affine separation satisfies
$$
 \mathcal D\log x_v=\mathcal D\log x_s=-H_x/2,\qquad
 x_v(v,v)=1/2,\qquad x_s(s,s)=N(s)^2/2 .
$$

Use the same radial integrals as in [the launch construction](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md). At fixed $u$ they run from the emitter to the common ray and then to the requested outer position. In particular the volume perturbation $\mathcal A=\psi-Lh/3$ is known analytically from the source,
$$
 \mathcal A=-\nu/3+(ex/R)A_0,\qquad
 A_0=(\theta+\kappa)/3+(b/(2e)-2\Sigma)q .
$$
Thus $\mathcal A_u$ and $\mathcal A_{ux}$ in the equation for $m$ require only source derivatives at fixed $x$. The term $\mathcal A'$ in the wall density is the total derivative. Distinguishing these derivatives avoids implicit differentiation of the moving boundary value.

Write $G=h_x$ and $V=\mathcal D h$. The radial equations supply $\psi,I,w,V,m$ from $G$ using only zero-order occurrences of $G$ under radial integrals. Also $\mathcal D G=V_x+H_x G/2=:\mathcal F$, where the radial equation eliminates $V_x$. The wall value is
$$
 g_b(u)=\frac{2}{N^2}\left[V(u,X)+\frac{D-w(u,X)+N\Pi}{r^2}\right],
 \qquad
 G(u,s)=g_b(s)+\int_s^u\mathcal F(t,s)\,dt .
$$
Here $D$ is displacement in the affine coordinate, $\Pi=0$ for perfect radiation, and $G(u,s)$ in the last equality uses the new label. Integrate the [wall equations](wall.md) for $D,M$ and, if needed, [the quadrupole law](gaswall.md) for $\Pi$ from zero. No step divides by the deposited radiation density.

## Why this closes

Subtract two candidates with the same inner data. A difference of any outer radial integral at $(u,s)$ is bounded by a constant times $\int_0^s|\Delta G(u,z)|\,dz$, also after iterating the finite radial hierarchy. Consequently the dependence of $g_b$ on the profile contains an integral, even though the boundary term is at the current time. Its remaining dependence is bounded by $C(|\Delta D|+|\Delta\Pi|)$. The transport source $\mathcal F$ and the right sides of the wall equations are bounded linear functions of current profiles and wall variables. The wall equations can include the endpoint trace of $G$ without a radial integral, since they are integrated in time.

For detail, weight the profile by $e^{-k(u+s)}$ and the wall variables by $e^{-2ku}$ in the supremum norm. Apply a single integral iteration to profiles and wall variables. A radial integral gains $1/k$, a time integral along an inward ray gains $1/k$ and a wall time integral gains $1/(2k)$. Every upper limit respects the weights. The norm differences $a$ for profiles and $b_w$ for wall variables therefore obey
$$
 a_{\rm new}\le C a/k+C b_w,\qquad
 b_{w,\rm new}\le C(a+b_w)/k .
$$
For large $k$ this is a contraction in $a+\sqrt{k}\,b_w$. The bound may depend on the angular degree, material parameters and regular domain. This proves existence and uniqueness on the stated region. To differentiate in $s$, first use transport for $\partial_u G|_s$. Differentiating the radial integrals on the wall uses this derivative and the endpoint integrand. Hence $g_b'$ is determined without an unknown profile derivative. The differentiated transport equation is then a linear ordinary equation along the ray for $G_s$. Repeating with lower derivatives known gives smooth one-sided fields for smooth data.

At $s=0$ the boundary value is zero. Both sides solve the same transport equation there since the outward integrals agree, so $G$ is continuous. At the tip the [initial relations](gaswall.md) give $g_b'(0)=0$ and the original front gives zero first derivatives of $G$. Along the common ray the equation for $\partial_x G$ is linear with common lower-order terms and equal initial data. Thus this derivative also agrees. The radial reconstructions and the transport equation then match the metric and its first derivatives across the ray, with no distributional source. In particular $h$ follows by integrating $G$, and $\mathcal D h=V$ by the radial identity and the launch value. The radial constraints of the [earlier proof](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md) propagate through this interface. The remaining Israel component follows from angular Codazzi as in [the junction calculation](wall.md). The [jump calculation](reflection.md) shows why demanding one further derivative of curvature throughout would be inconsistent with nonzero initial drive.

## Numerical implementation

[wall.py](wall.py) uses Chebyshev–Lobatto nodes, integrated polynomial interpolation and fixed-point iteration. The inner return labels extend to $u_*$ even though we report only through $u_6$. A smooth extension of the inner equations off their physical triangle implements the antiderivatives. On the reflected wedge use $y=s/u\in[0,1]$. The grid collapses to the first catch at zero. With $t=qu$ the characteristic integral is
$$
 u\int_y^1 \mathcal F(qu,y/q)\,dq
$$
where the second argument is now a fractional label. Gauss–Legendre quadrature and tensor interpolation build a fixed matrix. Radial quadrature uses $u x_s$ in that patch. The damping term in the gas equation is integrated implicitly. These discretization choices require numerical checks separate from the continuum argument.

The first returning ray provides a particularly sensitive check. Differentiate the computed metric on both sides and compare the radial derivative jump of the affine curvature to its independent transport law. At the cutoff the predicted value is $-0.03530890558$ for unit initial drive. On the unit-rate quadrupole, 15, 19 and 23 nodes per coordinate give absolute discrepancies of about $1.11\times10^{-4}$, $1.26\times10^{-6}$ and $1.22\times10^{-8}$ respectively. Above 29 nodes, roundoff can dominate the differentiated result. The test excludes the collapsed tip and uses $u>0.1$ for the full jump comparison.

[The independent curvature solver](weyl.md) uses different variables, coordinates and Legendre grids. [Direct geometry tests](gaugecheck.md) use the displaced graph. Neither establishes stability beyond first order, control of an angular series, or persistence after the first reply reaches the source.
