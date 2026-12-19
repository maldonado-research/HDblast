# Transport beyond the first return

[Study](README.md) · [Metric solver](receive.py) · [Curvature formulation](curvature.md) · [Observable](flux.md)

We extend the [early receiver evolution](../HDBLAST_RECEIVER_TIDES_20261219/evolution.md) to a moving inner boundary in the family of rays coming back from the wall. The main issue is which boundary supplies each datum. If one prescribes both the inward shear at the wall and an independent inward shear at the emitter, the problem is generally overdetermined.

## Inputs

Use the [launch and core equations](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md) with $G_{AB}-6g_{AB}=6T_{AB}$ in five dimensions. The vacuum core can develop an angular gravitational perturbation. The spherical emitting layer stays at $e=9/5$, with $p_e=\Sigma$. At first order it can deform. The [source junction and drive](../HDBLAST_FIRST_ECHO_20261219/evolution.md) include normal recoil and pressure work. The two identical copies of the outgoing gap meet at an absorbing receiver with tension $B=9/8$. Set
$$
 A=\sqrt{1+e^2},\quad b=A-2e\Sigma,\quad \mu=e^2(A^2-b^2),\quad
 j=3A/e-e/A-8\Sigma,\quad \Sigma'=-j\Sigma,\quad \mu(0)=8.
$$
A prime denotes a derivative in the outgoing label $u$, equal to proper source age on this background. Along the receiver put $z=1/r$, $Y_r=r^4\mathscr R$ for wall radiation density $\mathscr R$, and
$$
 H_w=\sqrt{(B+\mathscr R)^2-1-z^2+\mu z^4},\quad k=B+\mathscr R+H_w,\quad
 z'=-kH_w/b,\quad Y_r'=2e^3 b\Sigma j/k,\quad N=\tau'=k/(bz).
$$
Start with $r=2.4667481301482868$, $Y_r=0$ and receiver proper age $\tau=0$ at first light. Both incident streams contribute to $Q_0=2\Sigma j(e/r)^3/N^2$. The background balance $d(r^3\mathscr R)/d\tau=r^3 Q_0-H_w r^3\mathscr R$ includes work by the expanding radiation. There is no independent returning matter stream, leakage or assigned linear gravitational wave energy.

Use a scalar harmonic of degree $\ell\ge2$. We integrate the [early wall and gap equations](../HDBLAST_RECEIVER_TIDES_20261219/wall.md) beyond the previous radius-six example up to $u_*=0.50490940702548449\ldots$. At that cut $\tau_*\simeq2.23774287$ and $r_*\simeq7.47206706$. Afterward we can still solve the emitter problem first. The [causal calculation](../HDBLAST_FIRST_ECHO_20261219/clock.md) bounds the last useful departure label by 0.098578. Inward data at the source through the entire interval considered were therefore sent before $u_*$. The endpoint used for the angular survey is $u=0.75$, safely short of the limiting outgoing label near 0.78910.

## Two parts of the returning family

Let $d$ be the outgoing label on the wall when an inward ray departs. For rays that reach the layer within the time of interest the arrival label is $V_{\rm arr}(d)$ and $s(u)=V_{\rm arr}^{-1}(u)$. At $u\ge u_*$, only $s(u)\le d\le u$ is still in the gap. For affine radius $x$ define
$$
 R=e+bx,\quad f=1+R^2-\mu/R^2,\qquad
 H=f/b^2+2b'x/b,\quad
 \mathcal D=\partial_u-\tfrac12 H\partial_x .
$$
At fixed $d$, $\mathcal D$ acts as a time derivative. Hence $\mathcal D R=-f/(2b)$, and
$$
 \mathcal D(1/R)=\frac{1+R^{-2}-\mu R^{-4}}{2b},\qquad
 J=\partial_d x,\quad \mathcal D(bJ)=-(R+\mu/R^3)J .
$$
On the wall $X=(r-e)/b$ one has $J(d,d)=X'(d)+H(d,X)/2=N(d)^2/2$. This separation is positive throughout a regular finite patch. Use $dx=J\,dd$ on each outgoing slice. The Jacobian $J$ here differs from the wall expansion rate called J in the program.

1. For $s(u)\le d\le u_*$, start each characteristic at $u_*$ with the final profile from the early solution. The interpolation coordinate is $y=(d-s(u))/(u_*-s(u))$. At earlier label $t$ on the same ray evaluate the integrand at $(d-s(t))/(u_*-s(t))$. Monotonicity keeps this inside the panel.
2. For $u_*\le d\le u$, start at the wall at $u=d$. Here $y=(d-u_*)/(u-u_*)$ with the limiting corner data at collapse. Both parts use the same ray at $d=u_*$. Integrate from the emitter through both parts for each radial primitive.

With $G=h_x$ and $V=\mathcal D h$, solve
$$
 \mathcal D G=V_x+H_x G/2,\qquad
 G(u,u)=\frac{2}{N^2}\left[V(u,X)+\frac{D-w(u,X)+N\Pi}{r^2}\right].
$$
In the second formula $G$ uses labels $(u,d)$. The [radial equations](../HDBLAST_UNEVEN_LAUNCH_20261219/metric.md) determine $V_x$ and the metric functions from $G$ and emitter data. The trace $G(u,s(u))=(Z+K)/e^2$ is a check on the evolved solution. The [remaining junction equations](../HDBLAST_RECEIVER_TIDES_20261219/wall.md) advance displacement $D$ and momentum $M$. Set $\Pi=0$ for the fluid, or evolve [quadrupole stress](../HDBLAST_RECEIVER_TIDES_20261219/gaswall.md) for isotropic injection with fixed collision rate $\Gamma$. No gas closure of this form is assumed for degree four.

At the seam carry forward the displacement, momentum, anisotropic stress, clock shift $T$, angular shift $h_{\rm geo}-h$ and background proper age. In particular $T'=N\alpha$ with lapse perturbation $\alpha$. Resetting it at the return would compare different observer ages. With $S=Nr^2G_{\rm wall}-\Pi$ and $P=\psi_{\rm wall}+bD/r$ the induced electric Weyl coefficient is
$$
 E_4=(\alpha-S'/N-P+H_w S)/2 .
$$
The independent [curvature method](curvature.md) avoids this differentiation.

## Why the continuation closes

Assume the earlier constrained source solution, compatible one-sided data and regular coefficients on a compact interval without a caustic. At fixed angular degree the same integral estimate as in the [early evolution](../HDBLAST_RECEIVER_TIDES_20261219/evolution.md) applies. For differences with fixed emitter data the radial dependence of the wall trace through $V,w$ is bounded by a constant times $\int_{s(u)}^u|\Delta G(u,d)|\,dd$. All other terms in this trace depend on wall variables. There is no undifferentiated endpoint feedback through those two radial primitives.

Weight profiles by $\exp[-\lambda(u+d)]$ and wall variables by $\exp[-2\lambda u]$. Radial integrals and fixed-$d$ time integrals gain at least a factor $1/\lambda$ in their norm bound. A transported boundary value at $d$ has weight ratio $\exp[-\lambda(u-d)]\le1$. Differences of the earlier data vanish. For profile norm $p$ and wall norm $w_b$ a single update satisfies
$$
 p_{\rm new}\le C(p/\lambda+w_b),\qquad
 w_{b,\rm new}\le C(p+w_b)/\lambda .
$$
Thus $p+\sqrt{\lambda}w_b$ contracts for large enough $\lambda$. The unique integral solution inherits the inward emitter trace by restriction to the already solved return region, which depends only on earlier wall data. This argument concerns the linear evolution at fixed mode. It gives no nonlinear or uniform high-degree stability estimate.

## Subtraction and implementation

For the physical history use the actual returned data. The [local inverse](../HDBLAST_FIRST_ECHO_20261219/inverse.md) supplies the change of drive that would reproduce the returned change of proper power with zero incoming difference. Subtract that drive in the compensated history. By linearity the physical history minus the compensated history is the response to the positive inverse drive, with zero earlier differences. Integrate it directly to avoid subtracting two nearly equal tidal histories. The clocks and geometry are recomputed to first order for this difference. A no-return continuation alone specifies no valid second wall experiment.

The program uses Chebyshev–Lobatto grids, Gauss–Legendre quadrature for the moving panel and integral iteration. The linear quadrupole damping term is solved implicitly. For short intervals the prescribed power difference is rescaled before the source inversion and the solution scaled back afterward. See [checks](checks.md) for grid changes, constraints, and a second formulation based on null curvature.
