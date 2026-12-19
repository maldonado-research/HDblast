# A returning tide is required at first light

A perfectly absorbing receiver can stop the incident **matter** and still require a returning **gravitational** signal. In the specified model a nonuniform launch forces equal linear slopes of the two wall-normalized null tides. Before the first reply the outward null contraction has zero slope. Consequently one cannot pass through the first returning characteristic with a single smooth continuation of the pre-reply solution.

Work to first order for a scalar harmonic $Y$ of fixed degree $\ell\ge2$. Use the [first-light preparation](../HDBLAST_UNEVEN_LAUNCH_20261219/first_light.md), the [emitter solution](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md) on the side untouched by any reply, and the [curvature conventions](../HDBLAST_UNEVEN_LAUNCH_20261219/gap.md). Take smooth one-sided solutions up to the first intersections, with common $C^1$ charts across the bulk characteristics and no caustics or impulsive layers. At the timelike receiver itself retain its Israel jump. Assume the returning characteristic carries no new dust stream or jump in the transmitted incident intensity. The result is a local compatibility test.

## Which projection reaches the wall?

Take $k$ along the leading beam with unit energy at emission and $k\cdot l=-2$. Extend with null normals to round background sections. For either angular indices with the induced metric or orthonormal screen indices, denote a trace-free symmetric tensor by its coefficient of $\mathbb H_{ij}=(D_iD_jY)^{\rm TF}$, with $D_i$ the background spatial derivative. Write
$$
 w=R_{k i k j}^{\rm TF},\qquad
 z=R_{l i l j}^{\rm TF},\qquad
 y=R_{l i k j}^{\rm TF},\qquad
 R_{k l l i}=Q D_iY .
$$
These are first variations. In particular $z$ samples a different pair of null directions than the previously computed cubic emitter tide $w$. At reception use the wall geodesic frame $U$, outward normal $n$ from gap to receiver and proper time $\tau$ since first light. With $\chi$ the background frequency ratio there,
$$
 W_+=R_{(U+n)i(U+n)j}^{\rm TF}=w/\chi^2,\qquad
 W_-=R_{(U-n)i(U-n)j}^{\rm TF}=\chi^2 z .
$$
A first-order screen tilt in these projections inserts an odd number of angular indices in spherical curvature. A boost perturbation rescales a vanishing background trace-free part. Thus the background boosts suffice. The vector $Q D_iY$ needs a specified frame.

## Across the outgoing front

Use the [common regular chart](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md) at launch, with $u$ the outgoing time label there. Its difference from the emission label is $O(u^2)$. Let $x$ be the affine coordinate along the front, $R=e+b_*x$, $b_*=A-2e\Sigma_0$, $p=b_*/R$ and $p_0=b_*/e$. Set $F=F_1(0)$. At $u=0^+$ the only anisotropic change of the curvature components relative to the spherical solution is
$$
 \delta R_{l i l j}=8\rho_1 Y\,\delta_{ij},\qquad
 \rho_1=\Sigma_0 F(e/R)^3.
$$
Indeed a tangential antisymmetric pair has common curvature, and the possible trace-free jump of $R_{l i l j}$ obeys a homogeneous transport equation with zero value at emission by the [front calculation](../HDBLAST_UNEVEN_LAUNCH_20261219/curvature.md). This uses the unperturbed cut and zero initial core curvature. The trace is fixed by $\mathrm{Ric}_{ll}=24\rho$. Here and below, $\rho$ is measured using the source normalization on the front.

Choose $k,l$ as null normals to the sections of the regular chart, with the background normalization of the [gap transport equations](../HDBLAST_UNEVEN_LAUNCH_20261219/gap.md). This frame differs from the physical dust direction by at most an angular tilt of order $u^2$ and a radial boost of order $u$, because the original affine label is $u+O(u^2)$. The perturbation of the metric in the common chart starts at $O(u^2)$. The second $u$ derivative of its angular block at the front is isotropic in the screen, since the trace-free curvature jump vanishes and all derivatives with a tangential slot already agree there. Both null second forms therefore have trace-free parts $O(u^2)$. Their traces can vary earlier. The section Gauss equation now gives $y=O(u^2)$, using $\mathrm{Ric}_{ij}^{\rm TF}=0$ to first order. Also $w=O(u^2)$ since the radial derivatives differentiating the angular metric along the front preserve the two powers of $u$. Equivalently the [incoming transport law](../HDBLAST_UNEVEN_LAUNCH_20261219/gap.md) gives zero first transverse derivative of $w$ at this front.

The contracted Bianchi identity at the front reads
$$
 -\tfrac12(\nabla_l R)_{k l l i}
 +\sum_a(\nabla_a R)_{a l l i}
 =(\nabla_l \mathrm{Ric})_{li}-(\nabla_i\mathrm{Ric})_{ll}.
$$
The angular sum varies by $-8\rho_1 D_iY$. The first term on the right has zero variation because the dust tilt has no linear term in $u$. The last term contributes $-24\rho_1 D_iY$. All frame terms here use the common spherical connection at the front. Thus $lQ=32\rho_1$ there, or
$$
 Q=16\rho_1 u+O(u^2)
$$
since $l u=2$ and $Q$ vanishes along the front.

For the opposite null tide use the symmetric trace-free projection of cyclic Bianchi,
$$
 (\nabla_k R)_{l i l j}
 =\sum_a(\nabla_aR)_{l i a j}
 -\tfrac12(\nabla_i R)_{k l l j}
 -(\nabla_l\mathrm{Ric})_{ij}
 +(\nabla_i\mathrm{Ric})_{lj}.
$$
The Ricci terms in this projection are $O(u^2)$ because of the tilt and shear orders above. Through order $u$, the left side gives $kz-2pz$ from differentiating the orthonormal harmonic. The two Riemann terms before multiplication by their prefactors give
$$
 -Q/4-pz+O(u^2),\qquad Q+pz+O(u^2).
$$
For the angular divergence use $R_{l j h i}=(Q/4)(D_hY\,\delta_{ij}-D_iY\,\delta_{hj})+O(u^2)$ by $\mathrm{Ric}_{li}=O(u^2)$ in this scalar sector. The connection terms in the sum from the third and fourth slots give $-3pz/2+pz/2$. In the second expression differentiating the $k$ slot gives $+pz$. Terms involving $y$ or a trace-free second form enter only at the next order. This yields
$$
 \partial_x z-\tfrac p2 z=-12\Sigma_0 F(e/R)^3 u+O(u^2).
$$
The source term in $z$ itself at $x=0$ is $O(u^2)$ by the two [emitter null jumps](../HDBLAST_TIDAL_BENDING_20261219/extension.md) and quiet-core orders. A change of the coordinate position of the source in the regular chart has no first-order effect on this projection. Multiplying by $(e/R)^{1/2}$ and integrating gives
$$
 z=-\frac{24\Sigma_0 F}{5p_0}
 \sqrt{R/e}\,\big[1-(e/R)^{5/2}\big]u+O(u^2).
$$

## The first reply

At the receiver, with identical copies and the immediate perfect radiation law, write $\gamma$ for the induced metric, $\mathscr R$ for deposited radiation and $W$ for its unit velocity. The normal points from the gap toward the wall. The Israel condition gives
$$
 K=(B+\mathscr R)\gamma+4\mathscr R W\otimes W .
$$
Let $Z$ be the shear of induced Gaussian geodesics $U$ and write $W_i=V D_iY$ in this frame. The spatial trace-free part of $K$ vanishes to first order. With $s_0=2\Sigma_0 j_0(e/a_1)^3\chi^2$, $s_1=2\Sigma_0 F(e/a_1)^3\chi^2$ the [deposition and momentum laws](../HDBLAST_UNEVEN_LAUNCH_20261219/first_light.md) give $\mathscr R=(s_0+s_1Y)\tau+O(\tau^2)$ and $V=-s_1\tau/(8s_0)+O(\tau^2)$. Codazzi therefore requires
$$
 W_+-W_-=4 R_{n i U j}^{\rm TF}
 =-16\mathscr R_{\rm bg}(Z+V).
$$
Indeed $R_{n i U j}=\nabla_j K_{iU}-\nabla_U K_{ij}$ on the wall. The derivative of the velocity in the geodesic frame contributes both $V$ and $Z$.

To pass the value and slope of $W_-$ to the wall, consider the first **returning** characteristic. Its generator is proportional to $l$. All curvature components with a tangent antisymmetric pair agree there, in particular $R_{l i l j}$. At its tip the remaining possible trace-free jump in $R_{k i k j}$ is zero by the wall Codazzi identity, since $\mathscr R=0$ and the pre-reply values of both projections vanish. The trace agrees by the unchanged incident dust limit. Hence the entire active curvature agrees at the tip. The identity
$$
 (\nabla_k R)_{l i l j}=(\nabla_l R)_{k i l j}+(\nabla_i R)_{l k l j}
$$
uses only tangential derivatives of common components on the right. Frame corrections agree at the tip by the common connection and curvature there. Thus both directional derivatives of $z$ in the radial plane agree at that event. The slope of $W_-$ is inherited from the pre-reply side. Also $y=O(\tau^2)$ on the wall, since its tangential derivative is common and its $k$ derivative vanishes at the tip by [the radial curvature equation](../HDBLAST_UNEVEN_LAUNCH_20261219/gap.md).

Now $u=\chi\tau+O(\tau^2)$. Evaluating the transported result at $R=a_1$ gives
$$
 \boxed{\quad W_\pm=\mathcal A\tau+O(\tau^2),\qquad
 \mathcal A=-\frac{24\Sigma_0 F\chi^3}{5p_0}
 \sqrt{a_1/e}\,\big[1-(e/a_1)^{5/2}\big].\quad}
$$
For the benchmark $\mathcal A/F=-0.02734937055\ldots$. Since the pre-reply gradient of $w$ vanishes, a nonzero $\mathcal A$ forces a change in a first derivative of curvature across the returning characteristic. A metric required to be $C^3$ through that return would exclude this preparation. A finite derivative jump does not imply an impulsive curvature layer.

## An intrinsic wall test

The spatial trace-free part of the induced timelike tidal tensor is
$$
 R^{(4)\rm TF}_{U i U j}=(W_++W_-+2y)/4=\mathcal A\tau/2+O(\tau^2),
$$
by Gauss and the isotropic spatial extrinsic curvature. The trace-free spatial contraction $\sum_j R^{(4)}_{j i j h}$ has coefficient $y$ by the bulk angular Ricci equation. The electric part of the induced four-dimensional Weyl tensor therefore has coefficient
$$
 C^{(4)\rm TF}_{U i U j}=(W_++W_-+6y)/8=\mathcal A\tau/4+O(\tau^2).
$$
Geodesic deviation with zero initial shear gives $Z=-\mathcal A\tau^2/4+O(\tau^3)$. Substitution back into Codazzi fixes a difference independent of this leading shear,
$$
 \boxed{ W_+-W_-=2s_1\tau^2+O(\tau^3). }
$$
All numbers here refer to harmonic amplitudes in model units. The angular Hessians carry the mode dependence. Immediate isotropization is an assumption and these local tides are not a sky observable or a prediction of a particular generation mechanism.

## Check directly in the earlier affine metric

As an independent procedure to evaluate $z$, take the affine chart in the [metric equations](../HDBLAST_UNEVEN_LAUNCH_20261219/metric.md) and denote its angular shift by $w_{\rm shift}$. The background transverse vector is $l=2\partial_u-H\partial_x$. Its nonaffinity is $-H_x$. The mixed radial-angular curvature has trace-free coefficient, for radial indices $a,b$,
$$
 -R^2\nabla_a\nabla_b h-2R(\partial_{(a}R)\partial_{b)}h
 +\nabla_{(a}\omega_{b)}+\tfrac12 m\,(du)_a(du)_b,
 \qquad \omega=w_{\rm shift}\,du .
$$
Here the derivative uses the background two-dimensional radial metric. These terms follow respectively from the Hessian perturbation of the angular metric, its radius factor, the angular shift and the angular Hessian of the time component. Terms proportional to the physical spatial metric drop out. Contracting with $l^a l^b$ gives
$$
 z=-(l+H_x)\left(R^2 l h-2w_{\rm shift}\right)+2m .
$$
[The metric check](reflection.py) differentiates this expression at the front at fixed return label, where $l=2\partial_u|_v$. On the front $z=0$ at every radius, so this evaluates the same initial derivative as differentiation at fixed affine position. The program uses the earlier study's original triangle through radius $2.32957\ldots$ on the outgoing front. The remaining interval to radius $2.46675\ldots$ uses the analytic transport formula. The differentiation test involves three numerical derivatives and can lose accuracy as the grid is refined.

## Following the discontinuity back toward the source

Use the original **source affine chart** of the gap. For a field $f$ write $[f]$ for the value on the receiver side of the first returning ray minus its value on the source side, both one-sided limits at that ray. The normalization of $k=\partial_x$ matters when comparing derivatives. Set
$$
 \mathcal D=\partial_u-\tfrac12 H\partial_x,\qquad
 l=2\mathcal D,\qquad b_l=2\mathcal D\log R,\qquad
 \eta=H_x .
$$
All directions in first-order transport operators use the spherical background. Assume the angular and radial fields have smooth one-sided traces, and that no independent discontinuity is injected on this characteristic.

In the [gap equations](../HDBLAST_UNEVEN_LAUNCH_20261219/gap.md) the variables $\sigma,v,y$ representing beam shear, vector curvature and mixed curvature are continuous along the ray. They are supplied by radial integrals across it. The equation
$$
 \mathcal D w=(\eta+b_l/4)w-\tfrac34 p y-\tfrac38 v+3\mathcal M\sigma,
 \qquad p=\frac{\partial_x R}{R},\qquad \mathcal M=\frac{\mu}{R^4}
$$
then propagates $[w]=0$ from the tip. The radial equations for $\sigma,v,y$ now give $[k\sigma]=[kv]=[ky]=0$. Commuting $\mathcal D$ past $k$ yields a closed law
$$
 \mathcal D[k w]=\left(\tfrac32 H_x+\tfrac14 b_l\right)[k w].
$$
At first reception the wall tangent is $U=\chi\mathcal D+k/(2\chi)$ on the background. The pre-reply gradient vanishes there and $w=\chi^2 W_+$. Therefore $[k w]{}(0)=2\chi^3\mathcal A$. With $\mathcal J$ any positive radial separation factor satisfying $\mathcal D\log\mathcal J=-H_x/2$ along the returning ray, the solution is
$$
 \boxed{[k w]{}(u)=2\chi^3\mathcal A
 \left(\frac{\mathcal J(0)}{\mathcal J(u)}\right)^3
 \sqrt{\frac{R(u)}{a_1}}.}
$$
Indeed $\mathcal J$ can be the derivative of the affine position with respect to a smooth initial label of the inward rays. Its evolution follows by differentiating $dx/du=-H/2$. The jump remains nonzero on a regular segment if $F\ne0$.

[The numerical check](reflection.py) integrates the background ray and this derivative transfer. For $F=1$ the normalized jump starts at $-0.00178444056$ and reaches $-0.03530890558$ at the emission label $0.43696943499$ associated with reception at radius 6. **Conditional extension.** If the same regular evolution persists up to the first [possible return](../HDBLAST_CAUSAL_REPLY_20261218/README.md), then at source proper time $u_{\rm ret}=0.50490940702548\ldots$ the ray reaches $R=e$ and the limiting jump is $-0.05177478291$. Projecting the two incident gradients onto the unperturbed source tangent $\partial_u=\mathcal D+k/2$ gives the difference $-0.02588739145$. This is a local condition on the incident field at the encounter. The response of the emitter after that event is a separate junction problem. Growth in this derivative projection is not an energy amplification factor.
