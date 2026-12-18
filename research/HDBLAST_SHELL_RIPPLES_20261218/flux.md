# How a bent emitter perturbs its outgoing radiation

[Local gravitational matching](local.md) · [Surface emission law](../HDBLAST_EMITTER_RESPONSE_20261218/layer.md)

Tilting a radiating surface tilts the rays it emits. Their convergence introduces a term of order $k^2\xi$ in the **transport equation** for a displacement of amplitude $\xi$ and tangential wave number $k$. On the growing branch considered here, transport gives an intensity perturbation of order $k\xi$ in the exterior. The pressure measured by the moving surface has a further cancellation. For the specified local emission law its perturbation is of order $\xi$.

These are estimates for a frozen local problem. They test the derivative orders in the normal equation for the emitter. They do not establish a mode of the full radiating spacetime.

## Frame and physical assumptions

Freeze a smooth event on the emitting layer at rest at radius $e=9/5$. Its surface density $\Sigma>0$ evolves as it loses energy. Use a local orthonormal frame with signature $(-,+,+,+,+)$, tangential coordinates $(t,y^1,y^2,y^3)$ and outward unit normal along $x$. The radiating side is $x>0$. Write the perturbed surface as a graph $x=\xi\exp(st+iky^1)$ and suppress this common exponential. Use

$$
 d_a=(s,ik,0,0),\qquad k_A=(k,0,0),\qquad
 \Re s\ge c k,\qquad |s|\le Ck,\qquad
 Q=\sqrt{s^2+k^2},\qquad \Re Q>0 ,
$$

where $0<c<C$ are fixed and $k>0$. Then $\Re Q$ is bounded below by a positive multiple of $k$. Here indices $A,B$ run over the three tangent spatial directions and Greek indices cover the bulk. Use the [regular harmonic gauge](local.md) for the metric perturbation $h_{\mu\nu}$. With the same graph coordinates on both sides, the induced metric perturbation is

$$
 \gamma_{ab}=h^\pm_{ab}(0)+2K^\pm_{ab}\xi .
$$

Here $K_{ab}$ uses the normal toward increasing $x$ on both sides. All metric components in the radiation equations below are taken on the exterior side. For the boundary data let $H_{\mu\nu}=h_{\mu\nu}(0^+)+\xi\partial_x g^{(0)}_{\mu\nu}(0^+)$, where $g^{(0)}$ is the background metric in the adapted chart. Then $H_{ab}=\gamma_{ab}$. The normal components of $H$ also include the shift in evaluation point.

Assume that outgoing null dust leaves each surface element along $U+n$, where $U$ is its unit fluid velocity and $n$ the outward unit normal to the moving layer. This is one ray direction per element, with no incident stream. In the bulk the rays follow null geodesics and the dust stress is conserved. This prescription extends the radial law to a bent surface. Keeping all rays radial in the original spherical coordinates would give different boundary data.

## What the surface feels

At emission the radiation stress is $T^{\mu\nu}=J(U+n)^\mu(U+n)^\nu$ with local luminosity per unit proper area $J$. The identities $U\cdot n=0$ and $n\cdot n=1$ give

$$
 T_{nn}=J,\qquad T_{na}=JU_a .
$$

The core carries no radiation. Thus the moving surface sees $\delta[T_{nn}]=\delta J$ and no tangential force in its rest frame. In particular, a change of normal speed alone at fixed $J$ gives zero change in this pressure. The coordinate intensity below contains a boost term $2Js\xi$. Varying the two normal projections cancels it.

Take a perfect surface fluid with $p=\Sigma$ and write $w=\Sigma+p$. Let $\theta$ be the intrinsic divergence of $U$ and a dot the material proper time derivative. The surface energy and momentum equations are

$$
 \dot\Sigma+w\theta=-J,\qquad
 w\dot U_a+(\delta_a{}^b+U_aU^b)\nabla_b p=0 ,
$$

with intrinsic covariant derivatives. Extend the [marker model](../HDBLAST_EMITTER_RESPONSE_20261218/layer.md) by advecting a conserved marker density $N$ normalized to one on the stationary trajectory. In spherical motion $N=(e/r)^3$. For finitely many fixed rates $u_j=1/T_j>0$ and gains $h_j$, take

$$
 \dot N=-N\theta,\qquad
 \dot z_j=\frac{u_j}{2}\big[N(1-z_j)-z_j\big],\qquad
 J=\Sigma\left[g-8\Sigma+\sum_j h_j(z_j-\tfrac12)\right],
 \qquad g=\frac{3+2e^2}{e\sqrt{1+e^2}} .
$$

The markers carry no independent stress in this model. At the event of interest $\theta=0$, $N=1$, $z_j=1/2$, and $\dot\Sigma=-J$. Write $v^A=\delta U^A$ for the intrinsic coordinate velocity, with spatial indices lowered by the background Euclidean metric. Linearization gives

$$
 \delta\theta=ik_A v^A+\frac{s}{2}\sum_A\gamma_{AA},\qquad
 s\delta N=-\delta\theta,\qquad
 \delta z_j=\frac{u_j}{4(s+u_j)}\delta N ,
$$

$$
 \delta J=(g-16\Sigma)\delta\Sigma+\Sigma\sum_j h_j\delta z_j .
$$

In intrinsic inertial coordinates at the event the fluid equations become

$$
 s\delta\Sigma+w\delta\theta=-\delta J-\frac12\dot\Sigma\,\gamma_{tt},
$$

$$
 w\left(sv_A+s\gamma_{tA}-\frac{ik_A}{2}\gamma_{tt}\right)
 +ik_A\delta\Sigma+\dot p\,(v_A+\gamma_{tA})=0 .
$$

The terms containing $\dot\Sigma$ and $\dot p$ retain the background discharge. The longitudinal principal matrix on $(\delta\Sigma/w,v^1)$ has diagonal $s$ and off-diagonal $ik$. Its determinant is $Q^2$. Each transverse component has symbol $s$. The inverse is uniformly $O(1/k)$ in the stated sector. The marker equation bounds $|\delta N|$ by a constant times $|v|+|\gamma|$. Consequently the terms with no large derivative can be absorbed for sufficiently large $k$, giving

$$
 |\delta\Sigma|+|v|+|\delta N|+|\delta J|=O(|\gamma|),
 \qquad |\delta z_j|=O(|\gamma|/k).
$$

For example, the leading tangential metric of the [local solution](local.md) is odd across the layer. Then $\gamma_{ab}=2\langle K_{ab}\rangle\xi$ to leading order, with angle brackets denoting the mean of the two sides. Put $\alpha=\langle K_{tt}\rangle$ and $\chi=\langle K_{11}\rangle=\langle K_{22}\rangle=\langle K_{33}\rangle$. The leading velocity is

$$
 v_A=\frac{ik_A s}{s^2+k^2}(\alpha+3\chi)\xi .
$$

The background normal equation gives $\Sigma(\alpha+3\chi)=J$. Thus even purely normal emission can accompany nonzero intrinsic coordinate velocity in the perturbed geometry.

## Boundary data for the outgoing rays

Use the coordinate normalization $q^t=1$ for the null tangent and write $T^{\mu\nu}=I q^\mu q^\nu$. At the emission event $q=(U+n)/(U+n)^t$ and $I=J[(U+n)^t]^2$. To first order on the graph,

$$
 (U+n)^t=1+s\xi+\tfrac12\gamma_{tt}+H_{tx},\qquad
 (U+n)^A=v^A-ik_A\xi-H_{Ax},\qquad
 (U+n)^x=1+s\xi-\tfrac12 H_{xx}.
$$

Indeed the normal covector is proportional to $dx-d_a\xi\,dy^a$ with $y^0=t$. The factor restoring its unit length is $1+H_{xx}/2$. Let $\ell=\partial_t+\partial_x$ be the background ray at the origin, $b_A=\delta q^A$ in the Euclidean spatial frame and $I_0$ the unperturbed coordinate intensity. The Eulerian data at $x=0^+$ are

$$
 b_A(0)=v_A-ik_A\xi-H_{Ax}-\xi\partial_x q_0^A,\qquad
 \delta I(0)=\delta J+2J(s\xi+\tfrac12\gamma_{tt}+H_{tx})-\xi\partial_x I_0 .
$$

The background derivatives shift the data back to the original coordinate surface. In coordinates following the radial directions $\partial_x q_0^A=0$. The null condition at fixed coordinates gives $\delta q^x=-h_{\ell\ell}/2$.

## Propagation and focusing

Set $D=\partial_x+s$, $h_{A\ell}=h_{A\mu}\ell^\mu$, and $\operatorname{tr}h=\eta^{\mu\nu}h_{\mu\nu}$ in the frozen flat frame. The normalization $q^t=1$ gives a nonaffine geodesic equation $\nabla_q q=\Gamma^t_{qq}q$. Stress conservation then gives $\nabla_\mu(Iq^\mu)=-I\Gamma^t_{qq}$. Keeping the frozen derivative terms yields

$$
 D b_A=-D h_{A\ell}+\tfrac12 ik_Ah_{\ell\ell},
 \qquad \delta\Gamma^t_{\ell\ell}=-D h_{t\ell}+\tfrac12 s h_{\ell\ell},
$$

$$
 D\delta I=-J\left(
 ik_A b_A-\tfrac12\partial_x h_{\ell\ell}
 +\tfrac12 D\operatorname{tr}h+\delta\Gamma^t_{\ell\ell}
 \right).
$$

For $Df=f_1$ the outgoing solution is

$$
 f(x)=e^{-sx}f(0)+\int_0^x e^{-s(x-r)}f_1(r)\,dr .
$$

In the flat transport calculation with metric terms and background gradients set to zero this gives

$$
 b_A=e^{-sx}(v_A-ik_A\xi),\qquad
 \delta I=e^{-sx}\left[\delta J+2Js\xi-Jx(ik_Av^A+k^2\xi)\right].
$$

The focusing term in $D\delta I$ is proportional to $Jk^2\xi$. Its integrated contribution has the factor $xe^{-sx}$, whose maximum modulus on $x\ge0$ is $1/(\mathrm e\,\Re s)$. This removes one power of $k$.

To include the metric, let $\mathcal H=\|h\|_\infty+k^{-1}\|\partial_x h\|_\infty$ with derivatives taken separately on each open side. The transport integral has norm at most $1/\Re s$. The metric forcing is $O(k\mathcal H)$, and $|\gamma|=O(\mathcal H+|\xi|)$. First the direction equation and then the intensity equation give

$$
 \|b\|_\infty+\|\delta I\|_\infty+\|\delta T_{\rm bulk}\|_\infty
 =O(k|\xi|+\mathcal H).
$$

Bounded terms from the connection and smooth background gradients enter the frozen transport equations without a large derivative. The same integral estimate absorbs them. Here $\delta T_{\rm bulk}$ denotes the ordinary exterior field. The displacement of its support adds the separate distribution $-\xi T_0(0^+)\delta(x)$.

## Consequence for the local metric

The reduced wave kernel $-e^{-Q|x|}/(2Q)$ maps bounded bulk forcing to the norm $\mathcal H$ with a factor $O(k^{-2})$. Its first derivative has integral norm $O(k^{-1})$. A surface delta source maps to $\mathcal H$ with a factor $O(k^{-1})$. Thus the dust, including the shift of its support, contributes

$$
 O(|\xi|/k+\mathcal H/k^2)
$$

to the metric norm. The [bent surface sources](local.md) give $O(|\xi|)$, and the additional intrinsic stress perturbation multiplying a surface delta gives $O((|\xi|+\mathcal H)/k)$. Absorbing the small multiples of $\mathcal H$ closes the frozen estimate $\mathcal H=O(|\xi|)$. In this gauge first metric derivatives have size at most $O(k|\xi|)$. The moving normal pressure changes by $O(|\xi|)$. The common displacement Hessian in the normal equation has individual terms of size $O(k^2|\xi|)$.

The estimate assumes a smooth emitting event away from a switch front, a resolved gap to other interfaces, and no independent incoming radiation or homogeneous gravitational forcing. The scale separation uses $\Re s\ge ck$. It can fail for nearly oscillatory disturbances. A response to extrinsic curvature or to the expansion of the outgoing rays could put two derivatives directly into $J$. Crossing rays would also require a different matter description. Linearization precedes the short wavelength limit. These local estimates leave global boundary conditions and propagation of the full gravitational constraints open.
