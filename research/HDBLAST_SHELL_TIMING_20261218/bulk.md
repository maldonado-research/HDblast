# What reaches a moving wall?

**Five-dimensional spherical bulk · [Exact arithmetic checks](bulk.py)**

An outgoing radial null stream can reach a wall with positive pressure while carrying zero deficit between energy and outward momentum. A reflected stream can carry that deficit back into the interior. A spherical scalar wave can generate it in the bulk even when its initial stress agrees exactly with that of the outgoing particles. These statements concern a single retained interior. They do not prescribe how the wall responds.

## Energy and radial momentum on a finite region

Write $g=h_{ab}dx^a dx^b+r^2d\Omega_3^2$ with $r>0$, $h$ of signature $(-,+)$ and connection $D$. Use spherical stress with transverse pressure $p_\perp$ in each angular direction. Assume local conservation in the bulk, sufficient regularity for integration, and no uncounted sources. All integrals are per unit solid angle.

Take a future unit normal $u$ to spacelike slices of the orbit space and their outward unit tangent $s$. Use the definitions
$$
 \rho=T_{uu},\quad j=-T_{us},\quad P=T_{ss},\qquad
 Y=u(r),\quad X=s(r),\quad D_a u=\omega_a s,\quad D_a s=\omega_a u .
$$
The energy and radial momentum currents are
$$
 {\cal E}^a=-T^a{}_b u^b=\rho u^a+j s^a,\qquad
 {\cal P}^a=T^a{}_b s^b=j u^a+P s^a .
$$
The angular volume factor and the radial Christoffel symbols give
$D_a(r^3T^{ab})=3r^2p_\perp D^br$. Contracting with the frame and differentiating it gives
$$
 \begin{aligned}
 D_a(r^3{\cal E}^a)&=-r^3\omega_a{\cal P}^a-3r^2p_\perp Y,\\
 D_a(r^3{\cal P}^a)&=-r^3\omega_a{\cal E}^a+3r^2p_\perp X .
 \end{aligned}
 \tag{1}
$$
In flat space with static observers $X=1$, $Y=0$, $\omega=0$, recovering the radial pressure term $3p_\perp/r$ per volume.

For either current $L$, its slice charge is $\int r^3(-u\cdot L)\,d\ell$, with proper radial length $d\ell$. Its final minus initial value equals the integral of $D_a(r^3 L^a)$ over the orbit region with proper area measure, **minus** the outgoing boundary flux $\int a^3 n\cdot L\,d\tau$. Here $r=a(\tau)$ on the timelike wall, $U$ is its unit tangent and $n$ points from the retained interior toward the wall. Include the corresponding term on any inner edge with the outward normal of the region.

For rapidity $\chi$, let $v=\tanh\chi$, $\Gamma=\cosh\chi$, $U=\Gamma(u+vs)$, $n=\Gamma(s+vu)$. Put $J=-T_{Un}$ and $P_n=T_{nn}$. Direct contraction gives
$$
 \begin{aligned}
 n\cdot{\cal E}&=\Gamma(j-v\rho)=\Gamma(J+vP_n),\\
 n\cdot{\cal P}&=\Gamma(P-vj)=\Gamma(P_n+vJ).
 \end{aligned}
 \tag{2}
$$
The speed here is relative to the slice observers. Even at $J=0$ there can be pressure work in their energy balance.

## A propagation obstruction

Put $k=u+s$ and $C^a={\cal E}^a-{\cal P}^a=-T^a{}_b k^b$. Its charge is the outward deficit $\mathcal D=\int r^3(\rho-j)d\ell$. Equations (1) and (2) imply
$$
 D_a(r^3 C^a)=r^3\omega_a C^a-3r^2p_\perp k(r),\qquad
 n\cdot C=e^{-\chi}(J-P_n).
 \tag{3}
$$
The dominant energy condition makes $C$ future causal or zero, so $|j-P|\le\rho-j$. If $p_\perp k(r)\ge0$ and no deficit enters through any boundary, then on a regular slab with lapse $N$,
$$
 \mathcal D(t)\le\mathcal D(t_0)
 \exp\left[\int_{t_0}^t
  \sup_{\Sigma_\xi}N\big(|\omega(u)|+|\omega(s)|\big)\,d\xi\right].
$$
Indeed the proper orbit volume is $N\,dt\,d\ell$ and the connection term in (3) is bounded by the indicated coefficient times the deficit density. Assume the coefficient is integrable. For nonnegative kinetic distributions the result extends to either sign of $k(r)$ by adding $2|k(r)|/r$ inside the parentheses. Each stream has $|v_\perp|^2\le1-v_r^2\le2(1-v_r)$, hence $0\le3p_\perp\le2(\rho-j)$.

Under these hypotheses zero initial deficit stays zero. For particles this forces every occupied velocity to be exactly radial, outward and lightlike. More generally $\rho=j$ saturates the dominant energy condition, forcing $T^{\mu\nu}=\rho k^\mu k^\nu$. To see this, the flux images of $u$ plus and minus any unit spatial vector are future causal and sum to the null vector $2\rho k$. They must lie on that null ray. Symmetry fixes the tensor. The zero-deficit statement is independent of the choice of smooth radial frame since $k$ only rescales under boosts.

The boundary hypothesis matters. In the wall frame an arriving radial beam of intensity $I$ and a returning one of intensity $R$ give $J=I-R$, $P_n=I+R$. Thus the wall contributes **$+2a^3e^{-\chi}R$ per proper time** to the bulk deficit. Perfect reflection has zero net wall-frame energy current but a positive deficit input. Pure arrival has zero deficit flux even when it transfers energy. An existing wall can therefore absorb energy without violating this bulk obstruction. If an emitter supplies a bulk source $\nabla_\mu T^{\mu b}=Q^b$, add $-r^3 Q^b k_b$ to the divergence in (3) and include this term in the deficit budget.

## Gravitational mass and radial traction

Now impose $G_{\mu\nu}-6g_{\mu\nu}=6T_{\mu\nu}$ in the smooth bulk, with AdS length one and $\kappa_5^2=6$. The cosmological term is on the geometric side. Define
$$
 F=(Dr)^2=X^2-Y^2,\qquad m=r^2(1+r^2-F).
$$
The radial Einstein tensor is
$G_{ab}=-(3/r)D_aD_b r+[3D^2r/r-3(1-F)/r^2]h_{ab}$.
Taking its two-dimensional trace and substituting back gives
$$
 D_aD_b r=(r+m/r^3)h_{ab}
 -2r[T_{ab}-(P-\rho)h_{ab}].
 \tag{4}
$$
Differentiating $m$ now gives
$$
 u(m)=-4r^3(Xj+YP),\qquad s(m)=4r^3(X\rho+Yj).
$$
The vector $[s(m)u-u(m)s]/4$ thus equals $r^3$ times the Kodama energy current $\mathcal K=-T(Xu-Ys)=X{\cal E}+Y{\cal P}$, where $T$ acts with one index raised. Thus $D_a(r^3\mathcal K^a)=0$. For the radial multiplier $\mathcal R=T(Dr)=Y{\cal E}+X{\cal P}$, contraction of (4) with $T^{ab}$ gives
$$
 D_a(r^3\mathcal R^a)=
 r^3[(r+m/r^3)(P-\rho)-4r(\rho P-j^2)]+3r^2p_\perp F .
$$
The difference is $\mathcal K-\mathcal R=(X-Y)C$. It need not have a positive charge when $X-Y$ changes sign. Equation (3) needs no division by $F$.

At the wall write $U(r)=\dot a$, $n(r)=ab$. Then
$$
 \dot m=-4a^3 n\cdot\mathcal K=-4a^4[bJ+(\dot a/a)P_n],\qquad
 n\cdot\mathcal R=\dot a\,J+abP_n .
$$
This mass derivative already includes work. It is a one-sided geometric balance. Adding a second work term or equating $-\dot m$ with local deposited heat would give a different energy accounting.

## Can the ray or scalar remain outgoing?

Let $l$ be the future tangent of an affinely parametrized outgoing radial null geodesic. By (4),
$$
 \frac{d^2r}{d\lambda^2}=-2r\,T_{ll}\le0
$$
under null energy. An expanding wall with $ab>0$ needs $l(r)=\omega_{\rm w}(\dot a+ab)>0$ at arrival, where $\omega_{\rm w}=-U\cdot l$. A ray with initial $l(r)\le0$ cannot reach such an event while remaining on this regular outgoing branch. More generally, a necessary arrival relation is
$$
 \omega_{\rm w}(\dot a+ab)=l(r)_{\rm emit}
 -2\int_{\rm emit}^{\rm wall} rT_{ll}\,d\lambda .
$$
Collinear null dust has $T_{ll}=0$. Positive final slope alone does not ensure intersection with a receding wall.

For a radial minimally coupled free massless scalar put $f=u(\phi)$, $w=s(\phi)$. Then
$$
 \rho=P=(f^2+w^2)/2,\quad j=-fw,\quad p_\perp=(f^2-w^2)/2 .
$$
The wave equation $D_a(r^3D^a\phi)=0$ and commutator $[u,s]=\omega(u)u-\omega(s)s$ give
$$
 (u-s)(f+w)=[\omega(u)-\omega(s)](f+w)
   +\frac3r(Xw-Yf).
$$
On an initially outgoing slice $f=-w$, also $s(f+w)=0$. Along the slice normals after proper time $\Delta$,
$$
 u(p_\perp)\big|_0=-3\frac{k(r)}r w^2\Big|_0,\qquad
 \rho-j=\tfrac12(f+w)^2
 =\frac92\left(\frac{k(r)w}{r}\right)_0^2\Delta^2+o(\Delta^2).
$$
Thus the scalar immediately evades the pressure sign in (3) wherever $k(r)w\ne0$. This effect requires no heating.

In fact a nonzero scalar gradient cannot be exactly outgoing on an open patch of the Einstein–scalar system with no other matter. The wave equation would force $k(r)=0$ there. Then $F=0$, $D_a k=\omega_a k$, and $D_a[k(r)]=0$. But (4) and $T_{ab}k^b=0$ give $D_a[k(r)]=(2r+1/r)k_a$, a contradiction. This leaves open matching on a single marginal sphere and approximations at short wavelengths.

## Reproduction

Run `python3 -I -B bulk.py`. The standard-library check uses four rational metrics $h=(-dt^2+dx^2)/(1+c\,t+d\,x)^2$ with quadratic $r$. It forms $r^3(G-6g)/6$ from the warped curvature and differentiates the weighted currents by a centered stencil exact through degree eight. It tests (1)–(4), the mass gradient, moving fluxes and scalar initial derivatives. The manufactured metrics need not obey the energy conditions. They test local identities. A coupled evolution of the interior and wall requires additional data.
