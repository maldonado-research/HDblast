# A receiver calculation using curvature on the light rays

[Receiver geometry](wall.md) · [Emitter curvature transport](../HDBLAST_UNEVEN_LAUNCH_20261219/gap.md) · [Independent program](weyl.py)

The intrinsic electric Weyl tensor measures the part of the spacetime tide that is trace free after the Ricci terms are removed. The unperturbed wall is conformally flat. Its electric Weyl perturbation is therefore unchanged by a first-order change of the observer or clock. This makes it a useful check when the shift between emission cuts and equal-proper-time cuts is large compared with the final signal.

Use the same two identical gaps, normally emitted null dust, perfect radiation receiver and fixed harmonic degree as in the metric calculation. Denote the spherical radius by $r$, $\lambda=L/r^2$, $\mathcal D=(L-3)/r^2$, $L=\ell(\ell+2)$. In an orthonormal screen write $H_{ij}=(D_iD_jY)^{\rm TF}$ using the radius-$r$ angular derivative. All trace-free coefficients below multiply $H_{ij}$, so a numerical coefficient alone is not an orthonormal component.

## Both null contractions at the wall

On a receiver cut let $U$ be the future normal within the wall, $n$ the outward spacelike normal of the wall, $J$ the background expansion per direction, $\mathscr R$ the radiation density and $M=4\mathscr R v_{\rm f}$ the momentum potential of [the wall calculation](wall.md). Use $S$ for the trace-free coefficient in $D_iU_j$. Choose the outgoing affine vector $k^\flat=-du$ and the other null vector $l$ perpendicular to the cut with $k\cdot l=-2$. On the receiver $k=\widehat\omega(U+n)$, $l=(U-n)/\widehat\omega$, where $\widehat\omega=\omega(1-\alpha Y)$ and $\omega=1/N$ is the background reciprocal lapse. Define
$$
 R_{kikj}^{\rm TF}=wH_{ij},\quad R_{lilj}^{\rm TF}=zH_{ij},\quad
 R_{likj}^{\rm TF}=yH_{ij},\qquad w_{\rm r}=w/\omega^2,\quad z_{\rm r}=\omega^2 z.
$$
These use the gap Riemann tensor. Its Ricci corrections to the null contractions are traces at this order. The letter $w$ here refers to curvature, distinct from the angular shift in the metric calculation.

Codazzi gives $R_{niUj}^{\rm TF}=-(M+4\mathscr R S)H_{ij}$. In fact the angular derivative of the mixed second form contributes $-M$, and the change of the moving frame in that derivative contributes $-4\mathscr R S$. The time derivative of the spatial form contributes no trace-free term. Expanding the two null contractions gives the returning condition
$$
 \boxed{w_{\rm r}=z_{\rm r}-4(M+4\mathscr R S).}                         \tag{1}
$$
This concerns gravitational curvature. Both incident matter streams are still fully absorbed.

The spatial angular Ricci tensor of the gap is isotropic, so the trace-free coefficient of $\sum_h R_{hihj}$ is $y$. The spatial part of the wall second form is isotropic as well. By Gauss the coefficients in $R^{(4)}_{UiUj}$ and $\sum_h R^{(4)}_{hihj}$ are thus $(w_{\rm r}+z_{\rm r}+2y)/4$ and $y$. In four dimensions $C^{(4)}_{UiUj}$ takes half their sum,
$$
 \boxed{C^{(4)}_{UiUj}=\mathcal E_4 H_{ij},\qquad
 \mathcal E_4=\frac{w_{\rm r}+z_{\rm r}+6y}{8}.}                     \tag{2}
$$
For the unit initial emissivity perturbation at $\ell=2$ with rate one, at radius 6 the three terms before division by eight are approximately $-0.005552,-0.004411,+0.020345$. The mixed curvature term changes the sign of the sum.

## Propagating the second contraction

On a fixed affine cut $(u,x)$ in the gap choose $l$ perpendicular to that cut. Use $B^k_{ij}=g(\nabla_i k,e_j)$ and $B^l$ for the two optical tensors. Write
$$
 B^k=(b+\delta b\,Y)I+\sigma H,\qquad
 B^l=(b_l+\delta b_l\,Y)I+\beta H,\qquad
 \nabla_i k=\zeta_i k+B^k_{ih}e_h,\quad \zeta_i=\zeta D_iY .
$$
Use $\psi$ for the conformal amplitude of the cut, so $\delta R^{(3)}=4\mathcal D\psi Y$. In the notation of the [earlier gap equations](../HDBLAST_UNEVEN_LAUNCH_20261219/gap.md), $b=B_e/r$, $b_l=-f/(B_e r)$, $B_e=\sqrt{f(u,e)}$ and $f=1+r^2-\mu(u)/r^2$. Define $v,\bar v$ by $R_{lkki}=vD_iY$ and $R_{klli}=\bar vD_iY$. The dust obeys $\mathrm{Ric}=-4g+6\rho\, k^\flat\otimes k^\flat$.

The earlier system for $\sigma,v,y,w$ still applies. The change of affine normalization at the source is first order and the background projections vanish. A first-order tilt of the screen around $k$ adds multiples of $k$ to its spatial vectors and angular components to $l$. This does not change $\sigma,v$ or the projected $w,y,z$ because the relevant background components have one or three angular slots or contain $R_{kikj}=0$. We need additional radial equations for $\bar v$ and $z$. They are
$$
 \begin{aligned}
 k\delta b&=-2b\delta b,                 &k\zeta&=-b\zeta-v/2,\\
 k\psi&=\delta b+\lambda\sigma/3,       &b\beta&=2(y+\psi)-b_l\sigma,\\
 k\delta b_l&=-4\mathcal D\psi/3-3(b\delta b_l+b_l\delta b)-2\lambda\zeta/3,\\
 \bar v&=-4(\delta b_l+\mathcal D\beta/3+b_l\zeta),\\
 kz&=b z/2-3 b_l y/2-3\bar v/4+6(\mu/r^4)\beta-12\rho\sigma .
 \end{aligned}                                                           \tag{3}
$$

Here is a derivation, including the dust term.

* Choose screen axes without rotation along $k$. Then $\nabla_k e_i=\zeta_i k$, $\nabla_k l=2\zeta^i e_i$. The optical trace gives the $\delta b$ equation since $\mathrm{Ric}_{kk}=0$. Commuting $\nabla_k,\nabla_i$ on $k$ gives $R_{lkki}=-2k(\zeta_i)-4b\zeta_i$, with $k(D_iY)=-bD_iY$. The spatial metric derivative yields the $\psi$ equation.
* Spatial Gauss gives $-\psi=y-(b\beta+b_l\sigma)/2$ from the trace-free Ricci tensor. Its trace gives $\delta\operatorname{tr}(R_{likj})=4\mathcal D\psi+6(b\delta b_l+b_l\delta b)$ using the angular Einstein equation. The trace of $k B^l_{ij}=-R_{likj}+2D_i\zeta_j-B^k_{ih}B^l_{hj}$ now gives the $\delta b_l$ equation. Spatial Codazzi on the two normals gives $v=-4(\delta b+\mathcal D\sigma/3-b\zeta)$ and the displayed $\bar v$ expression. The connection changes sign between the normals.
* Interchange $k,l$ in the angular Bianchi calculation for $lw$ in the earlier derivation. Now $\nabla^A R_{Ai l j}=(\nabla_l\mathrm{Ric})_{ij}-(\nabla_j\mathrm{Ric})_{il}=12\rho B^k_{ji}$. This term is subtracted in the equation for $(\nabla_k R)_{li l j}$. Also $R_{lilj}$ has background value $8\rho\,\delta_{ij}$. In the combination $\sum_h(\nabla_h R)_{hi l j}-(\nabla_i R)_{kl l j}/2$ its two trace-free contributions $+4\rho\sigma$ and $-4\rho\sigma$ cancel. Using $kH_{ij}=-2bH_{ij}$ gives the last row of (3).

The [emitter solution](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md) supplies $\Sigma,j,q,\theta,\kappa,b_K,K,Z$ and the [core curvature](../HDBLAST_UNEVEN_LAUNCH_20261219/core.md) supplies $E,M_c,P_c,w_-$. We use subscripts on $M_c,P_c$ to distinguish these from the wall quantities. The source lapse is $1-qY/2$, so the auxiliary data at $r=e$ are
$$
 \begin{aligned}
 \zeta_e&=q/2-b_K,&\psi_e&=(c\kappa-E/2)/\mathcal D_e,\\
 \delta b_e&=(\theta+\kappa)/3-2\Sigma q+B_e q/(2e),&
 \delta b_{l,e}&=(\theta-\kappa)/3+2\Sigma q+B_e q/(2e),\\
 z_e&=w_- -6(\partial_u M_c-dP_c)/\mathcal D_e+\Sigma(18K-24Z).
 \end{aligned}
$$
The last formula subtracts four times the core cross term and then applies the null curvature jump for the opposite direction. The two equal lapse contributions in the expansion data result from opposite rescalings of the two null vectors and opposite background expansions.

## From affine cuts to the moving receiver

Let $D$ now denote the receiver displacement along $k$ in [the metric notation](wall.md). On the displaced cut the $l$ normal gains $2D\nabla^iY\,e_i$. This adds $2D$ to $\beta$ and subtracts $bD$ from $\zeta$. The null shears in the cut frame obey $\sigma=\omega S$, $\beta+2D=S/\omega$ by the isotropic spatial junction. Its mixed component gives $\zeta-bD=-\alpha+M$. With $X=J+9/8+\mathscr R$ and wall radiation perturbation $\delta$, the resulting equations are
$$
 \begin{aligned}
 S&=\sigma/\omega,& D&=(S/\omega-\beta)/2,\qquad \alpha=M-\zeta+bD,\\
 P&=JS-y=\psi+bD,&
 \delta J&=XM-v/(4\omega)-\mathcal D S/3-\delta .
 \end{aligned}                                                        \tag{4}
$$
Here the $\delta J$ equation for the expansion follows by substituting the wall forms in the $v$ constraint. The equality between the two expressions for $P$ is spatial Gauss.

Use proper-time derivatives $\dot{}=\omega\,d/du$ along the background wall. The incident power per face is $\mathcal J=\Sigma j(e/r)^3\omega^2$. The perturbed fractional change of the ray area ratio between the two layers is
$$
 \Delta_A=3\left[\frac e{B_e}\delta b_e(1-e/r)+bD\right].
$$
This integrates $k\delta b=-2b\delta b$ and includes the displacement of the endpoint. Conservation along each ray and the lapse at each end give
$$
 \delta\mathcal J=\mathcal J\left[(F_1-8\Sigma q)/j-\Delta_A-2\alpha\right].
$$
At emission, the $q$ from the fractional change of surface density cancels the $-q$ from squaring the source lapse. Integrate the two fluid equations from $M=\delta=0$,
$$
 \dot M=-3JM-4\mathscr R\alpha-\delta,\qquad
 \dot\delta=\alpha\dot{\mathscr R}+2\delta\mathcal J
              -4J\delta-4\mathscr R\delta J+\lambda M/3.
$$
This form requires no division by the initially zero radiation density.

## Numerical comparison and unused checks

[The NumPy implementation](weyl.py) first solves the earlier two curvature triangles through the first incoming ray from the receiver. It then passes the fields on this ray into a new triangle between it and the moving wall. In the new triangle $s$ is the outgoing emission label at which that returning ray began at the receiver. The physical domain is $0\le s\le u\le u_6$. The radial integrals proceed from $s=0$ to $s=u$ at fixed $u$. Equation (1) supplies $w$ on the diagonal, propagated at fixed $s$ to larger $u$. The factor for the homogeneous $lw$ equation between $s$ and $u$ is
$$
 (B_e(u)/B_e(s))^2\, [r(u,s)/r(s,s)]^{1/2}
 [r_s(s,s)/r_s(u,s)]^2 .
$$
Indeed $r_u|_s=-f/(2B_e)$, so $\partial_u\log r_s=-f_r/(2B_e)$. The program uses Legendre–Gauss–Lobatto interpolation and a smooth extension to a square for the integration matrices. Only points in the physical triangles represent the gap.

For independent differential checks evaluate
$$
 \dot S=\alpha-(w_{\rm r}+y)/2-M-4\mathscr R S,\qquad
 \dot P=\delta J+J\alpha+\lambda S/3 .
$$
The first is the trace-free evolution of strain and the second is kinematic. With $\dot T=\alpha$, $T(0)=0$, set $P_{\rm geo}=P-JT$ and $S_{\rm geo}=S-T$. The intrinsic check of (2) is then
$$
 \mathcal E_4=(-\dot S_{\rm geo}-P_{\rm geo}+JS_{\rm geo})/2 .
$$
This computation uses the same material model as the metric method but evolves the gravitational response with curvature transport. Agreement tests internal consistency. It does not test the assumed radiation equation of state or provide error bounds uniform in angular degree.
