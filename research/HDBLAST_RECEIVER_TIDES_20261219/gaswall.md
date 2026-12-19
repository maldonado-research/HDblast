# How anisotropic stress changes the receiver

For identical incoming pulses, the induced electric Weyl tide distinguishes an isotropically injected massless gas from an instantaneously perfect radiation fluid at **second order in elapsed time**. The geodesic-cut spatial scalar curvature first distinguishes them at fourth order and the deposited energy density at fifth. All statements are first order in the perturbation amplitude. The comparison is local to the start of deposition and assumes a finite relaxation rate.

[Study overview](README.md) · [Perfect-fluid conventions](wall.md) · [Solver](wall.py) · [Small-time checks](gaswall.py)

## The stress and its boundary condition

Retain the [affine receiver notation](wall.md), including $Y_{ij}=\bar D_i\bar D_jY$, $L=\ell(\ell+2)$, $U$ normal to the emission cuts, $N$ the background lapse, and $J=r'/(Nr)$. A prime is the total derivative along the wall in the emission label $u$. A dot on an amplitude denotes $N^{-1}d/du$. Take the spatial covariant anisotropic stress of the gas to be
$$
 \pi_{ij}=\frac{\Pi}{3}\mathbb H_{ij},\qquad
 \mathbb H_{ij}=Y_{ij}+\frac L3\Omega_{ij}Y.
$$
The Hessian has two angular indices down. Raising a spatial index introduces $r^{-2}$. The anisotropic stress is spatial in the cut frame, and its first variation is unchanged by a perturbative boost. As before $M/3$ is the momentum density potential. At positive density the frame in which the momentum density vanishes has velocity potential $M/(4\mathscr R)$, also for this stress at linear order.

The new term in the reflection-symmetric Israel equation is $+3\pi_{ij}$. Its trace is zero. The trace-free angular condition and the resulting datum for the incoming characteristic are
$$
 N^2G=h'-W/r^2+N\Pi/r^2,\qquad
 \boxed{G_{\rm wall}=\frac{2}{N^2}
 \left[V+\frac{D-w+N\Pi}{r^2}\right]}.
$$
Here $W=w-D$, $G=h_x$, $V=h_u-HG/2$. The spatial trace yields
$$
 \delta=N(p\alpha+\psi_x-p^2D)-P'/N+J\alpha-\frac{L\Pi}{3r^2}.
$$
On substituting $\psi=\mathcal A+Lh/3$, the additional piece of $L(N^2G-h')/(3N)$ cancels the explicit term in $\Pi$. Thus the simplified density formula (3) in [the wall calculation](wall.md) still applies. Its equations (2), (4) and (6) for lapse and displacement, trace and energy also hold. The first-order anisotropic stress does no work against the isotropic background strain.

Because $\bar D^j\mathbb H_{ij}=-2(L-3)Y_i/3$, the angular Codazzi equation becomes
$$
 M'=-3(r'/r)M-N\left(\delta+4\mathscr R\alpha-
                     \frac{2(L-3)}{3r^2}\Pi\right).
$$
Use the cut shear $S$ and the quadrupole evolution for $\ell=2$,
$$
 S=Nr^2G-\Pi,\qquad
 \dot\Pi+(2J+\Gamma)\Pi=-\tfrac25(M+4\mathscr R S).
$$
Here $\Gamma=0$ describes free streaming. Positive $\Gamma$ models damping of the quadrupole while leaving energy and momentum conserved. The angular source injects no quadrupole in the frame of the emission cuts. Take $D=M=\Pi=0$ at first light.

## Geodesic observers and returning curvature

The proper-time correction $T'=N\alpha$, conformal perturbation $P_{\rm geo}=P-JT$, density $\delta_{\rm geo}=\delta-\dot{\mathscr R}T$ and velocity transformation are unchanged. The corrected strain and momentum variables satisfy
$$
 S_{\rm geo}=S-T,\quad
 h_{\rm geo}'=N^2G-N(\Pi+T)/r^2,\quad
 M_{\rm geo}=M+4\mathscr R T .
$$
In particular $M+4\mathscr R S$ is shared by the two frames. The scalar Gauss equation is also unchanged. At linear order the angular trace-free stress contracts to zero with the isotropic background extrinsic curvature.

Use $W_\pm$ and $y$ for the coefficients of $\mathbb H_{ij}$ in the gap curvature projections with respectively two $U+n$, two $U-n$ and one of each null vector, with $n$ from the gap to the receiver. In the convention $R_{niUj}=\nabla_j K_{iU}-\nabla_U K_{ij}$, the first term contributes $-M-4\mathscr R S-J\Pi$. The last summand comes from differentiating the timelike basis vector in a spatial direction. The second term before subtraction contributes $\dot\Pi-2J\Pi$ since both covariant angular indices expand. Thus
$$
 \begin{aligned}
 W_+-W_-&=-4(M+4\mathscr R S+\dot\Pi-J\Pi)\\
 &=-\tfrac{12}{5}(M+4\mathscr R S)+(12J+4\Gamma)\Pi .
 \end{aligned}
$$
The first line also applies to the perfect fluid with $\Pi=\dot\Pi=0$. The second uses the kinetic equation.

Gauss adds $(3\mathscr R-B)\Pi$ to the trace-free timelike tidal projection and $(B+\mathscr R)\Pi$ to the trace-free spatial contraction. Their half-sum gives the induced electric Weyl coefficient
$$
 \boxed{\mathcal E_4=
 \frac{W_++W_-+6y}{8}+2\mathscr R\Pi
 =\frac{\alpha-\dot S-P+J S}{2}
 =\frac{-\dot S_{\rm geo}-P_{\rm geo}+J S_{\rm geo}}2 .}
$$
The gravitational response includes the changed incoming characteristic. Simply adding $2\mathscr R\Pi$ to the perfect-fluid tide omits this effect.

## Comparing two walls at matched launch

Assume smooth one-sided fields at the corner, including the reflected wedge, and use receiver proper time $\tau$ since first light. Let $r_1=r(0)$, $N_1=N(0)$ and
$$
 s_1=2\Sigma_0(e/r_1)^3 F_1(0)/N_1^2.
$$
The [initial deposition slope](../HDBLAST_UNEVEN_LAUNCH_20261219/first_light.md) is $s_1$ in both calculations. The initial values and the evolution imply $\dot\Pi(0)=\dot M(0)=0$. Also $G=0$ on the leading front with vanishing first derivatives there on the pre-reply side. On the wall $G'=0$ initially follows from the incoming datum. Indeed $D'=3X F_1(0)/2$, while the radial equations at the front give $w'=3X F_1(0)(1+bX/(2e))$ and $V'=3X F_1(0)/(2er_1)$. The last equality uses $G=0$ at the cut, and the radial integral for $V$ is unchanged at first order in time by the new wedge of zero initial width. Hence $S=O(\tau^2)$. Momentum and quadrupole evolution now give
$$
 M=-s_1\tau^2/2+O(\tau^3),\qquad
 \Pi=s_1\tau^3/15+O(\tau^4).
$$
For any fixed finite $\Gamma$ the gas therefore predicts
$$
 W_+-W_-=\tfrac65s_1\tau^2+O(\tau^3),
$$
where the perfect-fluid coefficient is $2s_1$. Neither coefficient is a change of the common linear slope of the two null tides. The expansion need not be uniform as $\Gamma$ tends to infinity.

### How the stress propagates into the observables

Let $\Delta$ mean gas minus perfect fluid with the same source, time label and background. Work before any return to the emitter. The inner gap patch is shared, and the affected radial interval at fixed $u$ has width $O(u)$. The radiation volume perturbation $\mathcal A$ is identical everywhere at fixed coordinates by its radial law. In the new wedge, radial integration gives
$$
 \Delta\psi,\Delta I,\Delta V=O(u\|\Delta G\|),\qquad
 \Delta w,\Delta m=O(u^2\|\Delta G\|).
$$
Here norms run through the wedge up to label $u$. For $m$ the estimate follows since $\Delta\mathcal A=0$ and $\Delta w_x=O(u\|\Delta G\|)$, then there are two radial integrations. The stated weaker bound suffices. Equations (2), (3) of [the wall calculation](wall.md) and the momentum law bound $\Delta D,\Delta M$ by $O(u(\|\Delta G\|+\|\Pi\|))$ after absorbing the time integrals of the unknowns on a short interval. The incoming datum and integral of the transport equation then give $\|\Delta G\|=O(u^3)$. Consequently $\Delta M,\Delta I,\Delta\alpha,\Delta\delta=O(u^4)$ and $\Delta D,\Delta T=O(u^5)$.

Label a returning characteristic by the $u$ value $v$ where it left the receiver. Since $dx/du=-H/2$, differentiation of $x(v,v)=X(v)$ gives $x_v=N_1^2/2+O(u)$ near the corner. The incoming datum and one transport integration give, uniformly in $0\le v\le u$,
$$
 \Delta G(u,v)=\frac{2\Pi(v)}{N_1 r_1^2}+O(u^4),\qquad
 \Delta S=\Pi+O(\tau^4).
$$
Here $\Pi(v)$ uses proper time $\tau(v)=N_1v+O(v^2)$. Integrate $\Delta\psi_x=L\Delta G/3$ and $(\partial_x+3p)\Delta I=2(L-3)\Delta G/3$ across the wedge. With $Q=\int_0^\tau\Pi(t)\,dt=s_1\tau^4/60+O(\tau^5)$ this yields
$$
 \Delta\psi_{\rm wall}=\frac{LQ}{3r_1^2}+O(\tau^5),\qquad
 \Delta I_{\rm wall}=\frac{2(L-3)Q}{3r_1^2}+O(\tau^5).
$$
These are values at the background wall. The latter leading term equals $\Delta M$ to this order by the angular equation. It cancels in $\Delta\alpha=\Delta M-\Delta I+p\Delta D$, so $\Delta\alpha=O(\tau^5)$ and $\Delta T,\Delta D=O(\tau^6)$. In the energy equation the only forcing difference through order four is $L\Delta M/(3r_1^2)$ in proper time. Terms proportional to $\Delta\delta$ are homogeneous and affect the next order after integration. The clock correction to the density difference starts at sixth order.

Combining the shear, conformal and energy responses gives
$$
 \boxed{\begin{aligned}
 \Delta\mathcal E_4&=-\frac{s_1}{10}\tau^2+O(\tau^3),\\
 \Delta R^{(3)}_{\rm geo}&=\frac{L(L-3)s_1}{45r_1^4}\tau^4+O(\tau^5),\\
 \Delta\delta_{\rm geo}&=\frac{L(L-3)s_1}{1350r_1^4}\tau^5+O(\tau^6).
 \end{aligned}}
$$
In particular $\Delta\delta_{\rm geo}=(\tau/30)\Delta R^{(3)}_{\rm geo}+O(\tau^6)$ in the adopted gravitational units. The factor $L(L-3)$ retains the spatial curvature of the three-sphere. The kinetic closure used here fixes $L=8$. This is a theoretical comparison of two constitutive models on the receiver.

[Small-time checks](gaswall.py) use the matched calculations with unit source response rate and $\Gamma=0$. Run `python3 -I -B gaswall.py` with NumPy. On the 25-node grid the ratios of the three signed differences to the displayed leading terms are approximately $(0.820,0.789,0.780)$ at $u=0.02$, $(0.906,0.888,0.883)$ at 0.01 and $(0.952,0.942,0.940)$ at 0.005. The endpoint density difference at 0.005 is only about $1.14\times10^{-14}$. Pushing the subtraction much closer to zero loses precision. The calculation checks the direction and scale of approach. The coefficients follow from the characteristic and junction equations.
