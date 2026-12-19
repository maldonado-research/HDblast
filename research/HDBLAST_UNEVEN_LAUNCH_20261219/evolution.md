# Solving for both metrics from the round cut

[Overview](README.md) · [Affine metric equations](metric.md) · [Numerical implementation](evolve.py) · [Checks](checks.md)

**Fixed-mode result.** A smooth perturbation of the initial emission fractions determines a unique linear response in the affine coordinates below, on the pair of characteristic triangles feeding the source. The vacuum interior is initially quiet and can carry gravitational waves. The responding fields satisfy the linearized bulk Einstein equations, the emitting layer's junction conditions and the local light-front matching conditions. No receiver perturbation is specified. This construction ends before the first possible signal back from the receiver. It gives no estimate uniform in angular degree.

## Data and domain

Use the [stationary discharging trajectory](../HDBLAST_TIDAL_BENDING_20261219/extension.md), AdS length one, $G_{AB}-6g_{AB}=6T_{AB}$. The stiff emitter has stress $S_{ab}=\Sigma(2U_aU_b+\gamma_{ab})$. It stays at radius $e=9/5$ on the **background**. Put $A=\sqrt{1+e^2},\ a=e/A,\ c=A/e,\ d=c-a,\ g_*=3c-a$. The unperturbed density satisfies
$$
 \Sigma_0=\frac{A-\sqrt{A^2-8/e^2}}{2e},\qquad
 j=g_*-8\Sigma,\qquad \dot\Sigma=-j\Sigma .
$$
A dot uses background emitter proper time $u$. The exact local emitted power per unit area is $J=\Sigma(g_*-8\Sigma+F)$. Rays leave along $U+n$, with $n$ the normal from core to gap. They carry a single null dust stream. The core has zero material stress. The marker fractions carry no separate stress. Their dynamics model a source with prescribed material properties. Particle production is a separate problem.

Choose one real scalar harmonic $Y$ on the unit three-sphere, $L=\ell(\ell+2)$, $\ell\ge2$, $\lambda=L/e^2$ and $D=(L-3)/e^2$. Set the order parameter to $\epsilon$ and suppress it below. Initially only the fractions $1/2+\epsilon y_i(0)Y$ vary. Use a round cut with unperturbed velocity, second forms of the cut, surface density and advected number density. The interior and gap ahead of the two fronts are spherical vacuum, with mass parameters 0 and 8 respectively. Take smooth one-sided data, a finite positive launch power and no singular sources on the fronts. Angular labels match the background at the cut. The two bulk metrics can each be made $C^1$ across their own front, while the emitter carries its Israel jump.

On each side label points by the background launch time $u$ and the time $v$ when the other radial null characteristic through the point reaches the emitter. Use $0\le u\le v\le T$. A point in this domain is reached both by a ray sent from the emitter and by a characteristic traced back to its launch front. Take a compact triangle before any coordinate degeneracy, caustic, encounter with the center or data returning from the receiver. In the benchmark $T=T_6=0.43696943498694\ldots$ is the last background emission label arriving by receiver radius 6. The first possible message from that receiver after first light reaches the emitter at $0.5049094\ldots$ in its proper time. See the [causal calculation](../HDBLAST_CAUSAL_REPLY_20261218/README.md). Small shifts of the clocks have no first-order effect on a projected perturbation whose background vanishes. The triangle does **not** include all points between emitter and receiver.

## The two incoming shears

Use the [metric and angular conventions](metric.md) separately on each side. The coordinate $x$ increases **away from the emitter** on both sides, with $x=0$ on the emitter. Denote the side by $\varepsilon=+1$ in the gap or $-1$ in the core, and put $S_+=\Sigma,\ S_-=0$. Write
$$
 b_\varepsilon=\varepsilon A-2eS_\varepsilon,\quad
 R=e+b_\varepsilon x,\quad \mu=e^2(A^2-b_\varepsilon^2),\quad
 H=\frac{1+R^2-\mu/R^2}{b_\varepsilon^2}+\frac{2R_u}{b_\varepsilon},
 \quad p=R_x/R,\quad s=R_u/R.
$$
The surface lapse is $N=1-qY/2$ by Euler's equation, and the affine ray starts along $(U+\varepsilon n)/N$. In the core $H=(1+R^2)/A^2$. The return label satisfies $x_u|_v=-H/2,\ x(v,v)=0$. The Jacobian $x_v$ starts at $1/2$ on the diagonal and stays positive by the variational equation. Use background characteristics for the linear equations since the perturbations being transported vanish on the background.

Let $G_\varepsilon=h_x$ on each face, with $h$ the full Hessian coefficient in the angular metric. With $K,Z$ the amplitudes of the trace-free inner spatial curvature and material strain, the two optical equations give
$$
 e^2 G_\pm(u,0)=Z\pm K,\qquad
 \boxed{K=\tfrac12 e^2(G_+-G_-),\qquad Z=\tfrac12 e^2(G_++G_-)}. \tag{1}
$$
The values in the box are evaluated on the emitter. The spatial Israel jump is isotropic. The opposite normal directions give the relative minus sign. Both $G$ values are supplied by the evolution, so there is no free choice of a returning wave at the layer.

## Equations on the emitter

Follow the [intrinsic notation](../HDBLAST_TIDAL_BENDING_20261219/intrinsic.md). The variable $q$ is the potential of the spatial gradient of $\log\Sigma$ on the material cuts, $\theta$ the expansion perturbation, $\kappa$ the perturbation of the inner spatial trace of the second form, and $b_K$ the potential for its mixed component $K^-_{Ui}$. Write $\psi_0$ for the common angular conformal amplitude at the emitter, $\nu$ for the advected number density perturbation and $F_1=\sum_i h_i y_i$ with marker gains $h_i$ and positive rates $u_i$. Initially all variables below except the fractions are zero. They satisfy
$$
 \begin{aligned}
 \dot q&=-2\theta+(8\Sigma+j/2)q-F_1,&
 \dot\theta&=\lambda q/2+(5c+a)\kappa-3cF_1-2D\psi_0,\\
 \dot\kappa&=-\lambda b_K-d\theta,&
 \dot b_K&=F_1-5\kappa/3-2D K/3-dq/2,\\
 \dot\psi_0&=(\theta+\lambda Z)/3,&
 \dot\nu&=-\theta,\qquad \dot y_i=u_i(\nu/4-y_i).
 \end{aligned} \tag{2}
$$
The common surface Hessian coefficient is $h_0=(\nu+3\psi_0)/L$, with $\dot h_0=Z/e^2$. These relations follow by differentiating the common spatial metric along the fluid.

One way to get (2) uses only constraints. The normal law sets $\delta K^-_{UU}=(F_1-\kappa)Y$. The core scalar Gauss constraint gives
$$
 4D\psi_0+2\dot\theta-\lambda q=-6c F_1+2(a+5c)\kappa .
$$
The left side varies the intrinsic spacetime scalar curvature, including the lapse divergence. The right varies $(\operatorname{tr} K^-)^2-K^-_{ab}K^{-ab}-12$. The temporal and spatial momentum constraints give the $\kappa,b_K$ equations, using the Hessian divergence $-2D D_iY/3$ and material acceleration $-qD_iY/2$. Energy conservation $U(\log\Sigma)=-2\theta-g_*+8\Sigma-F$ gives the first equation with the lapse contribution $jq/2$. Equivalently, eliminate the inner Weyl projections from the intrinsic equations by
$$
 E=2(c\kappa-D\psi_0),\qquad
 M=-2(D K+\kappa)/3,\qquad P=2(DZ+\theta+3c b_K)/3.
$$
These recover the identical system. In particular $X=\kappa/D$ and $K=-X-3M/(2D)$ are distinct probes of the same geometry.

## A closed evolution without angular gauge constraints left to solve

On each ray suppress the side index. Take $\mathcal A=\psi-Lh/3,\ I=pw-w_x/2,\ V=h_u-HG/2$, where $w$ is the angular shift potential of the metric. Use $p_0=b_\varepsilon/e$. The [affine equations](metric.md) reduce to radial integrations at fixed $u$,
$$
 \begin{aligned}
 h_x&=G,&
 \mathcal A_x&=(e/R)^2[(\theta+\varepsilon\kappa)/3-2S_\varepsilon q+p_0 q/2],\\
 \psi_x&=\mathcal A_x+LG/3,&
 I_x+3p I&=2(\psi_x-G),\quad w_x=2pw-2I,\\
 V_x+3p V/2&=\frac{w_x+pw+\psi}{2R^2}
                   + (3Hp/4-3s/2)G .
 \end{aligned}
$$
Use $h_0,\psi_0$ as above, $I_0=q/2-\varepsilon b_K,\ w_0=0,\ V_0=Z/e^2-G(u,0)/2$. Evolve
$$
 \boxed{\partial_u G\big|_v=V_x+H_x G/2,\qquad G(0,v)=0.} \tag{3}
$$
The zero data follow from the undisturbed affine front geometry. The equality $V=h_u-HG/2$ follows everywhere by differentiating in $x$ and using the value at zero. The surface data reproduce the mixed and spatial Israel jumps. For the remaining time coefficient $m$ of the metric, integrate the last row of (1) in [the metric calculation](metric.md) with
$$
 m_0=-q,\qquad
 m_x|_0=-2[\varepsilon(F_1-\kappa)-10S_\varepsilon q]
          -(\varepsilon a+10 S_\varepsilon)q+\dot q .
$$
This gives the required time-time curvature on each face. Set the core dust density to zero. In the gap propagate the emitted density by the angular volume law in the same calculation.

**Existence and uniqueness in the stated domain.** At fixed $u$ all radial integrations run from $v=u$ to the point of interest. With smooth bounded background, $R>0$ and fixed $L$ these are bounded linear maps of the current surface variables and the two continuous profiles $G$, including their diagonal traces. In particular the right side of (3) uses the displayed formula for $V_x$ and contains no derivative of $G$. Integrate (2) and (3) from zero. In the supremum norm through time $u$ the difference between successive iterates is bounded by a constant times the integral of the preceding difference. Iteration gives the factorial bound $(C u)^n/n!$ times the initial uniform bound. This proves convergence, and the same estimate gives uniqueness. Differentiating the radial integrals in $v$ gives the same estimate for the highest profile derivative with lower derivatives already known. Then (3) gives the time derivative and differentiation along the diagonal uses both. Repetition gives smooth one-sided fields for smooth data, sufficient also for reconstructing $m$. The constants can depend on $L$. The argument establishes no general well-posedness for superposed high harmonics.

## Why the remaining field equations hold

Let $\mathcal E=\mathrm{Ric}+4g-6T$ in either region. After the radial equations only $\mathcal E_{uu},\mathcal E_{ui},\mathcal E_{ij}=\Phi g_{ij}$ may remain at first order. The trace-reversed residual is the Einstein residual, with $\operatorname{tr}\mathcal E=3\Phi$. Its normal projections vanish on the inner face by (2). On the outer face they vanish by the [constraint differences](../HDBLAST_TIDAL_BENDING_20261219/extension.md) using conservation, the normal law and Israel. Since the face normal pointing away from the emitter is $N\partial_x-U$ and $\mathcal E_{xA}=0$, the normal-time, normal-angle and normal-normal projections force $\mathcal E_{uu}=\mathcal E_{ui}=\Phi=0$ there on each side.

Conservation and contracted Bianchi give $\nabla_A\mathcal E^A{}_B=3\partial_B\Phi/2$. For $B=x$ the left side is $-3p\Phi$, so $\Phi=0$ everywhere. Now the angular equations reduce to $\partial_x(R^3\mathcal E_{ui})=0$. After these vanish the time equation gives $\partial_x(R^3\mathcal E_{uu})=0$. In both steps the connection contraction $\mathcal E^{AB}\partial_\nu g_{AB}/2$ vanishes because the remaining raised entries involve $x$ and $g_{xA}$ is constant. Thus the radial construction satisfies the remaining Einstein equations.

## Across each leading light front

At $u=0$ the radial equations give $h=\psi=w=0$, and $h_u=0$ follows from $2h_{ux}+3p h_u=0$ with zero value at the cut. Write $f=F_1(0)$. The two values of $m_x$ at the corner are $d_+=-3f,\ d_-=f$. Differentiating $\mathcal A_x$ at launch gives $(e/R)^2 p_0 d_\varepsilon/2$. Hence $\psi_u=p d_\varepsilon x/2$ and the radial equation for $m$ gives $m=d_\varepsilon x$. In particular $\psi_u=pm/2$. An adapted time coefficient can jump even when a common regular chart exists.

For an explicit chart let $D_0=H+mY$ on the active side and $H_v$ denote the static vacuum coefficient ahead in affine coordinates with slope $b_\varepsilon(0)$. All coefficients of the coordinate change below are functions of position on the front. Take the old active coordinates to be
$$
 u_{\rm old}=u+C u^2/2,\quad x_{\rm old}=x+\alpha u+\beta u^2/2,\quad
 y_{\rm old}^i=y^i+\omega^i u^2/2 .
$$
Choose
$$
 \alpha=-(D_0-H_v)/2,\quad C=-\alpha_x,\quad
 \omega^i=R^{-2}\Omega^{ij}(\partial_j\alpha-w_u Y_j),\quad
 \beta=-[\partial_u D_0+\alpha\partial_x D_0+2C(D_0+\alpha)]/2
$$
at $u=0^+$, discarding products of perturbations. The constant term of $g_{uu}$ now matches. The transverse derivatives of $g_{ux},g_{ui},g_{uu}$ match by the last three choices. The angular derivative in time matches since $H-H_v=2R_u/b_\varepsilon$ on the front, $\psi_u=pm/2$ and $h_u=0$. The remaining components and all tangential derivatives match directly. The Jacobian is nonsingular. Also $\alpha=0$ at the cut, preserving the common initial frame. The emitter subsequently need not be at fixed coordinate position in these new charts.

This gives local $C^1$ matching at the two fronts, with the material layer itself retaining its Israel jump. No pre-launch mechanics holding that layer in place have been posited. The response need not be smooth to all orders across the new core front. In particular forcing a globally $C^4$ metric there with zero earlier Weyl field could forbid the nonzero second tidal derivative. The result concerns one-sided evolution with the stated front regularity.
