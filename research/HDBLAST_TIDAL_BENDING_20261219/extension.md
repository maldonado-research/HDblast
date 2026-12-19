# What an exactly AdS core requires of the exterior

**Local result.** On a smooth, actively emitting patch, analytic solutions of the pure-core surface equations determine a unique local analytic Einstein–null-dust exterior in Gaussian coordinates. This prescribes both the metric and its normal derivative. It also fixes **both** null tidal fields at the layer. With the unmodified emissivity, neither field can vanish throughout an open time interval for a nonzero scalar bend of degree $\ell\ge2$.

The construction is local across a timelike hypersurface. It gives no freedom to choose a separate incoming gravitational waveform at that hypersurface. Whether the required fields can arise from specified earlier data and an absorbing receiver is a further problem.

## Surface equations and analytic data

Use the [emitter conventions](../HDBLAST_SHELL_RIPPLES_20261218/local.md) with a normal $n$ from core to gap on both faces, $K_{ab}=g(\nabla_a n,e_b)$, $[K]=K^+-K^-$ for jumps and $\gamma$ for the induced metric. Write $D$ for its connection and $U$ for the unit material velocity. In the units $G_{\mu\nu}-6g_{\mu\nu}=6T_{\mu\nu}$ take
$$
 S_{ab}=\Sigma(2U_aU_b+\gamma_{ab}),\quad
 B_{ab}=S_{ab}-\gamma_{ab}S/3,\quad
 K^+_{ab}=K^-_{ab}-6B_{ab}.
$$
Here $S=2\Sigma$ and $S^{ab}B_{ab}=8\Sigma^2/3$. Use [normal emission](../HDBLAST_SHELL_RIPPLES_20261218/flux.md) with $T^+=J(U+n)\otimes(U+n)$ at the layer and $T^-=0$. Write
$$
 e=1.8,\quad A=\sqrt{1+e^2},\quad g_*=\frac{3+2e^2}{eA},\qquad
 J=\Sigma(g_*-8\Sigma+F).
$$
Take $F=0$ or use the finite [marker system](../HDBLAST_SHELL_RIPPLES_20261218/flux.md), $F=\sum h_j(z_j-1/2)$, $\dot N=-N D_aU^a$, $2T_j\dot z_j=N(1-z_j)-z_j$ with $T_j>0$. Dots denote material derivatives. Use a patch with $\Sigma,J>0$.

The tangential and normal balances $D_b S^b{}_a=-JU_a$ and $S^{ab}(K^-_{ab}+K^+_{ab})/2=J$ reduce to
$$
 D_b S^b{}_a=-JU_a,\qquad
 (2U^aU^b+\gamma^{ab})K^-_{ab}=g_*+F.                    \tag{1}
$$
The cancellation uses the full density-dependent emissivity. With an exactly AdS core all quantities in (1) are available from the embedding and the surface variables.

Analytic solutions of (1) exist locally near the stationary discharging cylinder. In a core normal graph the second derivatives of the graph enter $K^-$ through minus its Hessian times a nonzero normal factor. The tensor multiplying $K^-$ is positive definite in a material frame. Thus one can solve for the second time derivative. Substitute it into the fluid and marker equations, whose connection terms contain second derivatives of the graph. At rest the fluid time matrix on density and three velocity components has entries $1,2\Sigma,2\Sigma,2\Sigma$ after projection, and the marker time coefficients are nonzero. These properties persist nearby. Adjoining the first derivatives of the graph gives a first-order analytic Cauchy–Kowalevski system for analytic initial graph, speed and material data. This use of analyticity matters because the shape equation is elliptic in surface spacetime.

## Extending the data into the gap

Take $ds^2=dx^2+\gamma_{ab}(x,y)dy^a dy^b$, $x$ increasing into the gap. Initialize $\gamma$ from the core embedding and $K$ from $K^+$ at $x=0$. Set $T_{\mu\nu}=\rho L_\mu L_\nu$ with $L|_0=U+n$, $\rho|_0=J$ and evolve
$$
 \begin{aligned}
 \partial_x\gamma_{ab}&=2K_{ab},\\
 \partial_x K_{ab}&=\operatorname{Ric}(\gamma)_{ab}
       +2K_a{}^cK_{cb}-K K_{ab}+4\gamma_{ab}-6\rho L_a L_b,\\
 \nabla_L L&=0,\qquad \nabla_\mu(\rho L^\mu)=0 .
 \end{aligned}                                                    \tag{2}
$$
Here $K=\gamma^{ab}K_{ab}$. The first two equations impose the tangential components of $\operatorname{Ric}(g)+4g=6T$. The geodesic equation preserves nullness and solves for $\partial_x L^\mu$ since $L^x=1$ initially. Substitution into the last equation solves for $\partial_x\rho$. Adjoin $\partial_c\gamma_{ab}$ with $x$ derivative $2\partial_c K_{ab}$ to handle the tangential Ricci tensor. The resulting first-order analytic system is noncharacteristic in $x$. Cauchy–Kowalevski gives a unique analytic germ for these data, before any caustic. The auxiliary derivative identities hold by their evolution. The dust is conserved and trace free.

To check the remaining equations put $E=G-6g-6T$. The constraints are
$$
 E_{xx}=\tfrac12(K^2-K_{ab}K^{ab}-R(\gamma))-6-6T_{xx},\qquad
 E_{xa}=D_bK^b{}_a-D_a K-6T_{xa}.
$$
Their jumps from the vacuum core are $6(S^{ab}\langle K_{ab}\rangle-J)$ and $-6(D_b S^b{}_a+JU_a)$, both zero by (1). In the gap the tangential equations in (2) imply $E_{ab}=-\gamma_{ab} E_{xx}$ by trace reversal in five dimensions. The identities $\nabla^\mu E_{\mu\nu}=0$ now form a homogeneous first-order system with principal parts $\partial_x E_{xx}+D^a E_{ax}$ and $\partial_x E_{xa}-D_a E_{xx}$. Analytic uniqueness propagates zero constraints. Thus the germ solves the full bulk equations. This proof gives neither a stable evolution in $x$ for rough data nor a continuation through a switch front.

## Two tidal fields fixed at the surface

Let $i,j$ label an orthonormal spatial frame in the material rest space. Use the curvature convention $R^\alpha{}_{\beta\mu\nu}=\partial_\mu\Gamma^\alpha_{\nu\beta}-\partial_\nu\Gamma^\alpha_{\mu\beta}+\cdots$. Define
$$
 P_{ij}=(K^-_{ij})^{\rm TF},\qquad
 Z_{ij}=(D_{(i}U_{j)})^{\rm TF},\qquad
 \mathcal W_{\pm,ij}=C^+_{(U\pm n)i(U\pm n)j}.
$$
Here TF removes the three-dimensional spatial trace, $C^+$ is the exterior Weyl tensor, and the null vectors have unit energy relative to $U$. The sign labels the vector used for contraction. The exact boundary identity is
$$
 \boxed{\mathcal W_{\pm,ij}=18\Sigma P_{ij}\ \pm\ 24\Sigma Z_{ij}.}      \tag{3}
$$

For a sign check, $[K_{UU}]=-10\Sigma$, $[K_{Ui}]=0$, $[K_{ij}]=-2\Sigma\delta_{ij}$. The core has constant curvature. The Gauss equation
$R_{abcd}=R(\gamma)_{abcd}-K_{ac}K_{bd}+K_{ad}K_{bc}$
therefore gives $(R^+_{UiUj})^{\rm TF}=10\Sigma P_{ij}$. Its spatial contraction gives $(\sum_k R^+_{kikj})^{\rm TF}=2\Sigma P_{ij}$ since shifting the spatial matrix $M$ by $dI$ changes the trace-free part of $M^2-(\operatorname{tr}M)M$ by $-d M^{\rm TF}$. The exterior spatial Ricci tensor has zero trace-free part at emission. Hence $(R^+_{ninj})^{\rm TF}=8\Sigma P_{ij}$.

For the cross term use $R_{nabc}=D_cK_{ab}-D_bK_{ac}$. Differentiate $[K_{ab}]=-12\Sigma U_a U_b-2\Sigma\gamma_{ab}$ **before** projecting. In $R_{niUj}$ the $D_j$ term gives $+12\Sigma D_jU_i$ and the $D_U$ term is isotropic. Symmetrizing and removing the trace gives $12\Sigma Z_{ij}$. Ricci corrections to each null contraction are pure spatial trace, which proves (3).

## Finite scalar harmonics

Both tensors in (3) vanish on the static spherical background, so their first variations on the physical surface are invariant under infinitesimal relabeling. Let $\tau$ be background proper time, $a=e/A$, $c=A/e$. For one scalar harmonic $Y$ on the radius-$e$ sphere write $-\Delta Y=\lambda Y$, $\lambda=\ell(\ell+2)/e^2$. Use a core normal graph $\xi(\tau)Y$ and the intrinsic velocity perturbation $\delta U_i=V(\tau)D_iY$ in its coordinates. Here $V$ denotes a velocity potential, distinct from the metric derivative in the [core calculation](core.md). The induced metric varies by $2K^-_{ab}\xi Y$, with background mixed curvatures $(a,c,c,c)$. The mixed curvature variation in unit AdS is
$$
 \delta(K^-)^b{}_a=-D^bD_a(\xi Y)
   +(\delta^b_a-(K^-)^b{}_d(K^-)^d{}_a)\xi Y .
$$
Use the unperturbed marker state $N=1$, $z_j=1/2$ when markers are present. The velocity terms in the first variation of the normal equation vanish at rest. Thus (1) and (3) give
$$
 \ddot\xi-s^2\xi=-\delta F,\qquad
 s^2=\lambda-\frac3{e^2}-\frac1{1+e^2},\qquad
 \delta\mathcal W_{\pm,ij}
 =6\Sigma(-3\xi\pm4V)(D_iD_jY)^{\rm TF}.                        \tag{4}
$$
In these linear equations dots denote derivatives of harmonic coefficients in background proper time. The graph metric contributes only a spatial trace to the velocity shear. For $\ell\ge2$, $s^2>0$ and the trace-free Hessian is nonzero as a harmonic, with squared integral $(2/3)\lambda(\lambda-3/e^2)\int Y^2$ by integration by parts. For example, initial $\xi=1$, $V=0$ in linear amplitude units gives two nonzero tidal tensors regardless of marker gains.

**No markers, $F=0$.** For this paragraph set $j=J/\Sigma=g_*-8\Sigma$, $q=\delta\Sigma/(2\Sigma)$. Linearizing the fluid equation in (1) gives
$$
 \dot q-8\Sigma q=\lambda V-3c\dot\xi-\tfrac12 a j\xi,\qquad
 \dot V=-q-a\xi+\tfrac12 j V .
$$
Indeed the lapse perturbation is $a\xi Y$, the expansion perturbation is $(-\lambda V+3c\dot\xi)Y$, and $\dot\Sigma=-J$. Vanishing of either tensor in (4) throughout an interval would require $V=w\xi$ with $w=\pm3/4$. Eliminating $q$ using $\dot j=8\Sigma j$, $3c-a=g_*$ and $\ddot\xi=s^2\xi$ gives
$$
 (g_*+wL_0)\dot\xi=(wM-aL_0)\xi,\qquad
 M=s^2+\lambda,\qquad L_0=g_*/2+4\Sigma.
$$
On any subinterval where $\xi\ne0$ this sets $\dot\xi/\xi=R(L_0)=(wM-aL_0)/(g_*+wL_0)$. During discharge $g_*/2<L_0<g_*$ and $\dot L_0=-2(L_0-g_*/2)(g_*-L_0)$. The required identity $R'(L_0)\dot L_0+R^2-s^2=0$ multiplied by $(g_*+wL_0)^2$ is a quadratic polynomial with leading coefficient
$$
 -2(ag_*+w^2 M)+a^2-w^2s^2<0 .
$$
It cannot vanish on an interval of $L_0$. This rules out the proposed zero tidal condition for every nonzero bend, including a mixture of growing and decaying solutions. With markers, the energy equation has an extra $-\delta F/2$ on the right and the shape equation is forced. The polynomial argument is restricted to $F=0$.

## A regular null launch from a spherical vacuum

The analytic extension applies inside the active region. At a switch, the **spatial** curvature of the launch cut adds an independent test to the null tidal condition. Under the following hypotheses every scalar harmonic of degree $\ell\ge2$ must start with
$$
 \boxed{\xi=\dot\xi=V=\delta\Sigma=0.}                            \tag{5}
$$

Keep the core exactly AdS, with a stiff surface, normal emission and positive density as above. Assume a single smooth outgoing null front in the gap, with unperturbed spherical Schwarzschild–AdS vacuum ahead and a finite jump to a positive single dust stream behind. The gap metric is $C^1$ across the front, piecewise $C^2$ up to it, with no surface stress on the front. Assume a smooth spacelike intersection cut with the emitter. The one-sided fields and curvature limits extend regularly to this corner, with the same cut embedding and tangential derivatives there. In particular, the dust direction limits to the emitted direction and the active junction laws hold to the cut. These assumptions apply to a differentiable perturbation of the static launch. The emitter itself still has its Israel jump.

**Does the spherical switch meet the gap regularity requirement?** For the unperturbed launch, the gap metric has radial part $-f\,du^2-2\,du\,dr$, with $f=1+r^2-\mu(u)/r^2$. A finite step in power leaves $\mu$ continuous but can make $f_u$ jump. Introduce a label $v$ locally by solving $r_u=-f(u,r)/2$ at fixed $v$ with $r(u_*,v)=v$ on the leading outgoing ray. Then the radial metric is $-2r_v\,du\,dv$. Both $r_u$ and $r_{uv}=-f_r r_v/2$ are continuous across the front and $r_v=1$ there. Differentiating in $v$ gives a continuous $r_{vv}$ with zero initial value. Thus the metric including the sphere is $C^1$ in this chart, piecewise $C^2$ for the smooth branches in the benchmark. The static cut is round and the spherical one-sided data have regular limits. This checks the background. For nonspherical disturbances the common chart, differentiability and corner hypotheses remain explicit restrictions.

**Tangency.** With $k$ the front conormal, distributional conservation away from the emitter gives $k_\mu[T^{\mu\nu}]=0$ across the front. The null dust direction must be tangent to the null generators. Thus at the corner $k^\sharp$ is proportional to $U+n$. A tangent vector to the emitter is tangent to the front exactly when orthogonal to $U$. The three material spatial vectors $e_i$ therefore span the tangent space of the cut.

**Curvature on the front.** The Riemann tensor evaluated on four tangent vectors is continuous across the front because tangential derivatives of the common connection agree. Apply this both to the generator with two screen directions and to four spatial directions. In the spherical vacuum ahead,
$$
 \delta(R_{(U+n)i(U+n)j})^{\rm TF}=0,\qquad
 \delta\left(\sum_k R_{kikj}\right)^{\rm TF}=0
$$
in an orthonormal material frame. In a radial frame both contractions are isotropic for every radius. A radial boost rescales the generator, and a first-order tilt inserts one or three angular indices in the background curvature, giving zero by spherical symmetry. Screen rotations preserve isotropy. This argument allows the cut to move. The active-side identities above now give
$$
 18\Sigma\,\delta P_{ij}+24\Sigma\,\delta Z_{ij}=0,
 \qquad 2\Sigma\,\delta P_{ij}=0 .
$$
It follows from the trace-free Hessians in (4) that $\xi=V=0$. If the cut in the core graph coordinates has time shift $t_1Y$, orthogonality to $U$ reads $(V-t_1)D_iY=0$. Hence $t_1=0$ for this harmonic. Evaluations of the discharging background on the cut have no time-shift term.

**Cut geometry and velocity.** Let $B^m_{ij}=g(\nabla_{e_i}m,e_j)$ for either cut normal $m=n,U$, using the gap connection. The trace-free parts are $P$ and $Z$, since the Israel jump in spatial curvature is isotropic. Their first variations both vanish. The $C^1$ gap metric lets us compute these forms from the vacuum ahead as well.

Write $f_0(r)=1+r^2-\mu_0/r^2$, $d=\sqrt{f_0(e)}/e=c-2\Sigma>0$, where $\mu_0$ is the initial gap mass. In the vacuum metric $-f_0\,dT^2+dr^2/f_0+r^2d\Omega_3^2$ represent the cut, up to a spatial relabeling, by normal displacements $uY$ in static proper time and $wY$ in outward proper distance. The trace-free variations of its two second forms are
$$
 \delta(B^U_{ij})^{\rm TF}=u(D_iD_jY)^{\rm TF},\qquad
 \delta(B^n_{ij})^{\rm TF}=-w(D_iD_jY)^{\rm TF}.
$$
Indeed the static time and radial normals acquire tangential parts $uD^iY$ and $-wD^iY$ from orthogonality. Evaluation shifts and an infinitesimal boost of the two normals contribute only spatial traces, since the background forms are $0$ and $dI$ in mixed indices. Thus $u=w=0$. The cut is round at this order on the vacuum side too.

Only a boost $\beta Y$ of the static frame $(U_0,n_0)$ remains, with $\delta U=\beta Y n_0$ and $\delta n=\beta Y U_0$. Suppress $Y$ in scalar coefficients. The vacuum-side variations of the mixed forms $B^n,B^U$ are $0,d\beta I$, respectively. The active side gives $-2\delta\Sigma I,c\dot\xi I$ by the curvature jump and the time derivative of the induced spatial metric. The normal connection is also common on the cut. The static frame has zero angular normal connection, so
$$
 -\beta D_iY=g(\nabla_{e_i}n,U)^{(1)}
 =\delta K^+_{iU}=\delta K^-_{iU}=-\dot\xi D_iY .
$$
The last equality is the mixed time-space graph Hessian at $\xi=V=0$. Therefore $\delta\Sigma=0$, $d\beta=c\dot\xi$ and $\beta=\dot\xi$. Since $c-d=2\Sigma>0$, this proves (5).

There is an independent check once the two normal displacements of the cut vanish. Continuity of the common connection gives continuity of $R_{\alpha\beta jk}$ for **arbitrary** first two slots when $j,k$ are tangent to the front. The spherical vacuum gives $R_{Uijk}=R_{nijk}=0$ to first order, even with a radial boost. Active-side Gauss and Codazzi, using the constant-curvature core, give
$$
 R^+_{Uijk}=2\Sigma(b_j\delta_{ik}-b_k\delta_{ij}),\qquad
 R^+_{nijk}=2(D_j\Sigma\,\delta_{ik}-D_k\Sigma\,\delta_{ij}),
 \qquad b_j=K^-_{Uj}.
$$
These yield the same vanishing gradients of speed and density at launch.

For $F=0$ the homogeneous linear surface equations then give the zero perturbation for this harmonic as long as the core stays exactly AdS. The same conclusion holds for markers initialized without perturbations. Equation (5) alone places no initial condition on the internal marker fractions. A scalar gravitational perturbation of the core can change the interior terms in the curvature matching. Prepared gravitational data ahead of the front can likewise change the exterior contractions. Vacuum matter content alone guarantees neither spherical geometry nor the required regularity at the switch.

## Incoming waves and the receiver

A null contraction at finite radius is a local curvature observable. Nonzero values in (4) alone do **not** identify the waves on an earlier spacelike slice. Even an outgoing multipole can have fields of both kinds at finite radius.

One can compare with the [decaying half-space calculation](../HDBLAST_SHELL_RIPPLES_20261218/local.md) in its own short-wave limit. Use a common graph in the background Gaussian chart and a fixed core metric. In the regular axial gauge $h_{x\mu}=0$, the leading tangential Fourier transverse-traceless part on the exterior has value $12S^{\rm TT}\xi$ by induced matching and zero leading normal derivative by the curvature jump. Indeed the two displacement Hessians cancel and the intrinsic fluid perturbations are of order $\xi$ for the growing response. The leading exterior wave equation is $(\partial_x^2-Q^2)h^{\rm TT}=0$, $Q=\sqrt{s^2+k^2}$, since the dust perturbation has one fewer derivative. Hence on the scale $x=O(1/k)$ the leading solution is $12S^{\rm TT}\xi\cosh(Qx)$. For the stiff principal branch $s=k$ the projected stress is nonzero. The pure-core condition conflicts with keeping only the decaying exterior solution in this approximation. Extrapolating the frozen profile to the receiver would exceed its range of validity.

For a further compatibility test assume the exterior reaches a [receiver with identical copies](../HDBLAST_SHELL_TIMING_20261218/timing.md), perfect surface fluid and pressures extended isotropically to first order. Write its induced metric as $b$, velocity as $W$, density as $B_0+R_{\rm rad}$ and pressure as $-B_0+R_{\rm rad}/3$ with $B_0=9/8$. Using the normal from either gap toward the wall, the jump is minus twice that side's curvature. Consequently
$$
 K^{\rm rec}_{ab}=4R_{\rm rad}W_aW_b+(B_0+R_{\rm rad})b_{ab},
 \qquad \operatorname{tr}_b K^{\rm rec}=4B_0 .
$$
For a known scalar gap perturbation of degree $\ell\ge2$ the spatial trace-free part of the mixed curvature must vanish. It fixes the wall normal displacement through its trace-free spatial Hessian, since other background shape terms are spatially isotropic. The trace equation then requires $\delta(\operatorname{tr}_b K^{\rm rec})=0$. When $R_{\rm rad}>0$ the spatial trace and mixed components determine the density and velocity perturbations. At zero radiation the velocity coefficient degenerates. Codazzi gives the exchange law $D_b S_{\rm rec}^b{}_a=2T_{na}$, including tangential momentum deposited by oblique rays.

These are conditions to check on a continuation of the gap solution. A causal initial-value construction would also have to match the launch data. The local extension proves neither that such a continuation exists nor that independent incoming radiation is necessary for every possible preparation.
