# Receiving the pulse on an expanding wall

[Study overview](README.md) · [Exact junction checks](junction.py) · [Numerical calculation](wall.py)

The absorbing wall supplies **one returning gravitational condition**. Its displacement and the deposited radiation evolve together. The incoming shear can be found without differentiating the incident waveform in time or dividing by the density of newly deposited radiation.

Use the [affine metric](../HDBLAST_UNEVEN_LAUNCH_20261219/metric.md) and [bulk evolution](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md) on the gap side. The two incident patterns are identical. The receiver has tension $B=9/8$ and absorbs both streams as a perfect surface component with pressure equal to one third of its density. These are physical assumptions. They say nothing about the microscopic process needed to make such a fluid. We work at first order in one scalar harmonic $Y$ of degree $\ell\ge2$, $L=\ell(\ell+2)$, with the small parameter suppressed. Angular derivatives $Y_i,Y_{ij}$ refer to the unit sphere and the Hessian is untraced.

## Wall variables

The graph in affine coordinates is $x=X(u)+D(u)Y$. In this note $D$ denotes an affine displacement, and $N$ is the unperturbed lapse at the receiver. A prime on a wall quantity is its total $u$ derivative, so $h'=h_u+X'h_x$. Unless indicated otherwise evaluate all gap quantities at $(u,X(u))$. Put
$$
 r=R(u,X),\qquad N^2=H+2X',\qquad J=\frac{r'}{Nr},\qquad
 P=\psi+pD,\qquad W=w-D,\qquad
 \alpha=\frac{m+H_xD+2D'}{2N^2}.
$$
Here $J$ is the wall expansion rate per spatial direction. In the gap $p=R_x/R$, $G=h_x$, $V=h_u-HG/2$, $I=pw-w_x/2$ and $\mathcal A=\psi-Lh/3$. The induced metric is
$$
 ds^2_{\rm wall}=-N^2(1+2\alpha Y)du^2+2W Y_i du\,dy^i+
 r^2[(1+2P Y)\Omega_{ij}+2hY_{ij}]dy^i dy^j .
$$
Let $U$ be the future unit normal to the cuts within the wall. Its angular components in these coordinates are $-W Y^i/(Nr^2)$. The spacelike normal from gap to receiver is $n=N(1+\alpha Y)k-U$ with $k=\partial_x$. Write the radiation density as $\mathscr R+\delta Y$, the fluid velocity as $U_{\rm f}$ with covariant angular component $v_{\rm f}Y_i$, and use the momentum variable $M=4\mathscr R v_{\rm f}$. It equals three times the physical momentum density potential.

The [reflection-symmetric Israel condition](../HDBLAST_TIDAL_BENDING_20261219/extension.md), with $K_{ab}=g(\nabla_a n,e_b)$, is
$$
 K_{ab}=(B+\mathscr R+\delta Y)\gamma_{ab}
          +4(\mathscr R+\delta Y)(U_{\rm f})_a(U_{\rm f})_b,
 \qquad \mathrm{tr}_\gamma K=4B .
$$
In particular $Np-J=B+\mathscr R$ and $-N'/N^2-H_x/(2N)=3\mathscr R-B$ on the background.

## The boundary and the two evolution equations

For the spatial components take the outgoing optical form times the perturbed lapse, then subtract the rate of strain of $U$. The first form has perturbation $(\psi_x-p^2 D)Y I+G Y^i{}_j$ before multiplication. The second has perturbation
$$
 (P'/N-J\alpha)Y I+\frac{h'-W/r^2}{N}Y^i{}_j .
$$
The trace-free part of the junction therefore requires $N^2G=h'-W/r^2$. Since $h'=V+N^2G/2$, the boundary value on the returning characteristic is
$$
 \boxed{G_{\rm wall}=\frac{2}{N^2}\left[V+\frac{D-w}{r^2}\right].}       \tag{1}
$$
In implementations $V$ is obtained by a radial integral from the emitter. Endpoint data for $G$ at a single point have zero measure in this integral. With (1), the coefficient of the spatial identity gives
$$
 \delta=N(p\alpha+\psi_x-p^2D)-P'/N+J\alpha .
$$
For the mixed component use the wall-adapted coordinate $x-X-DY$. Its angular metric shift at the wall is $W$. Then $K_{Ui}=(-\alpha+w_x/2-pW)Y_i=-M Y_i$. This gives the algebraic lapse and displacement evolution
$$
 \boxed{\alpha=M-I+pD,\qquad D'=N^2\alpha-\tfrac12(m+H_xD).}            \tag{2}
$$

The density simplifies by using $\psi=\mathcal A+Lh/3$, (1) and (2),
$$
 \boxed{\delta=J(M-I)+\frac{1}{N}
 \left[N^2\mathcal A_x-\mathcal A'
       -\frac{L w}{3r^2}+\frac{p m}{2}
       +\left(\frac{L-3}{3r^2}+\frac{2\mu}{r^4}\right)D\right].}        \tag{3}
$$
Indeed $-N^2p^2-p'+pH_x/2=-1/r^2+2\mu/r^4-p r'/r$ follows from $R=e+b x$ and $H=(1+R^2-\mu/R^2)/b^2+2R_u/b$. The radial volume law gives $\mathcal A=-\nu/3+(eX/r)[(\theta+\kappa)/3-2\Sigma q+b q/(2e)]$ at the wall. Its derivative uses only background functions and the source evolution.

One may impose the time component directly. For the full lapse $\widehat N=N(1+\alpha Y)$ one has $K_{UU}=-U(\log\widehat N)-(H+mY)_x/(2\widehat N)$ with the last term evaluated on the **displaced** graph. Thus the trace condition is
$$
 \alpha'=N[(B-3\mathscr R)\alpha-3\delta]-(m_x+H_{xx}D)/2 .            \tag{4}
$$
An equivalent evolution is particularly simple at zero radiation density,
$$
 \boxed{M'=-3(r'/r)M-N(\delta+4\mathscr R\alpha).}                     \tag{5}
$$
To see this, the incident stress $T=\rho\,du^2$ has $T_{ni}=0$ for constant-$u$ cuts. The angular component of surface conservation is $(Nr^3)^{-1}(r^3 M)'/3+(\delta+4\mathscr R\alpha)/3=0$. The tension has zero divergence. Conversely, suppose (1)–(3) hold and write the difference between the actual and required second forms as $\Delta Y U_aU_b$. Its angular Codazzi projection $\nabla^a(\Delta Y U_aU_i)-\partial_i(-\Delta Y)$ is $\Delta Y_i$ at linear order because the background $U$ has zero angular acceleration. The bulk Einstein equation and (5) force this to vanish. This proves (4) for a nonconstant harmonic. The two equations are alternative ways of enforcing a single junction.

The energy projection provides a further check. With $\rho+\delta\rho\,Y$ the gap coefficient of $du^2$ in the dust stress at fixed coordinates, the wall samples $\delta\rho-3pD\rho$. The two incident streams give
$$
 \begin{aligned}
 \mathscr R'+4(r'/r)\mathscr R &= 2\rho/N,\\
 \delta'+4(r'/r)\delta+\frac43\mathscr R
 [3(\mathcal A+pD)'+L W/r^2]-\frac{NL}{3r^2}M
 &=\frac{2}{N}\,[\delta\rho-\rho(3pD+\alpha)] .
 \end{aligned}                                                      \tag{6}
$$
In particular, no evolution equation divides by $\mathscr R$. For a round first cut with unperturbed normals, $D=M=0$ initially. Then $I=\alpha=0$ and the junction fixes $D'=-m/2$. The latter can be nonzero in active affine coordinates even for a physically unperturbed initial velocity. The [front chart](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md) produces just this shift. At the corner $\psi_u=pm/2$, $G=h_u=0$, so $P'=\delta=0$.

## What observers on the wall measure

Different emission labels need not correspond to equal receiver proper time at different angles. Use freely falling observers in the induced wall metric, initially orthogonal to the first cut. Let $\tau=\int_0^u N\,du$ at background order. Set $T' = N\alpha$ with $T(0)=0$. To transform from geodesic coordinates to the emission chart use $u_{\rm old}=u-(T/N)Y$ and $y^i_{\rm old}=y^i+\Xi Y^i$, where $\Xi'=-(NT+W)/r^2$ and $\Xi(0)=0$. These choices remove the perturbed lapse and shift. They give
$$
 \begin{aligned}
 P_{\rm geo}&=P-JT,&
 h_{\rm geo}&=h+\Xi,& h_{\rm geo}'&=N^2G-NT/r^2,\\
 \delta_{\rm geo}&=\delta-\mathscr R'T/N,&
 v_{\rm geo}&=M/(4\mathscr R)+T\quad(\mathscr R>0).
 \end{aligned}
$$
The intrinsic scalar curvature of a geodesic-time spatial cut varies by
$$
 \boxed{\delta R^{(3)}_{\rm geo}=\frac{4(L-3)}{r^2}P_{\rm geo}.}
$$
Here and below scalar variations denote harmonic coefficients. The full angular Hessian in the metric is an infinitesimal relabeling on a single cut, so it does not contribute to the variation of its homogeneous scalar curvature.

For an independent probe, Gauss gives $R^{(4)}=-12+(\mathrm{tr}K)^2-K_{ab}K^{ab}-12T_{nn}$. On the background and then on the emission cuts,
$$
 R^{(4)}_0=12(B^2-1-\mathscr R^2-\rho/N^2),\qquad
 \delta R^{(4)}=-24\mathscr R\delta
       -12[\delta\rho-\rho(3pD+2\alpha)]/N^2 .
$$
Subtract $(R^{(4)}_0)'T/N$ for geodesic time on the active side. Direct intrinsic computation in that frame, with dots indicating $d/d\tau$, gives
$$
 \delta R^{(4)}_{\rm geo}=\delta R^{(3)}_{\rm geo}
 +8J(3\dot P_{\rm geo}-L\dot h_{\rm geo})
 +2(3\ddot P_{\rm geo}-L\ddot h_{\rm geo}).
$$

The induced electric Weyl tensor supplies an additional check. Write $S=N r^2 G$ for the covariant shear potential of the emission cuts and $S_{\rm geo}=S-T$ for the geodesic observers. In the emission frame the trace-free coefficients of $R^{(4)}_{UiUj}$ and the spatial contraction $\sum_k R^{(4)}_{kikj}$ are $\alpha-\dot S$ and $-P+J S$ respectively. The first follows from the strain evolution with acceleration potential $\alpha$. The second follows from the three-dimensional Ricci tensor and the quadratic strain terms in Gauss. Their half-sum gives the electric Weyl coefficient
$$
 \mathcal E_4=\tfrac12(\alpha-\dot S-P+J S)
 =\tfrac12(-\dot S_{\rm geo}-P_{\rm geo}+J S_{\rm geo}).
$$
In fact $\dot T=\alpha$, and the background electric Weyl tensor vanishes. This equality checks the clock and angular corrections together.

At first light set $r_1=r(0)$, $\chi=1/N(0)$, $f=F_1(0)$ and $s_1=2\Sigma_0(e/r_1)^3\chi^2 f$. The [initial deposition and velocity tests](../HDBLAST_UNEVEN_LAUNCH_20261219/first_light.md) are recovered as $\dot\delta_{\rm geo}(0^+)=s_1$ and $v_{\rm geo}=-\tau f/(8j_0)+O(\tau^2)$ from (5)–(6). Both $T$ and $T'$ vanish on the cut. Also $G'=0$ there, since $G$ and $h_u$ vanish along the entire leading front in the affine chart. Thus $\dot h_{\rm geo}=\ddot h_{\rm geo}=\dot P_{\rm geo}=P_{\rm geo}=0$ initially. The two curvature formulas now predict
$$
 \boxed{\delta R^{(4)}_{\rm geo}(0^+)=-6s_1,\qquad
 P_{\rm geo}=-\tfrac12 s_1\tau^2+O(\tau^3).}
$$
The intrinsic spacetime curvature has a finite jump at the idealized power step. The spatial curvature responds quadratically. These are local predictions for this absorbing wall and the specified clock. No link to sky anisotropies or an observer in our universe is assumed.

Run `python3 -I -B junction.py` for direct checks of the second form in the metric of the gap.
