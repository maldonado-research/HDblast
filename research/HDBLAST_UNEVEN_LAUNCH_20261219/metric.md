# The first light front constrains emission before a signal can return

**Result.** A round launch into an undisturbed spherical gap cannot sustain any scalar perturbation of the net marker drive $F_1$ of degree $\ell\ge2$ while the core remains exactly anti-de Sitter. This holds in the part of the linear solution whose incoming characteristics still start on the undisturbed front. Even a continuous drive with all its initial derivatives zero is covered. The proof uses the gap metric and an incoming characteristic estimate. The [curvature calculation](curvature.md) provides an independent check at the first nontrivial derivative.

We keep the [regular launch assumptions](../HDBLAST_TIDAL_BENDING_20261219/extension.md), with a smooth enough active region and one-sided limits for the characteristic equations below. In particular assume classical solutions with a regular affine chart through the one-sided corner, continuous optical curvature with differentiable transport in the interior, no caustics, and timelike emission with positive density. Work on compact characteristic triangles with smooth background coefficients. A finite jump in power is allowed. No analytic continuation across the switch is assumed.

## Affine rays and the metric

Use the [intrinsic variables](../HDBLAST_TIDAL_BENDING_20261219/intrinsic.md), in particular $e=9/5$, $A=\sqrt{1+e^2}$, $a=e/A$, $c=A/e$, $d=c-a$, $L=\ell(\ell+2)$, $\lambda=L/e^2$, $D=\lambda-3/e^2$. The following gap equations allow an evolving vacuum core. Choose cuts orthogonal to the surface fluid and carry comoving angles along its flow. This is possible at linear scalar order since the vorticity vanishes. Write $u$ for the cut time, equal to proper time on the background emitter. The tangential Euler equation gives lapse $N=1-qY/2$, with the purely temporal normalization fixed. This lapse differs from the advected marker density.

Launch orthogonal null rays with affine coordinate $x$ from the emitter $x=0$. Transport the angles along each ray. The affine vector $k=\partial_x$ starts as $(U+n)/N$, so $k\cdot\partial_u=-1$ and $k\cdot\partial_i=0$. These inner products stay constant by the geodesic equation and commutation of coordinate vectors. Let $\Omega$ be the unit three-sphere metric, $Y_i=\bar D_iY$, $Y_{ij}=\bar D_i\bar D_jY$ its **full** Hessian, $\bar D^2Y=-LY$. The scalar metric to first order is
$$
 ds^2=-(H+mY)du^2-2du\,dx+2wY_i\,du\,dy^i+
 R^2\big[(1+2\psi Y)\Omega_{ij}+2hY_{ij}\big]dy^i dy^j.
$$
The background functions are
$$
 \begin{aligned}
 b&=A-2e\Sigma,\quad \mu=e^2(A^2-b^2),\quad R=e+b x,\quad
 p=R_x/R,\quad s=R_u/R,\quad p_0=b/e,\\
 H&=(1+R^2-\mu/R^2)/b^2+2R_u/b .
 \end{aligned}
$$
Indeed the spherical outgoing Vaidya time has differential $du/b$ and $H(u,0)=1$. Here $b$ is independent of the mixed curvature potential $b_K$. The metric variable $\psi$ is in the gap. Subscripts $u,x$ are partial derivatives holding the other coordinate fixed.

## Einstein equations in the gap

Write $\mathcal A=\psi-Lh/3$, $B=3s-3Hp-H_x$. For the single null stream $T=\rho\,k^\flat\otimes k^\flat$, only $T_{uu}$ is nonzero. The $xx$, $xi$, trace-free angular and $ux$ projections of $\operatorname{Ric}+4g=6T$ give
$$
 \begin{aligned}
 (\partial_x+2p)\mathcal A_x&=0,\\
 (\partial_x+3p)(pw-w_x/2)&=2(\psi_x-h_x),\\
 2h_{ux}-Hh_{xx}+3p h_u+B h_x&=(w_x+pw+\psi)/R^2,\\
 m_{xx}+3p m_x&=Lw_x/R^2+6\mathcal A_{ux}
                  +(6s-3H_x)\mathcal A_x+6p\mathcal A_u .
 \end{aligned} \tag{1}
$$

Here are details of the projection. The angular volume factor varies by $3\mathcal A Y$, and the affine optical matrix is $p I+\psi_xY I+h_xY^i{}_j$, with unit-sphere index raising on the Hessian. Its trace equation gives the first row. In $\delta\Gamma^x{}_{xi}$ the coefficient of $Y_i$ is $pw-w_x/2$. Combining the radial derivative and volume term gives the left side of the second row. The angular divergence of the perturbed optical matrix minus the angular derivative of its trace gives $-2\psi_x+2h_x$, using $\bar D^jY_{ij}=(2-L)Y_i$.

For the angular equation, the coefficients of $Y_{ij}^{\rm TF}$ in $\delta\Gamma^u{}_{ij}$ and $\delta\Gamma^x{}_{ij}$ are
$$
 T_0=R^2(h_x+2ph),\qquad X_0=R^2(h_u+2sh)-H T_0-w .
$$
The trace-free angular Ricci coefficient before adding $4g$ is
$$
 (\partial_u+s)T_0+(\partial_x+p)X_0
 -2R^2[p h_u+(s-Hp)h_x]+4h-\psi .
$$
The last two terms are the perturbation of the intrinsic angular Ricci tensor from a sphere relabeling and a conformal perturbation. The angular connection shift $-pwY^k\Omega_{ij}$ contributes only trace to its angular divergence, with its contracted connection canceled by the orbit terms in the full volume derivative. Subtracting $2h$ times the background angular Ricci coefficient removes the undifferentiated $h$, giving the third row. For the final row the $ux$ connection perturbations are $\delta\Gamma^x{}_{ux}=m_x Y/2$, $\delta\Gamma^i{}_{ux}=w_xY^i/(2R^2)$. The trace derivative and angular connection products in $\delta\operatorname{Ric}_{ux}$ contribute $-3\mathcal A_{ux}+(3H_x/2-3s)\mathcal A_x-3p\mathcal A_u$.

Dust conservation gives $\partial_x(\rho\sqrt{\det g_{ij}})=0$, with $\rho|_0=JN^2$. Consequently, writing $j=3c-a-8\Sigma$,
$$
 \rho=\Sigma(e/R)^3\left[j+
 \big(F_1-8\Sigma q-3j(\mathcal A-\mathcal A|_0)\big)Y\right].
$$
The proof of vanishing drive uses necessary equations only. No sufficiency of this subset of Einstein equations is presumed.

## Surface and launch data

Use $K,Z$ for the trace-free spatial curvature of the inner face and fluid shear, respectively, as coefficients of $Y_{ij}^{\rm TF}$ with two covariant angular indices. Use $P$ for the core Weyl potential $C_{nUni}=P Y_i$. Then
$$
 K=-(\kappa+3M/2)/D,\qquad
 Z=-(\theta+3c b_K-3P/2)/D .
$$
On $x=0$ the surface relations are
$$
 \begin{aligned}
 h_u&=Z/e^2,\qquad &\psi_u&=(\theta+\lambda Z)/3,\\
 h_x&=(K+Z)/e^2,\qquad &\psi_x&=(\kappa+\theta+\lambda(K+Z))/3-2\Sigma q+p_0q/2,\\
 w&=0,\qquad &w_x&=2b_K-q,\\
 m&=-q,\qquad &m_x&=-2(F_1-\kappa-10\Sigma q)-(a+10\Sigma)q+\dot q .
 \end{aligned} \tag{2}
$$
The first two rows follow by tracing and taking trace-free parts of the induced strain and the optical matrix $(K^+_{ij}+\Theta_{ij})/N$. The spatial Israel jump is $-2\Sigma$ times the metric. The remaining conditions follow from $n=Nk-U$, $K^+_{Ui}=-\partial_i\log N+w_xY_i/2$ and $K^+_{UU}=-N_u/N^2-(H+mY)_x/(2N)$. With vanishing initial data for geometry and flow one has $\psi|_0=(c\kappa-E/2)/D$ and $h|_0=(\nu+3\psi|_0)/L$ for initially unperturbed marker density. Here $|_0$ means evaluation at the emitter. These follow from the intrinsic scalar curvature and the volume law.

Use the round cut with unperturbed normals, as required in the unchanged-core case by the [launch test](../HDBLAST_TIDAL_BENDING_20261219/extension.md). Fix the initial angles by the spherical vacuum. Its affinely normalized outgoing generators and the induced front metric give $h(0,x)=\psi(0,x)=0$. Thus also $w(0,x)=0$ from (1) and (2). This condition uses the shared connection and angular geometry at the front. The adapted chart need only be regular on the active side. One should not impose vanishing $m_x$ at the corner in this gauge.

## Incoming optical curvature

Define $C=h_{xx}+2p h_x$. The affine optical equation gives $(R_{xixj})^{\rm TF}=-R^2 C Y_{ij}^{\rm TF}$. In particular $C(0,x)=0$. The operator $2\partial_u-H\partial_x$ runs along the incoming radial light rays of the background. Applying $\partial_x+p$ to the third row of (1), using the second row to eliminate $w_{xx}$ and the third to eliminate $h_{ux}$, gives
$$
 \begin{aligned}
 2 C_u-H C_x+B_1 C+B_2 h_x
 &=\tfrac32 p^2 h_u+
 R^{-2}\!\left[4h_x-3\psi_x+\tfrac32(p^2w-p\psi-pw_x)\right],\\
 B_1&=B-H_x+3pH/2,\\
 B_2&=B_x+pB/2-4p_u+2H p_x-2p B_1 .
 \end{aligned} \tag{3}
$$
This calculation uses $p_x=-p^2$. At the emitter, trace-free contraction with $U+n$ is unchanged at first order by the normalization $N$, since the background trace-free part vanishes. For **exactly AdS** inside, the [junction identity](../HDBLAST_TIDAL_BENDING_20261219/extension.md) requires
$$
 -e^2 C(u,0)=\Sigma(-18\xi+24V),                                    \tag{4}
$$
where $\xi$ is the proper core displacement and $V$ the tangential velocity potential, so $K=-\xi$, $Z=V$. A vacuum core with a nonzero gravitational perturbation changes (4).

## Why the drive must vanish

Assume the core stays exactly AdS. Put $v=\dot\xi$, $r_q=8\Sigma+j/2$, $f_q=r_q-6c$, $W=d(3c+a)$. The projected density variable $q$ in (2) includes a rest-frame correction to the density perturbation in static graph time. The intrinsic equations give
$$
 \dot v=(\lambda-W)\xi-F_1,\qquad
 \dot q=2\lambda V-6cv+r_q q-F_1,\qquad
 \dot V=-q/2-a\xi .
$$
All four fields $\xi,v,q,V$ start at zero. In the combinations
$$
 Q=q-v-f_q\xi,\qquad T=V+\xi/2
$$
both the unknown drive and $v$ cancel from the evolution,
$$
 \dot Q=r_q Q+2\lambda T+(r_q f_q-2\lambda+W-\dot f_q)\xi,\qquad
 \dot T=-Q/2-(a+f_q/2)\xi .
$$
For an interval of length $t$ from launch this implies
$\|Q\|+\|T\|\le C_* t\|\xi\|$ in sup norm, with bounded constants on a fixed compact time interval. Constants denoted by $C_*$ may increase from line to line.

**Removing the speed from the incoming equation.** On a fixed outgoing ray let $S=R/e=1+p_0 x$. Reconstruct $h_x$ from $C$, then $\psi_x,\psi,w,w_x$ from the first two rows of (1), and $h_u$ from the third as a radial equation. Keep only the terms proportional to the instantaneous $v$ in the surface data, holding $\xi,Q,T,C$ fixed. By (2) and $b_K=-v+dV$, these terms at $x=0$ are
$$
 h_x^{(v)}=h_u^{(v)}=\psi^{(v)}=w^{(v)}=0,\qquad
 \psi_x^{(v)}=3p_0 v/2,\qquad w_x^{(v)}=-3v .
$$
The resulting contributions on the ray are exactly
$$
 h_x^{(v)}=0,\quad
 \psi^{(v)}=\frac{3p_0vx}{2S},\quad
 w^{(v)}=-3vx(1+p_0x/2),\quad
 (h_u)^{(v)}=-\frac{3vx}{2e^2S} .
$$
These are coefficients in a reconstruction at fixed $u$. The fields $h_x$ and $h_u$ are reconstructed separately and their speed contributions need not be derivatives of a common function. Substitution in the bracket in (3) gives $9p_0v(1-1/S)/4$, which cancels $3p^2(h_u)^{(v)}/2$ after division by $R^2$. Thus (3) has **no instantaneous speed term anywhere on the ray**.

**Closing the estimate.** Take the characteristic triangle bounded by the emitter, the launch front and the incoming ray reaching the emitter at time $t$. All radial integrations from the emitter to points in this triangle stay inside it. Let $\|C\|$ denote the sup norm there. After removing the speed contribution, the radial reconstruction above is a sequence of first-order linear equations with bounded coefficients over bounded radial intervals. In particular $h_{xx}=C-2p h_x$ requires no derivatives of $C$. The absolute value of $2C_u-H C_x$ is consequently bounded by
$C_*(\|C\|+\|\xi\|+\|Q\|+\|T\|)$. Integrating from the zero front along incoming rays gives
$$
 \|C\|\le C_*t(\|C\|+\|\xi\|).
$$
But (4) has right side $\Sigma(-30\xi+24T)$. Since $\Sigma$ is bounded away from zero on the compact interval,
$$
 \|\xi\|\le C_*\|C\|+C_*t\|\xi\|.
$$
Together these estimates force $\xi=C=0$ for sufficiently short time. The same argument applies on successive time strips of a fixed compact triangle, since the earlier strip supplies zero values of $C$ all along its upper outgoing ray. Hence $F_1=0$ by the shape equation, throughout this domain.

For a smooth drive with first nonzero Taylor coefficient $F_1=f u^m+o(u^m)$, the contradiction can also be read directly. One has $\xi=-fu^{m+2}/[(m+1)(m+2)]+o(u^{m+2})$, $T=O(u^{m+3})$, and (3) gives $C=O(u^{m+3})$ on shrinking triangles. Equation (4) instead requires a nonzero term at order $m+2$. In particular an immediate perturbation would demand a second derivative $30\Sigma(0) F_1(0)$ of $-e^2C$ at launch.

With initially uniform advected density, $\nu=0$ follows from the vanishing expansion. A finite collection of markers then has $F_1=\sum_i h_i y_i(0)\exp(-u/T_i)$, where $h_i$ are the marker gains. Distinct exponentials are independent by the Vandermonde determinant. Each group with a common response time must have zero weighted initial sum. Compensating marker perturbations with the same response time can remain invisible. The result rules out a net drive only under the stated preparation. It places no such restriction on a perturbed gravitational interior or incoming data from outside the triangle.

[Exact metric checks](metric.py) use a sphere chart and the full coordinate Riemann tensor with rational Taylor coefficients. Run `python3 -I -B metric.py`. The checks cover the projections and speed cancellation. Global existence remains open.
