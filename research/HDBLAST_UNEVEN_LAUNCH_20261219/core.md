# The response of an initially quiet core

[Study overview](README.md) · [Surface variables and vacuum wave equation](../HDBLAST_TIDAL_BENDING_20261219/intrinsic.md)

The curvature arriving at the inner face determines a boundary condition for the gravitational field in the core. A useful distinction is between **zero initial waves** and **a core kept exactly anti-de Sitter**. The former allows a tidal response from the instant the emitter switches on.

## Converting the null curvature into boundary data

Keep one scalar harmonic of degree $\ell\ge2$ at first order. Use emitter proper time $t$, outward normal $n$, fluid velocity $U$ and null vectors $k=U+n$, $l=U-n$ with $k\cdot l=-2$. In the notation of the [surface derivation](../HDBLAST_TIDAL_BENDING_20261219/intrinsic.md),

$$
 A=\sqrt{1+e^2},\quad a=e/A,\quad c=A/e,\quad d=c-a,\quad
 L=\ell(\ell+2),\quad \lambda=L/e^2,\quad D=\lambda-3/e^2 .
$$

Let $C$ be the linearized Weyl tensor in the vacuum core. Its background value is zero. Define $E,M,P$ by $C_{nUnU}=E Y$, $C_{UnUi}=M D_iY$, $C_{nUni}=P D_iY$. Write $H_{ij}=(D_iD_jY)^{\rm TF}$, with $D_i$ the angular derivative on the radius-$e$ sphere. Denote the coefficients of $H_{ij}$ in the symmetric trace-free parts of $C_{UiUj}, C_{niUj}, C_{ninj}$ by $B,C_\times,G$. Then
$$
 \begin{aligned}
 D B &= E+\tfrac32(2c-a)M-\tfrac32\dot P,\\
 D C_\times&=\tfrac32(\dot M-dP),\\
 D G &=\tfrac12 E+\tfrac32 dM-\tfrac32\dot P .
 \end{aligned}
$$

For a derivation, call the corresponding coefficients in the inner spatial extrinsic curvature and material shear $x_K$ and $z_U$. The scalar constraints give
$$
 x_K=-(\kappa+3M/2)/D,\qquad
 z_U=-(\theta+3c b_K-3P/2)/D .
$$
The trace-free equations for fluid strain and Codazzi give
$\dot z_U=-q/2-B+a x_K$ and $\dot x_K=b_K-dz_U-C_\times$. Substituting the surface evolution equations yields the first two identities. For the third, extend the orthonormal frame by the static vacuum frame. The divergence $\nabla^A C_{A n n i}=0$ gives
$$
 0=(\dot P+aM)D_iY-D^j C_{n j n i}-c M D_iY .
$$
Here the spatial trace of $C_{n j n i}$ is $E Y$ and $D^jH_{ji}=-2D D_iY/3$. The terms proportional to $a,c$ come from differentiating the frame. Dropping them changes the finite-radius response.

Put $m=M-P$, $p=M+P$. For the coefficients $w_-$ of $C_{ki k j}$ and $y_-$ of $(C_{li k j})^{\rm TF}$ on the **core** face, this gives
$$
 \boxed{ w_-=B+2C_\times+G
 =\frac{3}{2D}\big[E+(3c-2a)M-2dP+2\dot m\big],\qquad
 y_-=B-G=\frac{E+3cM}{2D}. }
$$
Thus the boundary evolution is
$$
 \dot m=\frac D3 w_- -\frac E2-\frac{5c-4a}{4}m-\frac c4p,\qquad
 \dot E=\frac{\lambda}{2}(m-p).
 \tag{1}
$$
The second equation is the vacuum identity $\dot E=-\lambda P$.

## The second characteristic comes from the core

Use static time $T$ and $\zeta=\arctan r$. Set $t=AT$, $x=A(\zeta-\arctan e)\le0$, and $H(t,x)=(r/e)^{7/2}E(t,r)$. The scalar $H$ here is the wave amplitude. Its boundary value is $E(t)$. The vacuum equation and radial constraint give
$$
 H_{tt}-H_{xx}+V(x)H=0,\qquad
 V(x)=\frac{1}{A^2}
 \left(\frac{L+3/4}{\sin^2\zeta}-\frac{1}{4\cos^2\zeta}\right),
 \qquad H_x(t,0)=\lambda M-\frac c2 E .
$$
With zero initial field and time derivative, integrate
$(\partial_t+\partial_x)(H_x-H_t)=V H$ from $(0,-t)$ to $(t,0)$. Before this ray reaches the center on tracing back,
$$
 \boxed{\lambda p(t)=\frac c2 E(t)+
 \int_0^t V(s-t)H(s,s-t)\,ds.} \tag{2}
$$
This relation retains scattering by the core potential. Imposing $M=-P$ throughout would omit both terms on the right.

For small $t$ the integral is $O(t\sup_{s\le t}|E(s)|)$. Indeed, in the causal triangle the free Dirichlet wave is $E(t+x)$ extended by zero ahead of its front. The correction is the retarded wave integral of $-V H$ with odd reflection at $x=0$. Its supremum is bounded by $t^2\sup|V|\sup|H|/2$ there. The potential is bounded on this short triangle. Equations (1) and (2) therefore determine the first nonzero coefficients from $w_-$ alone.

## Leading effect on the bend

Write $T_i=t^i/i!$. Suppose the marker drive has leading term $f T_j$, and matching requires $w_-=-30\Sigma_0 f T_{j+2}+O(t^{j+3})$, where $\Sigma_0$ is the initial surface density. For zero initial perturbations of the geometry, fluid motion and core wave, (1)–(2) yield
$$
 \begin{aligned}
 m&=-10D\Sigma_0 f T_{j+3}+O(t^{j+4}),\qquad p=O(t^{j+4}),\\
 E&=-5\lambda D\Sigma_0 f T_{j+4}+O(t^{j+5}),\\
 dE+\lambda M&=-5\lambda D\Sigma_0 f T_{j+3}+O(t^{j+4}).
 \end{aligned}
$$
For example, the integral equations give $m=O(t^{j+3})$ and $E,p=O(t^{j+4})$ by integrating once for $m$ and again for $E$, absorbing the bounded lower-order terms for small $t$. Substitution gives the displayed coefficients.

Let $X_0$ solve the surface and marker equations for identical initial data with the core Weyl terms suppressed. Since $X=\kappa/D$ satisfies $\ddot X+(d(3c+a)-\lambda)X=-F_1-(dE+\lambda M)/D$,
$$
 \boxed{ X-X_0=5\lambda\Sigma_0 f T_{j+5}+O(t^{j+6}). }
$$
Indeed the difference in $\theta$ starts at order $t^{j+5}$ from $E$ and $\kappa$, then the marker density and fractions each require another integration. Their feedback cannot affect this leading difference. For a positive initial drive the correction opposes the leading negative $X_0$. This is a short-time comparison for a fixed harmonic. The comparison history $X_0$ need not satisfy the exterior launch conditions, and the calculation gives no late-time stability criterion.
