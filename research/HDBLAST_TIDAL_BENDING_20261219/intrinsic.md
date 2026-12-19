# A surface equation driven by tidal curvature

[Overview](README.md) · [Normal equation](core.md) · [Exterior data](extension.md) · [Algebra checks](intrinsic.py)

Which part of the gravitational field can change the bending equation? A single combination of the core tidal field and its outward derivative drives the spatial trace of the emitter's extrinsic curvature. The tidal field itself also enters the material expansion. Both effects matter when emission depends on the local marker density.

We work to first order at **fixed angular degree** on the stationary discharging trajectory. The formulas use proper time on the background surface and keep the time dependence of its density. The core satisfies the vacuum Einstein equation with unit anti-de Sitter length. Its background Weyl tensor vanishes. Its perturbed Weyl tensor is allowed to be nonzero.

## Variables at the emitter

Use the [normal and extrinsic curvature conventions](core.md) and $R^\alpha{}_{\beta\mu\nu}=\partial_\mu\Gamma^\alpha_{\nu\beta}-\partial_\nu\Gamma^\alpha_{\mu\beta}+\cdots$. Write $K=K^-$ on the core side, $U$ for the material velocity, $n$ for the normal pointing into the gap and $D_i$ for the spatial derivative projected into the fluid rest frame. For a scalar harmonic $Y$ of degree $\ell\ge2$, set

$$
 L=\ell(\ell+2),\qquad -D^iD_iY=\lambda Y,\qquad
 \lambda=L/e^2,\qquad D=\lambda-3/e^2 .
$$

The background curvatures and useful constants are

$$
 A=\sqrt{1+e^2},\qquad a=e/A,\quad c=A/e,\quad
 K_{UU}=-a,\quad K_{ij}=c\,\delta_{ij},\quad
 d=c-a,\quad W=d(3c+a)=3/e^2+1/A^2 .
$$

In particular $cd=1/e^2$. Write $\Sigma$ for the background density in coefficients and $j=J/\Sigma=g-8\Sigma$ for the background loss rate. Let $\theta Y$ be the expansion perturbation and $\kappa Y$ the perturbation of the spatial trace of $K$. Use potentials

$$
 \delta(D_i\log\Sigma)=q D_iY,\qquad \delta K_{Ui}=b_K D_iY .
$$

The projected derivative includes the change in the rest frame. This matters because $\dot\Sigma=-J$. The density perturbation on an arbitrary time slice would depend on the clock choice. The quantities above vanish before perturbation or perturb background constants, making their first variations invariant under infinitesimal coordinate changes.

For the [advected markers](../HDBLAST_SHELL_RIPPLES_20261218/flux.md) write $\delta N=\nu Y$, $\delta z_j=y_jY$ and $\delta F=F_1Y$, with $F_1=\sum_j h_j y_j$. The unperturbed values are $N=1$ and $z_j=1/2$. Denote the linearized core Weyl tensor by $C$. Define

$$
 C_{nUnU}=E Y,\qquad C_{UnUi}=M D_iY,\qquad
 C_{nUni}=P D_iY .
$$

All three projections are invariant since the background core has zero Weyl curvature.

## The forced system

For a stiff perfect surface fluid, normal null emission and the stated luminosity law, the harmonic amplitudes obey

$$
 \begin{aligned}
 \dot q&=-2\theta+(8\Sigma+j/2)q-F_1,\\
 \dot\theta&=\lambda q/2+(3c+a)\kappa-3cF_1+E,\\
 \dot\kappa&=-\lambda b_K-d\theta,\\
 \dot b_K&=F_1-\kappa-dq/2+M,\\
 \dot\nu&=-\theta,\qquad \dot y_j=u_j(\nu/4-y_j),\qquad u_j=1/T_j .
 \end{aligned} \tag{1}
$$

These equations determine the surface variables given compatible initial values and the two tidal histories $E,M$. The histories must themselves obey bulk evolution and matching.

To derive the first row, use the acceleration $A_i=-D_i\log\Sigma/2$ and $\dot{\log\Sigma}=-2\nabla_bU^b-g+8\Sigma-F$. At first order the projected time derivative of the spatial gradient of a scalar $s$ homogeneous on the background is $D_i\dot s+A_i\dot s_0$. This gives the term $jq/2$.

The [normal balance](core.md) fixes $\delta K_{UU}=(F_1-\kappa)Y$. By Gauss, the intrinsic timelike Ricci component is

$$
 R^{(4)}_{UU}=3-C_{nUnU}+K_{UU}\operatorname{tr}_{\rm sp}K-K_{Ui}K_U{}^i .
$$

Here the last contraction is spatial. The second row follows from linearized Raychaudhuri, $\dot\theta Y=D^iA_i-\delta R^{(4)}_{UU}$. For the next two rows use Codazzi with the surface connection $\nabla$,

$$
 \nabla_a K_{bc}-\nabla_b K_{ac}=C_{c n a b}.
$$

In a spatial frame with no rotation along $U$, put $\Theta_{ij}=D_iU_j$. The $Uij$ and $UiU$ projections at first order give

$$
 \delta\dot K_{ij}=D_i(\delta K_{Uj})-d\Theta_{ij}+C_{j n U i},
 \qquad
 \delta\dot K_{Ui}=D_i(\delta K_{UU})+d A_i+C_{U n U i}.
$$

The first Weyl term has zero spatial trace. The factors $d$ arise from differentiating the moving frame. The marker rows follow by linearizing their conservation and switching laws.

Eliminate $\theta,b_K$ from the second derivative of $\kappa$. The terms in $q$ cancel, giving

$$
 \boxed{\ddot X+(W-\lambda)X=-F_1-\mathcal W/D,\qquad
 X=\kappa/D,\qquad \mathcal W=d E+\lambda M .} \tag{2}
$$

The combination $\mathcal W Y=d C_{nUnU}-D^i C_{UnUi}$ is a local curvature diagnostic. A vanishing value at one event does not require the two terms to vanish separately.

## Shear, spatial curvature and the graph variable

Let $\mathbb H_{ij}=D_iD_jY+\lambda\delta_{ij}Y/3$. Its divergence is $-2D\,D_iY/3$. The trace-free spatial curvature of the layer and the fluid shear are

$$
 \delta K_{ij}^{\rm TF}=-\frac{\kappa+3M/2}{D}\mathbb H_{ij},\qquad
 \Theta_{ij}^{\rm TF}=-\frac{\theta+3c b_K-3P/2}{D}\mathbb H_{ij}.
$$

Indeed spatial Codazzi gives $D^j\delta K_{ij}^{\rm TF}-2\kappa D_iY/3=C_{UnUi}$. The intrinsic momentum constraint gives $D^j\Theta_{ij}-D_i(\theta Y)=R^{(4)}_{Ui}=(2c b_K-P)D_iY$. Scalar motion has no vorticity at linear order. On its orthogonal spatial slices the twice-contracted Gauss equation gives

$$
 \delta R^{(3)}=(4c\kappa-2E)Y .
$$

The spatial double trace of the bulk Weyl tensor is $-2E Y$, and terms quadratic in $\Theta$ drop out. As a check, differentiating the spatial scalar curvature with strain $\Theta_{ij}$ gives $[-4\theta/e^2-2\lambda(2c b_K-P)]Y$. Equation (1) then recovers $\dot E=-\lambda P$.

In the [longitudinal coordinates](core.md), $\kappa=D\xi+3V$ and $\delta K_{ij}^{\rm TF}=-\xi\mathbb H_{ij}$. The spatial metric perturbation has conformal amplitude $\psi+c\xi$ and gives $\delta R^{(3)}=4D(\psi+c\xi)Y$. Thus

$$
 M=-2V,\qquad E=6cV-2D\psi,\qquad
 \mathcal W=-2D(V+d\psi).
$$

With unchanged AdS geometry, $V=\psi=0$, so $X=\xi$ and (2) gives the homogeneous shape operator with the material drive $-F_1$. For a tangential fluid displacement with potential $\eta$, the graph gives $b_K=-\dot\xi+d\dot\eta$ and $\theta=3c\dot\xi-\lambda\dot\eta$. Conservation gives $\nu=-3c\xi+\lambda\eta$ up to an initial marker offset. Consequently $\kappa-d\nu=\lambda(\xi-d\eta)$ for zero offset. This combination retains the tangential displacement.

## One vacuum field supplies the two histories

Use global static core time $T$, related to background emitter proper time by $t=AT$. In the unperturbed core extend the orthonormal frame by

$$
 f=1+r^2,\quad U=f^{-1/2}\partial_T,\quad n=f^{1/2}\partial_r,\quad
 a(r)=r/\sqrt f,\quad c(r)=\sqrt f/r,\quad \lambda(r)=L/r^2 .
$$

Extend the Weyl projections in this frame using the same angular harmonic. The linear vacuum divergence and cyclic Bianchi identities give

$$
 \lambda M=(n+4c)E,\qquad UE=-\lambda P,\qquad
 UP+(n+a+c)M-E=0 . \tag{3}
$$

For signs, $\nabla_U U=a n$, $\nabla_U n=aU$, $\nabla_i n=c e_i$ and the orthonormal frame is parallel along $n$. In $\nabla^B C_{B U n U}=0$ the angular divergence is $-\lambda M+3cE+cE$. The last term uses $\sum_i C_{iUiU}=-E Y$. The divergence with last three indices $n,n,U$ gives the second equation. In the cyclic derivative on $U,n,i$ with final pair $n,U$, the three terms after extracting $D_iY$ are $UP+aM$, $nM-cM$ and $-E+2cM$. The $-cM$ accounts for the radial change of the orthonormal angular gradient.

Since $n\lambda=-2c\lambda$, (3) gives $U^2E=(n+a+3c)(n+4c)E-\lambda E$. Put $\zeta=\arctan r$, $\Psi=r^{7/2}E$. The equation and the forcing at $\zeta_e=\arctan e$ become

$$
 \begin{aligned}
 \partial_T^2\Psi-\partial_\zeta^2\Psi+\mathcal V\Psi&=0,
 &\mathcal V&=\frac{L+3/4}{\sin^2\zeta}-\frac{1}{4\cos^2\zeta},\\
 A e^{7/2}\mathcal W&=(\partial_\zeta+\beta)\Psi\big|_{\zeta_e},
 &\beta&=A(c/2+d)\big|_{r=e}.
 \end{aligned} \tag{4}
$$

The regular branch behaves as $\Psi=O(r^{\ell+3/2})$. For example,

$$
 E=r^{\ell-2}(1+r^2)^{-(\ell+2)/2}\cos[(\ell+2)T]
$$

solves the core equation with $\lambda M=(\ell+2)(c-a)E$. It gives $\mathcal W=(\ell+3)dE$ at the emitter. Regularity alone therefore leaves nonzero boundary forcing possible. This example tests the core equation without imposing an exterior.

For $e=1.8$ and $\ell\ge2$ the potential is positive on this interval. Multiplication by $\Psi_T$ and regularity at the center give

$$
 \frac{d}{dT}\left[
 \frac12\int_0^{\zeta_e}(\Psi_T^2+\Psi_\zeta^2+\mathcal V\Psi^2)\,d\zeta
 +\frac{\beta}{2}\Psi_e^2\right]
 =A e^{7/2}\mathcal W\,\partial_T\Psi_e .
$$

Zero initial core data and zero Robin forcing throughout the interval force $E=M=P=0$. Zero initial data by themselves impose no condition on later Robin forcing. The [exterior matching problem](extension.md) determines whether a chosen core history can occur.

## Check against the short wavelength calculation

The [local harmonic solution](../HDBLAST_SHELL_RIPPLES_20261218/local.md) gives a second check. Use its graph amplitude $\xi_{\rm h}$ and stiff growing branch $s=k$, $Q=\sqrt2 k$. On the inner face the leading fields satisfy

$$
 (h_{tt},h_{xx},h_{xt},h_{xy})=
 \Sigma\xi_{\rm h}(-10,4,-6s/Q,6ik/Q),\quad h_{ty}=0,\quad \partial_x h=Q h .
$$

Keeping two derivatives in the linearized curvature yields

$$
 E=2\Sigma k^2\xi_{\rm h},\qquad M=2\Sigma Q\xi_{\rm h},
 \qquad P=-2\Sigma s\xi_{\rm h}
$$

at their respective leading orders. For example $R_{xtxt}=sQ h_{xt}-(s^2h_{xx}+Q^2h_{tt})/2$. With $\lambda=k^2$ the contribution $-\Sigma\mathcal W/D$ has leading term $-2\Sigma^2Q\xi_{\rm h}$, the earlier local gravitational correction. This calculation exhibits a tidal response even in a vacuum interior. It supplies no boundary waveform for a particular finite harmonic. A coupled evolution would still have to determine that waveform.
