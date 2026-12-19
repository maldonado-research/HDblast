# Propagating curvature through the radiating gap

[Study overview](README.md) · [Core response](core.md) · [Jump calculation](../HDBLAST_TIDAL_BENDING_20261219/extension.md)

Why does the leading tide go into the core? For a smooth scalar perturbation of the initial emissivity, the exterior tidal contraction with the **outgoing** null vector starts one power of time later than its jump at the emitter. This follows from the characteristic equations with null dust. The result uses fixed harmonic degree $\ell\ge2$, normal emission, a round launch cut and spherical vacuum ahead of a regular front.

## A frame tied to the dust

Let $k$ be the affinely parametrized outgoing null geodesic velocity of the dust, initially $U+n$ on the emitter. Set $l=U-n$ there, so $k\cdot l=-2$. Parallel transport $l$ and the orthonormal angular frame $e_i$ along $k$. Work before any crossing of rays. Use $D_i$ for the angular derivative on a background sphere of radius $r$, $H_{ij}=(D_iD_jY)^{\rm TF}$ and $D(r)=(\ell(\ell+2)-3)/r^2$. The divergence of $H_{ij}$ is $-2D(r)D_iY/3$. Angular indices are contracted in the orthonormal frame. All two-index projections onto $H_{ij}$ below take the symmetric trace-free part.

On the outgoing Vaidya background write $f=1+r^2-\mu(t)/r^2$ and $B(t)=\sqrt{f(t,e)}$. Label outgoing rays by emitter proper time $t$. The radial metric is $-f\,dt^2/B^2-2\,dt\,dr/B$, giving
$$
 k=B\partial_r,\qquad l=2\partial_t-(f/B)\partial_r,\qquad
 b=B/r,\qquad b_l=-f/(Br),\qquad
 \eta=(2\dot B+\partial_r f)/B .
$$
Here $b,b_l$ are the background angular expansion rates per direction of $k,l$ and $\nabla_l k=\eta k$ on the background. Define $\mathcal M=\mu/r^4$. For scalar perturbations let
$$
 \begin{aligned}
 g(\nabla_i k,e_j)^{\rm TF}&=\sigma H_{ij},&
 R_{lkki}&=v D_iY,\\
 R_{kikj}&=w H_{ij},&
 (R_{likj})^{\rm TF}&=y H_{ij}.
 \end{aligned}
$$
The definitions denote first-order amplitudes. These components vanish on the background after the indicated projections, and $R_{kikj}$ is trace-free even in the dust because $\mathrm{Ric}_{kk}=0$. The perturbation of the frame is included. The density $\rho$ is defined by $\mathrm{Ric}=-4g+6\rho\, k^\flat\otimes k^\flat$.

## Characteristic equations

The linear transport system is
$$
 \begin{aligned}
 k\sigma &= -w,\\
 kv &= -4b v +\tfrac43 D(r) w,\\
 ky &= v/4-(b y+b_l w)/2-2\mathcal M\sigma,\\
 lw &= (2\eta+b_l/2)w-\tfrac32 b y-\tfrac34 v+6\mathcal M\sigma.
 \end{aligned} \tag{1}
$$
The first three equations propagate away from the emitter. The last runs in the other null direction. Only $w$ needs data from the leading front. It is zero there because the $C^1$ gap metric has common tangential curvature and the outgoing generator and screen give a vanishing trace-free contraction on the spherical vacuum side. A jump in the opposite contraction $R_{lilj}$ is not ruled out by this argument.

**Derivation.** Write $B^k_{ij}=g(\nabla_i k,e_j)$ and similarly $B^l$. The optical equation $kB^k=-(B^k)^2-R_{kikj}$ gives the first row because $kH_{ij}=-2bH_{ij}$ at background order. The scalar sector has no antisymmetric screen tensor. By angular symmetry and $\mathrm{Ric}_{ki}=0$,
$$
 R_{kjhi}=\tfrac14 v(D_hY\,\delta_{ij}-D_iY\,\delta_{hj}).
$$
Indeed the scalar form has just one coefficient, and $\sum_h R_{khhi}=-R_{lkki}/2$. The contracted Bianchi identities $\nabla^A R_{Akki}=0$ and $\nabla^A R_{Aikj}=0$ hold because the relevant derivatives of $6\rho\, k^\flat\otimes k^\flat$ vanish in this frame. For instance $(\nabla_i\mathrm{Ric})_{kj}=0$ uses $g(\nabla_i k,k)=0$. Thus angular gradients of the dust intensity do not enter (1) directly.

For the vector equation use $\nabla_k R_{lkki}=2\sum_h(\nabla_h R)_{hkki}$. The angular derivative contributes $-D^h(wH_{hi})$ to the sum. Frame derivatives give $-5b v D_iY/2$ from the three nonzero contributions $-3b/2,-b/2,-b/2$ multiplying $R_{lkki}$. Since $k(D_iY)=-bD_iY$, this yields the second row.

For the last two equations set
$$
 \mathcal A_{ij}=\sum_h(\nabla_h R)_{hi k j},\qquad
 \mathcal C_{ij}=(\nabla_i R)_{lk k j}.
$$
After symmetric trace-free projection, cyclic and contracted Bianchi give
$$
 (\nabla_k R)_{li k j}=\mathcal A_{ij}+\tfrac12\mathcal C_{ij},
 \qquad
 (\nabla_l R)_{ki k j}=\mathcal A_{ij}-\tfrac12\mathcal C_{ij}.
$$
In the angular derivatives use
$\nabla_i k=\omega_i k+B^k_{ih} e_h$,
$\nabla_i l=-\omega_i l+B^l_{ih} e_h$ and the normal part
$(\nabla_i e_h)_\perp=(B^l_{ih}k+B^k_{ih}l)/2$.
The normal connection $\omega_i$ vanishes on the background and multiplies components with zero background value here. The needed background curvatures are
$$
 R_{hi m j}=K_s(\delta_{hm}\delta_{ij}-\delta_{hj}\delta_{im}),
 \quad R_{li k j}=K_m \delta_{ij},\quad R_{lk k l}=K_n,\qquad
 (K_s,K_m,K_n)=(-1+\mathcal M,2+2\mathcal M,-4+12\mathcal M).
$$
Taking coefficients of $H_{ij}$, one obtains
$$
 \begin{aligned}
 \mathcal A^{\rm TF}&\ \longleftrightarrow\
 -v/4-b_l w-2b y+(K_s+K_m/2)\sigma,\\
 \mathcal C^{\rm TF}&\ \longleftrightarrow\
 v+b_l w-b y-(K_m+K_n/2)\sigma .
 \end{aligned}
$$
For example, the $B^k$ terms in $\mathcal A$ contribute $-3b y/2$ from the first slot, $b y/2+K_m\sigma/2$ from the second and $-b y+K_s\sigma$ from the third. Here $\sum_h R_{hi h j}^{\rm TF}=yH_{ij}$ by the angular Ricci equation. The fourth slot has no symmetric trace-free $B^k$ contribution. On the left sides the coefficients are $ky-2b y$ and $lw-(2\eta+2b_l)w$. This proves (1). The factors from differentiating the angular harmonics matter even in pure anti-de Sitter space.

## Matching and leading powers

Use the [core variables](core.md) and let $x_K,z_U$ denote the scalar coefficients of the inner spatial trace-free extrinsic curvature and the fluid shear. Let $q$ be the potential of the rest-frame gradient of $\log\Sigma$ and $b_K$ that of $K^-_{Ui}$. The boundary conditions at $r=e$ are
$$
 \sigma=x_K+z_U,\qquad
 v=2(M-P)+8\Sigma(b_K+q),\qquad
 y=y_-+2\Sigma x_K,\qquad
 w=w_-+\Sigma(18x_K+24z_U).
 \tag{2}
$$
The optical condition follows by differentiating $U+n$ along the material screen. The vector condition follows from the $Uijk$ and $nijk$ curvature jumps. The other two are the spatial and null trace-free jumps. These [Gauss and Codazzi calculations](../HDBLAST_TIDAL_BENDING_20261219/extension.md) apply to differences even with a perturbed vacuum core because the induced geometry is common.

Write $T_i=t^i/i!$ and take $F_1=f_j T_j+O(t^{j+1})$ as the first nonzero marker drive. Start with unperturbed geometry, density, velocity and core waves. For sufficiently smooth one-sided solutions, the surface equations and (1)–(2) imply
$$
 \begin{aligned}
 x_K &=f_j T_{j+2}+O(t^{j+3}),\qquad
 z_U =\tfrac12 f_j T_{j+2}+O(t^{j+3}),\\
 b_K+q&=(5c-4\Sigma_0) f_j T_{j+2}+O(t^{j+3}).
 \end{aligned}
$$
Here $\Sigma_0$ is the initial emitter density. To see the order counting, on a shrinking characteristic triangle each integration in (1) gains a power of its time extent. A boundary $w_-$ of order $t^i$ gives $M,P=O(t^{i+1})$, $E=O(t^{i+2})$ by the [quiet core equations](core.md). In the surface system $q,b_K,\theta$ are driven at first integration order by $-F_1,F_1,-3cF_1$. These cancel at that order in $b_K+q$ and $\theta+3c b_K$. Thus the direct terms in $\sigma,v,y$ and $w-w_-$ are $O(t^{j+2})$ and those due to $w_-$ are $O(t^{i+1})$. Integrating $lw$ from zero and using (2) improves $w_-$ to $O(t^{\min(j+2,i+1)})$. Starting with bounded fields and iterating gives $w_-=O(t^{j+2})$ and $w=O(t^{j+3})$. Substitution now gives the displayed coefficients. In particular $\dot b_K+\dot q=-\kappa-2\theta+(8\Sigma+J/(2\Sigma)-d/2)q+M$ fixes the sign of the vector term.

At leading order $\sigma,v,y$ equal their wall values on each outgoing ray,
$$
 (\sigma,v,y)=
 \big(\tfrac32,\,8\Sigma_0(5c-4\Sigma_0),\,2\Sigma_0\big)
 f_j T_{j+2}+O(t_{\rm end}^{j+3}),
$$
where $t_{\rm end}$ is the wall time bounding the triangle. With $b_0=c-2\Sigma_0$ and $\mathcal M_0=4\Sigma_0(c-\Sigma_0)$ the source in the last row of (1) reduces to $3\Sigma_0 b_0 f_j T_{j+2}$ at this order. Along $l$ the time label advances at rate two. Consequently the two contractions at the emitter are
$$
 \boxed{
 w(t,e)=\tfrac32\Sigma_0 b_0 f_j T_{j+3}+O(t^{j+4}),\qquad
 w_-=-30\Sigma_0 f_j T_{j+2}+O(t^{j+3}).}
$$
The distinct leading powers exclude a core kept exactly anti-de Sitter under these conditions for $f_j\ne0$. They do not preclude a vacuum core with gravitational waves. Equation (1) is a necessary curvature system. A spacetime reconstruction must also satisfy the remaining Einstein equations, junction conditions and dust transport.


## An independent two-sided calculation

[The curvature program](curvature.py) evolves (1) in the gap and a vacuum version of (1) in the core. It uses no metric perturbation arrays or core wave potential. In the static core frame $\nabla_k k=a(r) k$, $\nabla_l k=a(r) k$ and $\nabla_k l=-a(r) l$. The two $k$ factors and one $l$ factor in $R_{lkki}$ give a net $+a(r)v$ term in the $kv$ equation. There is no such term for $ky$. Use $b=-b_l=c(r)$, $\eta=a(r)$ and $\mathcal M=0$. The core optical shear decouples. On the emitter, $v_{\rm core}=2(M-P)$ and $y_-=(E+3cM)/(2D)$ determine $M,P$ together with $\dot E=-\lambda P$.

Let $s$ be the return time on the emitter for the opposite family of rays. In both regions the physical triangle has $0\le t\le s$. In the gap $l=2\partial_t|_s$ and $k=(B/\partial_s r)\partial_s|_t$. Solve $\partial_t r=-f/(2B)$ **backwards** from $r(s,s)=e$. This reverses the limits in the radius integral. In the core the clock at a point is $(t+s)/2$ and the [optical coordinate](core.md) is $x=(t-s)/2$. There $k=2A\partial_t|_s/\sqrt{1+r^2}$ and $l=2A\partial_s|_t/\sqrt{1+r^2}$. Thus $k$ carries $v,y$ toward the wall from zero data on the inward front and $l$ carries $w_-$ from the wall toward smaller radii. The integration direction relative to the wall interchanges between the two regions.

The program uses Legendre–Gauss–Lobatto interpolation with 13 and 21 nodes in each time label. It continues the smooth equations across the diagonal for quadrature on a square. Only the causal triangle has physical meaning. It compares the interpolated coarse traces against the finer grid, tests launch derivatives, checks eight final amplitudes against rounded outputs of the metric calculation, and re-integrates to either side of two sign changes. Grid agreement measures numerical consistency. It supplies no rigorous error bound or full metric reconstruction.
