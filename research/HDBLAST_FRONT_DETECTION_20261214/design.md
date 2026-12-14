# How strongly can a compact tensor pulse start?

The previous pulse had an extremely weak edge. A different choice of the temporal and spatial profiles makes the leading power **6.5 instead of 16.5**, while keeping the applied stress continuously differentiable in space and time. This is the smallest power in the integer family below with that regularity and the original polarization calibration. The calculation supplies a fair normalization for testing it. It gives no guarantee that an instrument can locate its edge.

## The design constraint

Use the [previous compact tensor construction](../HDBLAST_COMPACT_PULSE_20261214/source.md) on the round shell, with cap radius $\rho=2/235$ and two independently specifiable integer profile powers $p_3,p_4\ge0$. Write

$$
 B_p(s)=N_p\frac{s}{\sin s}(1-s^2/\rho^2)_+^p,\qquad
 w_p(s)=\sin s\,B_p(s),\qquad
 N_p^{-1}=4\pi\rho^3 A_p(\rho),\qquad
 A_p(z)=2^p p!\,j_{p+1}(z)/z^{p+1}.
$$

Here $j_d$ is a spherical Bessel function. Each scalar profile integrates to one. Let $S_p=a^{-3}\mathcal W_p(P_+\delta_\Omega)$ denote the corresponding compact symmetric tensor seed made by the spatial sine propagator. Use the physical Cotton–York linearization $D_3=C$ and its symmetrized curl $D_4=KC$. Their outputs are transverse and traceless (TT). For nonnegative integers $m_3,m_4$ set

$$
 \Pi=\sum_{k=3,4}Q_k f_{k,m_k}D_k S_{p_k},
 \qquad f_{k,m}=\ell_{\rm AdS}^{3+k-m} W(\tau)\frac{\tau_+^m}{m!}.
$$

A zeroth power here denotes a step. $W$ is the [common cutoff](../HDBLAST_COMPACT_PULSE_20261214/README.md) equal to one through proper time $.012$ and zero from $.024$. We use $\ell_{\rm AdS}=1$ throughout the numerical calculations. The length factors keep dimensions fixed as powers change. The corresponding scalar normal drives remain $-3 f_{k,m_k}B_{p_k}/a^{3+k}$, with the $Q_k$ applied in the tensor readout. The powers of $a$ follow from spatial differentiation and proper volume.

In the **matched** family both powers in angle equal $p$, the two time powers are $m,m+1$ respectively and $Q_3=Q_4$. In the **split** example the two angle powers are 3 and 4, and both temporal factors start with a step.

### Regularity at the cap and at launch

At a regular point of the cap edge let $d=\rho-s$ denote inward angular distance. The filtered seed has a nonzero leading term proportional to $d_+^p$ times the parallel transported seed. A verification for this particular spectral filter is given below. The principal terms of $D_k$ include $k$ derivatives normal to the edge with nonzero action on the chosen transverse polarization near the measurement ray. This follows from the [Cotton and curl symbols](../HDBLAST_FIRST_SIGNAL_20261214/signal.md). Thus the following restrictions are sharp within the stated family for nonzero branches.

* If $p_k<k$, the stress contains a surface delta or its derivatives. The two principal polarizations on the chosen ray are independent, so a singularity cannot be removed by combining them. With $p_k=k$ the edge is a bounded jump. For $p_k\ge k+1$ the spatial stress is continuous. For $p_k\ge k+2$ it has a continuous first spatial derivative.
* A step in time gives a bounded stress with a jump. The stress law never differentiates the temporal drive. Its linear conservation test uses the spatial divergence and the trace, which vanish also distributionally. Continuous onset requires $m_k\ge1$ and a continuous first derivative requires $m_k\ge2$. We assume a sufficiently smooth background throughout the pulse.
* The bounded integer choices have finite integrated squared stress. Finite source norm is a calibration convention. It neither constructs the material supplying the stress nor bounds its physical energy expenditure.

## Onset power and polarization

Assume a smooth isolated transverse first branch with the uniform local retarded expansion of the [point problem](../HDBLAST_FIRST_SIGNAL_20261214/signal.md) near the edge ray. For a receiver at angle $\alpha$ put $q=\alpha-\rho>0$, let $u$ be the proper emission lag on the direct ray of length $q$ in angle, and denote the launch radius by $a_*$. Write $b$ for the tangential launch fraction at onset, $\mathcal A$ for the physical transverse screen volume per solid angle, and $P=a_* b$. Define

$$
 G_p=2^{p+1}\pi N_p p!\rho^{1-p},\qquad
 \mathcal R=\frac{3\sin q}{2\sqrt2\pi^{3/2}\sqrt{\mathcal A}\sin\alpha},
 \qquad g_j(u)=\frac{u_+^j}{\Gamma(j+1)} .
$$

In model units the leading response in the corresponding channel is

$$
 H_k=\mathcal R Q_k G_{p_k}\frac{b^k}{P^{p_k+2}}
 g_{\beta_k}(u)+O(u_+^{\beta_k+1}),\qquad
 \boxed{\beta_k=p_k+m_k+\tfrac32-k}.
$$

The channels are $H_3=H_\times$ and $H_4=H_+$. The factor $a_*^{-k}$ of the point response cancels the radius in the $k$ factors of $P$ supplied by angular differentiation.

**Derivation for the less smooth drives.** The retarded time convolution uses the distributional identity $g_{-3/2}=\partial_u g_{-1/2}$. With a step it gives the locally integrable $g_{-1/2}$, and with power $m$ it gives $g_{m-1/2}$. One can differentiate the [cap integral](../HDBLAST_COMPACT_PULSE_20261214/source.md#4-the-first-signal-from-the-edge-of-a-fixed-cap) on the weight at fixed integration angle $\gamma$. At the nearest edge $x=\gamma-q$ the weight including the angular measure is

$$
 G_p\,\frac{\sin q}{\sin\alpha}\frac{x_+^{p+1}}{(p+1)!}\,[1+O(x)] .
$$

For $p\ge k$, taking $k$ derivatives at fixed $\gamma$ gives leading factor $(-1)^k x_+^{p+1-k}/(p+1-k)!$ in place of the power and factorial. No endpoint delta occurs. The sign cancels the sign in the tensor operator. Lower derivatives give at least one extra power. Set $v=u-u(t_f,q+x)=Px+O(x^2+ux)$ at fixed reception time $t_f$. The integral of $g_{p+1-k}(v)g_{m-1/2}(u-v)$ gives $g_{\beta_k}(u)$ by the beta identity. The change of variable contributes $P^{-(p+2-k)}$. This argument avoids differentiating a singular point response as an ordinary function.

**Angular observation.** At fixed reception clock, write $\epsilon$ for the small angular distance behind the geometric front. Then $u=P\epsilon+O(\epsilon^2)$. In particular, for the matched design,

$$
 \beta=p+m-\tfrac32,\qquad
 \frac{H_+}{H_\times}\longrightarrow b.
$$

The matched minima are $2.5$ for bounded stress, $4.5$ for continuous stress and $6.5$ for continuously differentiable stress. The absolute minimum over the two independently chosen bounded integer branches is $1.5$ for both channels together. It occurs for the split example, at a price. When the two exponents agree, the limiting ratio is

$$
 \frac{Q_4G_{p_4}}{Q_3G_{p_3}}\,b\,P^{p_3-p_4}.
$$

The split powers remove all dependence on $b$ in this ratio. We choose $Q_4/Q_3=a_{\rm ref}G_3/G_4$ with $a_{\rm ref}=4.6$ in model units to give ratio $a_{\rm ref}/a_*$. The split example may help study edge placement, but gives up the original leading polarization test. None of the power laws comes with a uniform remainder near tangency.

## Equal integrated squared stress

Define the budget using the full tensor contraction in a physical orthonormal frame and proper volume,

$$
 \mathcal B=\int d\tau\,a(\tau)^3\int_{S^3}\Pi:\Pi\,d\Omega .
$$

Let $n$ be the shifted harmonic degree, $n=\ell+1$. Per curl sign, summing the squared projection of the seed at the pole gives $(n^2-4)/(10\pi^2)$ by the [tensor addition formula](../HDBLAST_ANGULAR_RESOLUTION_20261214/angular.md). The two signs cancel the cross term between $C$ and $KC$, even when the two profiles differ. Thus

$$
 \mathcal B=\sum_{k=3,4} Q_k^2\,\Phi_{p_k,k}
 \int a^{-3-2k}f_{k,m_k}^2\,d\tau,\qquad
 \Phi_{p,k}=\frac{1}{20\pi^2}
 \sum_{n=3}^\infty (n^2-4)n^{2k-4}(n^2-1)^2
 \left[\frac{A_p(n\rho)}{A_p(\rho)}\right]^2 .
$$

The leading summand scales as $n^{2k-2p-2}$ times an oscillating squared sine with nonzero average. The spatial sum converges exactly for $p>k-1/2$ in this integer family, consistent with the cap-edge regularity test.

**An exact normalization without a harmonic cutoff.** Define $L_{p,j}=\int_0^\rho |w_p^{(j)}(s)|^2ds$. The multiplier in square brackets is $4\pi I_n/n$ with $I_n=\int_0^\rho w_p(s)\sin(ns)\,ds$. Terms at $n=1,2$ vanish. Extend $w_p$ oddly and periodically, with zero on $(\rho,\pi)$. For $0\le j\le p$ its weak derivative of order $j$ is square integrable. Parseval gives $\sum_{n\ge1} n^{2j} I_n^2=(\pi/2)L_{p,j}$. Expanding $(n^2-4)(n^2-1)^2$ now gives

$$
 \boxed{\Phi_{p,k}=\frac{2\pi}{5}
 (L_{p,k}-6L_{p,k-1}+9L_{p,k-2}-4L_{p,k-3}) .}
$$

Each $L_{p,j}/N_p^2$ is $\rho^{3-2j}$ times the integral on $[0,1]$ of the squared $j$th derivative of $t(1-t^2)^p$. This is a rational polynomial calculation for the chosen $\rho$. The two temporal panels likewise have rational moments at constant radius. For a moving shell [design.py](design.py) interpolates the supplied radius versus proper time with a cubic spline and uses 48 Gauss nodes on each temporal panel. The constant-radius case checks the derivative and temporal moments by separate quadratures.

## Trade-offs in the control calculation

Take $a=a_{\rm ref}$ only for the normalization control and fix $\mathcal B=1$. A common small multiplier can subsequently scale the whole stress into the linear regime. For each profile, $n_{99}$ is the first shifted frequency at which the cumulative **full-sphere** harmonic sum contains 99% of this budget, combining the two operators with their separate temporal weights. The exact spatial denominator comes from the derivative formula. The numerator is computed numerically. The column for $n=6144$ includes all frequencies up to that value.

| Spatial powers | Time powers | Onset power | Cross share of budget | $n_{99}$ | Fraction through 6144 |
|---|---|---:|---:|---:|---:|
| 12, 12 | 6, 7 | 16.5 | 0.7045 | 1807 | >0.99999999 |
| 6, 6 | 2, 3 | 6.5 | 0.5225 | 1616 | 0.9999904 |
| 5, 5 | 1, 2 | 4.5 | 0.3973 | 2288 | 0.9995287 |
| 4, 4 | 0, 1 | 2.5 | 0.2096 | 32501 | 0.9463664 |
| 3, 4 | 0, 0 | 1.5 | 0.5500 | 37030 | 0.9396343 |

The continuously differentiable choice improves the onset power and slightly reduces $n_{99}$ relative to the previous profile. The two discontinuous choices demand much higher angular frequencies. A cutoff that captures almost all integrated stress can still erase a narrow feature or produce a false precursor. These frequencies do not set the detector bandwidth or prove that the front can be measured.

[design.csv](design.csv) also gives the two gains and a cross coefficient $D$ defined by

$$
 D=\frac{Q_3G_{p_3}a_{\rm ref}^{m_3-7/2}}{\Gamma(\beta_3+1)},\qquad
 H_\times \sim
 \mathcal R D\,b^{m_3-1/2}
 (a_*/a_{\rm ref})^{m_3-7/2}\epsilon^{\beta_3}.
$$

This separates a source coefficient from the unknown accuracy of the leading approximation at any fixed lag. Equal squared stress does not imply equal peak stress, work, radiated energy or feasibility of the source.

## Verification of the seed behavior at the edge

The seed uses the sine propagator of $L=-\widehat\nabla^2+3$ on symmetric tensors. Its leading light-cone term at unit-sphere distance $s$ is $\mathcal P\delta(t-s)/(4\pi\sin s)$, where $\mathcal P$ parallel transports the initial tensor radially. Here $t$ is an auxiliary distance variable. We give a local check so that the low-regularity profiles need no assumption about differentiating a harmonic sum through a jump.

On $0\le t\le\rho<\pi$ the cone term gives zero initial displacement and the desired point initial velocity, as follows by integrating against the area measure $\sin^2s\,d\Omega_2$. Away from the vertex, applying $\partial_t^2+L$ cancels the derivative of the delta because $\nabla_s\mathcal P=0$. The remaining delta coefficient is $(2-\widehat\nabla^2)\mathcal P/(4\pi\sin s)$. Add a tail of the form

$$
 \mathbf1_{t>s}\sum_{j=0}^J V_j(s,\omega)(t^2-s^2)^j .
$$

Along each radial geodesic the transport equations cancelling the cone delta and then successive powers are

$$
 2(\nabla_s+\cot s)V_0=-\frac{(2-\widehat\nabla^2)\mathcal P}{4\pi\sin s},\qquad
 4j(s\nabla_s+j+s\cot s)V_j=-L V_{j-1}\quad (j\ge1).
$$

The smooth solutions follow by integration from zero with integrating factors $\sin s$ and $s^j\sin s$, respectively. In normal coordinates one sees smoothness at zero by writing the integration point as a fraction of the endpoint and using smoothness of $\sin s/s$. The remaining forcing is $\mathbf1_{t>s}(t^2-s^2)^J L V_J$, of class at least $C^{J-1}$. Its correction with quiet initial data stays within the cone by finite speed. Taking $J$ arbitrarily large makes the correction as differentiable as needed by the wave energy estimate applied to powers of $L$ and spatial Sobolev embedding.

Integrating the cone term against $4\pi N_p t(1-t^2/\rho^2)^p$ gives exactly $B_p(s)\mathcal P$. The $j$th tail integral starts at order $(\rho^2-s^2)^{p+j+1}$ by the change of variable $t^2-s^2$. The smooth correction vanishes outside the cap and has zero boundary derivatives to any prescribed finite order if $J$ was chosen large enough. Thus the seed has precisely the leading edge used above, including when the fourth operator derivative produces a jump.
