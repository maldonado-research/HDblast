# How the metric responds to a short ripple

[Exact local checks](harmonic.py) · [Outgoing radiation](flux.md) · [Stationary vacuum comparison](vacuum.md)

A corrugated layer moves the location of the jump in the background metric derivatives. The induced metric must still agree on its two faces. Here we solve for the gravitational field needed to meet that requirement at leading order. For a layer under positive surface pressure the local calculation admits a growing bend. The predicted bend has nonzero spatial shear in the extrinsic curvature, which gives a way to test it in a coupled calculation.

## The radiating background

Use one emitter of the [surface response study](../HDBLAST_EMITTER_RESPONSE_20261218/layer.md). The core is pure five-dimensional anti-de Sitter space. Outside the emitter is outgoing Vaidya–AdS. The AdS radius is one and $\kappa_5^2=6$. In the fixed-radius solution at $r=e=1.8$, with exterior mass parameter $\mu$, define

$$
 A=\sqrt{1+e^2},\qquad D=\sqrt{1+e^2-\mu/e^2},\qquad
 \Sigma=\frac{A-D}{2e}.
$$

The total surface pressure is $p=\Sigma$. The emissivity in the layer frame and the density evolution are

$$
 J=\Sigma\left(\frac{3+2e^2}{eA}-8\Sigma\right),\qquad
 \dot\Sigma=-J .
$$

In particular **the radius is stationary while the stress changes**. Freeze the coefficients at a smooth event with $D>0$ and $\Sigma>0$. We keep $p$ in the calculation to show which signs depend on the material. A positive pressure is also required for more general stationary sources in this class, as shown in the [earlier angular test](../HDBLAST_EMITTER_RESPONSE_20261218/angular.md).

Use local orthonormal tangential coordinates $(t,y,z,w)$ with metric $\eta_{ab}=\operatorname{diag}(-1,1,1,1)$. The coordinate $x$ increases normally from core to exterior. Write $[B]=B(0+)-B(0-)$ and $\langle B\rangle$ for the arithmetic mean of the two limits. Use the same normal on both sides and $K_{ab}=e_a^\mu e_b^\nu\nabla_\mu n_\nu$. The [Israel junction condition](https://doi.org/10.1007/BF02710419) and normal force equation use

$$
 S_{ab}=\operatorname{diag}(\Sigma,p,p,p),\quad
 S=\eta^{ab}S_{ab}=-\Sigma+3p,\quad
 B_{ab}=S_{ab}-\eta_{ab}S/3,\qquad
 [K_{ab}]=-6B_{ab},\quad S^{ab}\langle K_{ab}\rangle=[T_{nn}].
$$

The two copies used at the receiving wall provide no extra factor at this emitter.

## A displacement as a distributional source

Consider an infinitesimal graph $x=\xi$ with dependence $\exp(st+iky)$. Suppress this factor and set

$$
 d_a=(s,ik,0,0),\qquad Q=\sqrt{s^2+k^2},\qquad
 M=S^{ab}d_ad_b=\Sigma s^2-pk^2,\qquad j_a=S_a{}^b d_b .
$$

We seek a local growing solution with real $s>0$ of order $k>0$, so $d^a d_a=-Q^2$. Linearization precedes the short-wavelength limit. On distances $O(1/k)$ the background coefficients vary little. For the leading metric response we retain translation and tilt of the surface distribution,

$$
 \delta T_{ab}=-S_{ab}\xi\,\delta'(x),\qquad
 \delta T_{ax}=j_a\xi\,\delta(x),\qquad
 \delta T_{xx}=0 .
 \tag{1}
$$

The first term follows from translating $\delta(x)$, and the second from the normal components of the tangents to the graph. A tilted surface has no term linear in the tilt in $T_{xx}$. Perturbations of the surface stress of size $O(\xi)$ multiplying $\delta(x)$ are one derivative lower in this counting. This assumes a regular material response without a separate bending moment or a leading singular source. The [radiation calculation](flux.md) discusses the bulk and emission terms.

The tangential divergence of (1) vanishes because the two $\delta'$ terms cancel. The normal divergence is $M\xi\,\delta(x)$. Thus the leading harmonic source requires $M=0$. This is also the principal normal force equation obtained from $-\partial_a\partial_b\xi$ in the curvature variation.

## The two faces in harmonic coordinates

Let $h_{AB}$ be the metric perturbation and $\bar h_{AB}=h_{AB}-\eta_{AB}h^C{}_C/2$, with capital indices including $x$. The frozen reduced equations and gauge condition are

$$
 (\partial_x^2-Q^2)\bar h_{AB}=-12\,\delta T_{AB},
 \qquad \partial^A\bar h_{AB}=0 .
$$

For a piecewise smooth field the singular terms in its second derivative are $[\bar h]\delta'+[\partial_x\bar h]\delta$. Hence (1) prescribes the following field and regular derivative jumps,

$$
 \begin{array}{c|cc}
 &[\bar h]&[\partial_x\bar h]\\ \hline
 ab&12 S_{ab}\xi&0\\
 ax&0&-12j_a\xi\\
 xx&0&0
 \end{array}
$$

Decay into each local half-space fixes the solution. With $E_x=\exp(-Q|x|)$,

$$
 \bar h_{ab}=6S_{ab}\xi\,\operatorname{sgn}(x)E_x,\qquad
 \bar h_{ax}=6j_a\xi E_x/Q,\qquad \bar h_{xx}=0 .
$$

The tangential harmonic conditions cancel on each side. The normal one reads $6M\xi E_x/Q=0$. Continuity of $\bar h_{xA}$ eliminates distributional gauge terms. In five dimensions the inverse trace reversal subtracts $\eta_{AB}\bar h^C{}_C/3$, giving

$$
 h_{ab}=6B_{ab}\xi\,\operatorname{sgn}(x)E_x,\qquad
 h_{ax}=\bar h_{ax},\qquad h_{xx}=-2S\xi\,\operatorname{sgn}(x)E_x .
$$

In common tangential coordinates, the perturbation of the metric pulled back to the displaced layer is $h_{ab}^{\pm}+2K_{ab}^{\pm}\xi$. Its jump is $12B_{ab}\xi+2[K_{ab}]\xi=0$. The normal component also has a consistent interpretation in a continuous background harmonic chart adapted at the event. The jumps of the contracted Christoffel symbols give $[\partial_x g_{xa}]=0$ and $[\partial_x g_{xx}]=\eta^{ab}[\partial_x g_{ab}]=2[K]=4S$. The displacement therefore cancels $[h_{xx}]=-4S\xi$ as well. A Gaussian normal chart fixes $g_{xx}=1$ and would require its own perturbation gauge.

## Mean normal force and shear

Keep the displacement Hessian and first metric derivatives in the curvature variation. Take regular one-sided derivatives before forming either a jump or a mean. These retained terms are

$$
 \begin{aligned}
 \delta K_{ab}^{\pm}\big|_{\rm kept}
 &=-d_a d_b\xi+
 \tfrac12(\partial_x h_{ab}-d_a h_{xb}-d_b h_{xa})_{0^\pm}\\
 &=-d_a d_b\xi-3\xi
 \left[Q B_{ab}+\frac{d_a j_b+d_b j_a}{Q}\right].
 \end{aligned}
 \tag{2}
$$

They coincide on the two faces. The derivative orders displayed in (2) therefore give zero jump, as required when the perturbation of the intrinsic stress is lower order. A delta function from differentiating across the interface would count the surface twice.

Since $S^{ab}B_{ab}=2\Sigma^2/3+2\Sigma p$ and $S^{ab}d_a j_b=-\Sigma^2s^2-p^2k^2$, the mean contraction divided by $\xi$ is

$$
 -M-2\Sigma^2Q+\frac{6(\Sigma-p)}Q M .
$$

Only $M=0$ satisfies the leading harmonic constraint. On that branch the metric term is **$-2\Sigma^2Q$**, one order below the bend. The expression away from $M=0$ is useful for checking signs in the reduced equations. Determining the next growth coefficient would also require the source and constraints at the next order.

There is an independent check using the tangential projection transverse to $d_a$. Put $\Pi_{ab}=\eta_{ab}+d_a d_b/Q^2$ and

$$
 S^{\rm TT}_{ab}=\Pi_a{}^c\Pi_b{}^d S_{cd}
       -\tfrac13\Pi_{ab}\Pi^{cd}S_{cd}.
$$

These are bilinear Fourier-symbol contractions, with no complex conjugation. On $M=0$ the square $S^{ab}S^{\rm TT}_{ab}=2\Sigma^2/3$. The transverse, trace-free part of the induced matching gives $[h^{\rm TT}]=12S^{\rm TT}\xi$. For decaying amplitudes its contribution to the mean curvature is $-Q[h^{\rm TT}]/4$, reproducing the same contraction. This checks the local gravitational coefficient using the projected jump.

A useful observable is the trace-free spatial part of the mean extrinsic curvature in the material rest frame. With induced metric $\gamma$ and material velocity $u$, project both indices with $\gamma_{ab}+u_a u_b$ and remove one third of the spatial trace. The background tensor vanishes by isotropy. Its first perturbation on the physical interface is consequently invariant under infinitesimal coordinate relabeling. For a ripple along $y$, (2) gives the retained $yy-zz$ difference
$$
 k^2\xi\left(1+\frac{6p}{Q}\right).
$$
The leading shear is nonzero. The component formula uses the stated harmonic displacement. A coordinate displacement by itself is gauge dependent. For example, under $h_{AB}\mapsto h_{AB}-2\partial_{(A}\zeta_{B)}$, $\xi\mapsto\xi+\zeta_x$, the metric derivative term acquires $+d_a d_b\zeta_x$ and the bend changes by the opposite amount. A gauge producing metric amplitudes of order $k\xi$ also changes which background terms must be retained.

## What this establishes

The leading local equations are compatible with $s/k=\sqrt{p/\Sigma}$, equal to one on the stiff discharging trajectory. On a sphere $k_\ell=\sqrt{\ell(\ell+2)}/e$. The short-wavelength calculation requires a scale short compared with background curvature and evolution times, and long compared with any physical layer thickness. The sign of the gravitational term in (2) opposes the compressive growth. At the same derivative order the evolving background, wave amplitude, material law and outgoing radiation can also affect the force. See the [stationary vacuum comparison](vacuum.md) for a separate test.

The decaying fields here solve a local reduced problem. Propagation of the full constraints, regularity at the center, radiation transport to the receiver and the outer boundary conditions remain to be imposed for the actual evolving geometry. The calculation does not establish a global growing mode or a finite growth factor for the radiating system.

[Yang, Bonga and Pan](https://arxiv.org/abs/2207.13754) discuss short-wave warping of gravitating membranes. [Pitre, Schneider and Poisson](https://arxiv.org/abs/2604.05980) study even-parity perturbations in a different shell geometry. The five-dimensional coefficients above follow from the displayed matching calculation. Run `python3 -I -B harmonic.py` for exact rational checks of the jumps, harmonic residual, trace reversal, derivative matching, force and shear.
