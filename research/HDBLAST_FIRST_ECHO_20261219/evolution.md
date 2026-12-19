# Transport from an expanding wall back to its source

[Study overview](README.md) · [Clock and bounds](clock.md) · [Metric code](echo.py) · [Independent curvature method](curvature.md)

Consider the compact region that can influence **another outgoing emission capable of reaching the wall**. This choice keeps us away from the center of the vacuum core and from the asymptotic future of the outer boundary. All times are in units of the anti-de Sitter length, with light speed one. The angular perturbation is linear in $\epsilon Y$, with $Y$ one scalar harmonic on the unit three-sphere. The numerical normalization is a unit initial coefficient of the drive. All reported changes need the physical perturbation amplitude and the appropriate harmonic or tensor factor before comparison with a field.

## Preparation and conservation

Use $G_{AB}-6g_{AB}=6T_{AB}$ in five dimensions. The benchmark consists of a vacuum core, an emitting timelike layer with stiff equation of state, and a null-dust gap ending on a fully absorbing wall. Two identical copies of the gap meet at the receiver. The [emitter junction](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md) and [receiver junction](../HDBLAST_RECEIVER_TIDES_20261219/wall.md) are those of the earlier studies. The receiver has constant tension $9/8$ and deposited massless radiation. Its perturbative stress is either a perfect radiation fluid or the [three-moment quadrupole gas](../HDBLAST_RECEIVER_TIDES_20261219/gaswall.md). For the latter, isotropic injection and angular relaxation at rate $\Gamma$ are assumptions. No particles escape across the absorbing wall. The returning gravitational field carries no second null-dust flux.

With $e=9/5$, $A=\sqrt{1+e^2}$, $c=A/e$, $a=e/A$ and $g=3c-a$, the motionless spherical source discharges according to
$$
 \Sigma(0)=\frac{A-\sqrt{A^2-8/e^2}}{2e},\quad
 j=g-8\Sigma,\quad \dot\Sigma=-j\Sigma,\quad
 b=A-2e\Sigma,\quad \mu=e^2(A^2-b^2).
$$
Thus $\dot\mu=-4e^3 b\Sigma j$ as the spherical flux leaves. The wall's comoving radiation yield satisfies $d(r^4\mathscr R)/du=2e^3 b\Sigma j/(\mathcal B+H_{\rm w})$, where $\mathcal B=9/8+\mathscr R$ and $H_{\rm w}$ is the positive Hubble rate in the wall frame. Its radius and motion follow the junction, including the changing mass and radiation. The factor of two counts the two sources. The yield is redshift weighted, not the integrated rest energy of the emitters.

In the perturbed calculation the local power is $J=\Sigma(g-8\Sigma+F)$. Normal recoil enters the inner time component of the second form through $F-\kappa$. The energy equation is $U(\log\Sigma)=-2\theta-g+8\Sigma-F$. The expansion term includes the pressure work of the stiff material. Each harmonic has zero mean. The angle-integrated luminosity change at this order vanishes even when the power per material patch changes. There is no first-order scalar energy density assigned to the returning gravitational wave. This does not compute its second-order energy or the backreaction of that energy.

## Which data are needed?

In the gap let $u$ label an outgoing ray by the background proper time of emission. Label an incoming ray by the time $v$ at which it reaches the source. Use $U_\infty=0.789100030149146\ldots$ for the limiting outgoing label and $u_*=0.504909407025484\ldots$ for the first return. The [clock calculation](clock.md) calls the wall departure label $d$ and its arrival function $V(d)$. Here the inverse is $s(v)=V^{-1}(v)$. In [the leading-order calculation](leading.md) the ray is instead labeled by its departure.

Write $R$ for areal radius and $x=(R-e)/b$ for affine distance. The gap background and radial Jacobian are
$$
 R_u|_v=-\frac{1+R^2-\mu/R^2}{2b},\qquad R(v,v)=e,\qquad
 x_v=\frac{b(v)}{2b(u)}\exp\left[-\int_v^u\frac{R+\mu/R^3}{b}\,du'\right].
$$
In the core replace $b$ by $-A$ and $\mu$ by zero, with $x$ again increasing away from the source. There $R=\tan[\arctan e+(u-v)/(2A)]$ remains positive throughout. On the outward gap triangle, $R$ increases going backwards, $b>0$ and $\mu\ge0$. An upper bound follows from $\arctan R\le\arctan e+U_\infty/[2b(0)]<\pi/2$. The Jacobian stays positive. Numerical values outside physical triangles are only smooth extensions for quadrature.

The wall departure solves $R(s(v),v)=r_{\rm wall}(s(v))$. It is unique since $R$ decreases and $r_{\rm wall}$ increases in the first argument. Every required departure has $0\le s(v)\le0.098578$. Even the last is well before the first return. The previously solved wall thus supplies all the incident data required here. No future receiver solution is fed back to determine its own cause.

## The subtraction and the two new domains

Use $G=h_x$, the affine derivative of the full angular Hessian coefficient. The radial equations and emitter system are [equations (1)–(3) of the launch calculation](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md). The incoming evolution is $\partial_u G|_v=V_x+H_x G/2$ where $V=h_u-HG/2$. The radial system determines $V_x$ by bounded integrations, without differentiating the incoming field.

* **Reference.** Continue the launch equations on the pair of triangles $0\le u\le v\le U_\infty$ with no receiver boundary imposed. This mathematical extension gives the common history on the unaltered side of the returning front. Its value at the receiver can be nonzero.
* **Earlier strip.** Supply
  $$
    \Delta G(s(v),v)=G_{\rm wall}(s(v))-G_{\rm ref}(s(v),v)
  $$
  for $u_*\le v\le U_\infty$, both terms normalized with the emitter's affine generator. Integrate the difference towards larger $u$ until $u=u_*$. The radial integrations begin at $v=u_*$ since the inner portion has zero differences. Changes in the emitter variables are zero here. Differences in the evaluation point do not multiply any background shear.
* **Late triangles.** Continue on $u_*\le u\le v\le U_\infty$. The gap starts with the entire incoming profile at $u_*$ from the strip. The core and layer have zero initial differences. Restart the surface and radial integrals at their respective lower endpoints. The two diagonal values now give $K=e^2(G_+-G_-)/2$ and $Z=e^2(G_++G_-)/2$. Both feed back into the material state. The perturbed core is allowed to carry a wave.

On the earlier strip, $s(v')\le s(v)$ for $v'\le v$. The radial data used at each point therefore lie inside the domain. The bounded linear radial maps at fixed mode imply a successive-integral bound $(C u)^k/k!$, using zero differences below the known departure for purposes of the estimate. The [late triangle argument](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md) has the same bound with $u-u_*$. This yields uniqueness and existence for the linear system on these domains with compatible, smooth one-sided data. At first return the physical difference in $G$ starts quadratically. The curvature is continuous with a change of slope, as checked in [the front calculation](transmission.md). No impulsive source has been introduced.

The remaining metric and dust variables can be reconstructed by the radial equations. The constraints still propagate from the emitter as in the launch calculation, since the equations on each face, conservation data and characteristics are unchanged. We solve for the geometry feeding the emitter. A further solution out to the late wall, including the altered deposition there, is outside these domains.

## Numerical details and measurements

The [implementation](echo.py) uses Chebyshev–Lobatto grids, integral matrices and Picard iteration. The reference is evaluated at the wall by tensor interpolation. The early wall calculation ends at label 0.105. On the earlier strip the lower limit $s(v)$ is applied by subtracting the interpolated primitive, separately for each incoming ray. Square arrays extend through the diagonal or through the wall only to evaluate smooth quadratures. The physical domains obey the integral bounds above. All time derivatives used in residuals are spectral derivatives on a single side. The [second solver](curvature.md) instead transports curvature and uses Legendre nodes.

We compute the differences directly. Subtracting the final two powers in floating point can lose the entire gas-rate contrast at short times. For $\dot T=-q/2$, compare material ages using $q_{\rm age}=q+jT$ and report
$$
 \Delta J_{\rm age}=\Sigma[(j-8\Sigma)q_{\rm age}+F],\qquad
 \Delta J_{\rm patch}=\Delta J_{\rm age}-\nu\Sigma j .
$$
Here $q,\nu,F,T$ denote differences. A patch follows the same markers, per unit original area. Multiply by $e^3$ for its power per original solid angle. Neither quantity is the flux at the expanding receiver. A shift of first return at first order contributes no new term to a continuous, first-order returning field with zero spherical value.
