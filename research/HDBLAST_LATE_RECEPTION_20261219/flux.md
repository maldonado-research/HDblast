# What sets the absorbed flux at a fixed receiver age?

A change in the power emitted at one proper age need not arrive unchanged at a fixed age of the receiver. The rays can sample a different source age, spread over a different area and undergo a different frequency shift. These contributions can be tracked separately using the material clocks and a fixed labeling of the ray bundle.

[Study](README.md) · [Flux checks](flux.py) · [Affine receiver](../HDBLAST_RECEIVER_TIDES_20261219/wall.md) · [Emitter clocks](../HDBLAST_FIRST_ECHO_20261219/transmission.md) · [Timing limits](../HDBLAST_FIRST_ECHO_20261219/clock.md)

## Observable and comparison

Work at first order in one scalar harmonic $Y$ with $L=\ell(\ell+2)$ and $\ell\ge2$. Take a single orthogonal null dust stream incident from each of two identical sides, full absorption and no caustic. Define $Q$ as the sum of the incident **normal energy fluxes per physical area per proper time** in the wall frame. On each side this is $-T_{AB}U^A n^B$ with $n$ from the gap toward the receiver. A small angular tilt of the observer or ray changes the incidence cosine only at second order. The observers are geodesics of the induced metric, initially orthogonal to the round first-light cut. Their age $\tau$ starts there. This instantaneous input differs from the density $\mathscr R$ already stored and expanding on the wall.

Along each generator the affine density times the three-dimensional beam area is constant. The local frequency is $-k\cdot U$ for an affinely transported ray tangent $k$. The normal energy flux contains two frequency factors, one from energy and one from the arrival rate. With $A_e,A_w$ the proper areas of the same infinitesimal beam on the emitting and receiving cuts, and $J_e$ the emitted power per area into one gap, this gives
$$
 Q=2J_e\,\frac{A_e}{A_w}
       \left(\frac{d\tau_e}{d\tau}\right)^2+O(\epsilon^2).
$$
Here $\tau_e$ is the emitting material age sampled by the ray. The pulse-label derivative gives the frequency ratio because the affine covector is $-du$. The angular drift of a geodesic relative to the ray labels multiplies an already first-order angular variation of the emitting age. It therefore does not affect the formula to first order.

On the spherical background $u$ is source proper time, the receiver age satisfies $d\tau/du=N$, and
$$
 j=g-8\Sigma,\qquad \bar J_e=\Sigma j,\qquad
 Q_0=2\Sigma j (e/r)^3/N^2 .
$$
The emitter stays at $e=1.8$ and $r$ is the radius of the moving wall. Below, $\delta$ denotes the linear coefficient of $Y$. The same formulas apply to the physical history and by subtraction to two solutions with the same background.

## Four contributions

Use primes for $d/du$ along the background family of rays. Let $q$ be the harmonic coefficient of the fractional surface density change on source cuts orthogonal to the fluid, $F$ the total drive perturbation, and $\alpha$ the fractional perturbation of the receiver lapse on constant-$u$ cuts. Define clock corrections by
$$
 T_e'=-q/2,\qquad T_w'=N\alpha,\qquad
 \Lambda=T_w/N,\qquad \Delta=T_e-\Lambda.
$$
The initial values of $T_e,T_w$ vanish at launch and first light respectively. If the computation begins later, carry the earlier clock values forward. A difference history with common earlier data has zero difference of these clocks until the two solutions first differ.

At a fixed receiver age the emitted label changes by $-\Lambda Y$ and the material age at emission changes by $\Delta Y$. Thus the fractional perturbation of $d\tau_e/d\tau$ is $\Delta'$. The relative local power at **equal emitting age** uses $q_{\rm age}=q+jT_e$ and $J_e=\Sigma(g-8\Sigma+F Y)$ with the local perturbed density. Since $(\log \bar J_e)'=8\Sigma-j$, the fractional change of the actual power sampled on the past light ray contains a separate age term.

With the explicit bundle convention below, the four terms of $f=\delta Q/Q_0$ are
$$
 \boxed{\begin{aligned}
 f_{\rm source} &= \frac{(j-8\Sigma)(q+jT_e)+F}{j},\\
 f_{\rm sample} &= (8\Sigma-j)\Delta,\\
 f_{\rm beam}   &=-3P_{\rm geo}+Lh_w-\nu,\\
 f_{\rm redshift}&=2\Delta'=-q-2\alpha+2(N'/N)\Lambda,\\
 f&= f_{\rm source}+ f_{\rm sample}+ f_{\rm beam}+ f_{\rm redshift}.
 \end{aligned}}
$$
The last line gives $\delta Q=Q_0 f$. All four terms use the spherical flux as denominator. A first-order harmonic integrates to zero over the sphere. These are signed angular coefficients with no net linear gain in total luminosity.

**Bundle area.** Keep the angles transported on the incident rays. The angular metric perturbation is $2R^2(\psi Y\Omega_{ij}+hY_{ij})$ with the full Hessian on the unit sphere. Therefore $\mathcal A=\psi-Lh/3$ gives the fractional volume perturbation $3\mathcal A$. At emission it is $-\nu$ by conservation of the marker number, with uniform initial marker density. At the displaced receiver the conformal coefficient at equal geodesic age is $P_{\rm geo}=\psi_w+pD-H T_w$, where $D$ is the affine graph displacement, $p=b/r$, $b=\sqrt{1+e^2}-2e\Sigma$ and $H=r'/(Nr)$. Subscript $w$ on a metric field means evaluation at the background wall. The receiving beam area varies by $3P_{\rm geo}-Lh_w$. It is essential to use the Hessian coefficient $h_w$ in the transported ray angles. Replacing it by the geodesic angular coordinate coefficient $h_{\rm geo}=h_w+\Xi$ would additionally change the bundle by the angular Jacobian. The scalar flux itself can be evaluated in either angle system at this order.

## Direct dust calculation and late clocks

With $X=(r-e)/b$ the background affine distance to the receiver, the [affine volume law](../HDBLAST_UNEVEN_LAUNCH_20261219/metric.md) gives
$$
 B_a=\mathcal A_w-\mathcal A_e+pD
     =\frac{e X}{r}\left[\frac{\theta+\kappa}{3}
                 +\left(\frac{b}{2e}-2\Sigma\right)q\right]+pD.
$$
Here $\theta$ is the emitter expansion perturbation and $\kappa$ is the inner spatial trace perturbation. At fixed $u$ the fractional change of the incoming dust coefficient $\rho$ on the wall is $(F-8\Sigma q)/j-3B_a$. The emission lapse squared contributes $-q$ in obtaining this expression. The receiver normalization supplies $-2\alpha$ and moving to equal age gives
$$
 f=\frac{F-8\Sigma q}{j}-3B_a-2\alpha
       -\big(8\Sigma-j-3NH-2N'/N\big)\Lambda .
$$
This agrees with the four contributions since $f_{\rm beam}=-3 B_a+3H T_w$. The receiver energy equation written in the label $u$ has only one inverse lapse in its source. It must be converted to a rate per proper time before this comparison.

**A regular form of the clock equation.** Use the [inverse-radius background](../HDBLAST_FIRST_ECHO_20261219/clock.md), with
$$
 z=1/r,\quad B=9/8,\quad x=B+\mathscr R+H,\quad N=x/(zb),\quad
 \mu=e^2(1+e^2-b^2).
$$
Here $x$ is a background combination, distinct from the affine radial coordinate. Write $I=pw-w_x/2$ in the earlier metric notation, where $w_x$ is the radial derivative of the shift at the receiver. Let $M$ be three times the radiation momentum density potential on the label cuts, and $M_{\rm geo}=M+4\mathscr R T_w$. The spatially trace-free gas stress is allowed at first order. It leaves the lapse law $\alpha=M-I+pD$ unchanged.

The background equations imply $dx/d\tau=z^2-2\mu z^4-4\mathscr R x$. For instance use $H^2=(B+\mathscr R)^2-1-z^2+\mu z^4$, $\dot z=-Hz$, $\dot{\mathscr R}=Q_0-4H\mathscr R$ and $\dot\mu z^4/2=-x Q_0$ with dots in wall proper time. It follows that
$$
 C_0=(z-2\mu z^3-b')/b,\qquad
 N'/N=NH+C_0-4N\mathscr R.
$$
Substitution in $\Lambda'=\alpha-(N'/N)\Lambda$ gives
$$
 \boxed{\Lambda'=M_{\rm geo}-I+P_{\rm geo}-\psi_w-C_0\Lambda,\qquad
 f_{\rm redshift}=-q-2\Lambda'.}
$$
This form avoids explicit divergences of $N$ and $N'/N$ as $z$ decreases. It is useful for checking clock cancellation. It gives no bound on the perturbation amplitudes at the infinite-age endpoint. A finite receiving age has $u<u_\infty$, and comparisons at a stated radius refer to the background age at that radius.

## Checks with other observables

The [wall scalar Gauss equation](../HDBLAST_RECEIVER_TIDES_20261219/wall.md) yields a check on proper-time cuts,
$$
 \delta Q=-\delta R^{(4)}_{\rm geo}/6-4\mathscr R\,\delta\mathscr R_{\rm geo}.
$$
A separate check follows by energy conservation. Put $\Theta_{\rm geo}=3\dot P_{\rm geo}-L\dot h_{\rm geo}$ for the expansion perturbation of geodesic observers. Their spatial coordinates move with them, so $h_{\rm geo}$ is appropriate here. Then
$$
 \delta Q=\delta\dot{\mathscr R}_{\rm geo}
           +4H\delta\mathscr R_{\rm geo}
           +\tfrac43\mathscr R\Theta_{\rm geo}
           -\frac{L}{3r^2}M_{\rm geo}.
$$
The trace-free stress does no work on isotropic background expansion to first order. The two checks involve the stored radiation, but neither equates deposition with storage.

A clock reconstruction follows by integrating the flux history. If the proper source power and the beam area mapping are independently known, the first two clock equations above give
$$
 \big(\sqrt{\bar J_e}\,\Delta\big)'
 =\tfrac12\sqrt{\bar J_e}\left(f-f_{\rm source}-f_{\rm beam}\right).
$$
The initial clock difference fixes the integration constant. Flux alone leaves an ambiguity among these histories. This relation measures the difference between emitter ages sampled at fixed receiver ages and their background values. It does not identify an origin for the signal.

## What the compensated comparison means

The [earlier local imitation](../HDBLAST_FIRST_ECHO_20261219/inverse.md) fits a drive modulation to reproduce only the returned **equal-age emitter power** with no change to the incoming gravitational data. Apply the negative of that modulation to the physical experiment after first return. Both solutions retain the same earlier returning disturbance. At fixed background and linear order, physical minus compensated has precisely the local imitation as its late source difference. There is no second complete receiver–emitter–receiver circuit in this model, as shown by the [causal bound](../HDBLAST_FIRST_ECHO_20261219/clock.md).

In this subtraction $f_{\rm source}$ is the fitted power difference divided by $\bar J_e$. Sampling, beam area and redshift still have to be evaluated for the difference solution. Only the compensated source power agrees with the smooth no-reply reference. No physical receiver for that mathematical reference is presumed. This experiment tests the effect of the specified source modulation in the presence of the returning field. It does not separate all gravitational influences into a unique observed echo.


## Does the receiver see the same sign?

Run `OPENBLAS_NUM_THREADS=1 python3 -I -B flux.py` alongside [the metric solver](receive.py). The test uses the unit-rate quadrupole with a perfect radiation fluid and $u_*\le u\le0.75$. In the physical history the **frequency term reverses the sign** of the angular contrast. At $u=0.75$ the four contributions are approximately
$$
   1.176100+0.596826-0.159000-2.133002=-0.519076
$$
after rounding the individual terms. In the physical minus compensated solution at the same age the source and received contrasts are both positive, about $1.468\times10^{-7}$ and $1.207\times10^{-7}$ respectively. The signs refer to coefficients of a common harmonic. A negative coefficient does not mean that energy flows out of the wall.

For each fit $\sum a_j T_j$ in Chebyshev polynomials the code uses $a_0-\sum_{j>0}|a_j|$ as a lower bound throughout the fitted interval. The physical source, subtotal before adding redshift, and $-f$ give margins above $0.497$, $0.578$, and $0.513$, respectively, on both the 49- and 53-node grids. This sign test applies to the fitted profiles. Bounds on continuum truncation and rounding errors would be needed for a rigorous continuum statement.

These are independent formulas applied to the same evolved fields. The check reconstructs the beam from the emitter expansion, the redshift from the regular clock equation and the clock difference by integrating the inferred timing signal. It also differentiates a fresh polynomial fit to the clock difference. Residuals use the maximum absolute discrepancy divided by the peak absolute value of the relevant signal on the grid. The timing checks were below $10^{-9}$ for both histories at both resolutions. The difference history was more demanding for energy conservation, with a residual around $1.3\times10^{-6}$ at 49 nodes and $1.5\times10^{-7}$ at 53. Such peak-normalized checks give no relative error guarantee near zeros of the signal.
