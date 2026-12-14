# What reaches the two receivers?

The spherical background supplies **no** driving term for a tensor perturbation. We ask a different experimental question. If we add a specified weak, localized tensor stress, can a first wave reach the receivers on the faster ray? What would the leading polarizations measure?

## Conditions of the calculation

* Start with the [first ray and screen](geometry.md) and one inward face of a reflection-symmetric shell. Use AdS units. Take a fixed pair of distinct endpoints, away from tangency and caustics, with an isolated first arrival. Use a smooth metric and boundary in a neighborhood of the ray, including both ends. Use the retarded solution, quiet initial data, no competing incident signals and the usual transverse geometric optics expansion for the Neumann problem.
* Work to first order in the stress. Prescribe it externally. Allow no independent induced gravity, dissipation or matter response that could change the boundary symbol. Read the metric perturbation in a specified transported frame. These are ideal local field samples.
* These are **additional hypotheses**. Intervals on the background variables do not certify a smooth wave problem at every pulse join. The result concerns the leading term at a fixed transverse ray. Its error constant need not stay bounded when the path gets close to tangent. The table of geometric factors can be used without the wave interpretation.

## From the retarded kernel to the shell trace

Use signature $(-++++)$, operator $-\Box_g$ and inward derivative $\partial_n\psi=-j$. Normalize the initial null tangent $k$ by $-U_e\cdot k_e=1$, with $U$ the shell velocity. The affine distance is $L$, $-U_f\cdot k_f=g$ is the frequency ratio and $\mathcal A$ is the physical screen volume per unit launch solid angle. In this section $g$ without indices denotes the ratio. Let $\sigma$ be half the signed squared geodesic distance on the direct branch.

The leading **future** free kernel in five spacetime dimensions is
$$
 -\frac{\Delta_{\rm VV}^{1/2}}{4\pi^2}(-2\sigma)_+^{-3/2}.
$$
Here $u_+^{-3/2}=-2\,d(u_+^{-1/2})/du$ is a distribution, with the finite part fixed by differentiation. The flat coefficient follows by applying $-(2\pi r)^{-1}\partial_r$ to $(t^2-r^2)_+^{-1/2}/(2\pi)$ at $t>0$. Curved transport gives $\Delta_{\rm VV}^{1/2}=L^{3/2}/\sqrt{\mathcal A}$ on the cone. Indeed the derivative along the ray of $\log\Delta_{\rm VV}$ is $3/L-d\log\mathcal A/dL$ and the flat limit is one. The next term is one power less singular. The odd-dimensional tail matters even at onset.

At a transverse source on a timelike boundary, freeze the coefficients and Fourier transform parallel to the face. For an inward factor $\exp(i k_n y)$, the outgoing amplitude for unit Neumann drive is $i/k_n$. The free wave of a unit surface delta has amplitude $i/(2k_n)$ on that side, from its derivative jump. At the quiet receiver the reflected Neumann wave has the same leading boundary value as the incident wave. Hence the trace has **four times** the free coefficient when $j$ is the per-face drive. The first doubling is at launch and the second at reception. Curvature corrections are lower order at fixed nonzero normal momenta. Counting the other copy of the bulk again would overcount the source.

In proper emission coordinates $(\tau,X)$, let $X_1$ point along the initial great circle. Let $\delta$ be proper receiver time after first arrival from the origin of this chart. The endpoint derivatives of $\sigma$ give
$$
 -2\sigma=2L(g\delta-\tau+b_e X_1)+O((|\delta|+|\tau|+|X|)^2).
$$
The principal kernel at these endpoints, integrated against **proper** source time and volume, is thus
$$
 -\frac{(g\delta-\tau+b_e X_1)_+^{-3/2}}
 {2^{3/2}\pi^2\sqrt{\mathcal A}} .
$$
This uses screen area. A separate projected footprint factor is absent. For a spatial point and $f_m(\tau)=\tau_+^m/m!$ near onset, integration by parts in time followed by the beta integral gives the scalar response
$$
 \frac{(g\delta)_+^{m-1/2}}{\sqrt2\,\pi^{3/2}\sqrt{\mathcal A}\,\Gamma(m+1/2)}
$$
to leading order. A unit proper point corresponds to $\delta_\Omega/a_e^3$ on the unit sphere.

## A local source with two calibrated polarizations

Use the [tensor conventions](../HDBLAST_TENSOR_ECHO_20261212/equations.md) with mixed angular stress $\Pi$. The perturbation is $\delta g_{ij}=2r^2 H_{ij}$. Summing the tensor harmonics gives
$$
 \Box_2 H+3Dr\cdot DH/r+(\widehat D^2-2)H/r^2=0,\qquad
 \partial_n H=-3\Pi.
$$
The coefficient 3 is already the per-face junction factor. The scalar principal operator and the angular tensor connection give the same scalar spreading for both transverse polarizations in a parallel frame. In fact the radial first derivative is exactly that of the scalar warped wave operator, and the remaining first derivatives are those of the sphere connection. The zeroth-order term enters later. Transport the angular frame along the great circle and use physical unit vectors. Take $E_1$ tangent, $E_2,E_3$ perpendicular, with orientation $123$. Define
$$
 P=(E_2\otimes E_2-E_3\otimes E_3)/\sqrt2,\qquad
 X_\times=(E_2\otimes E_3+E_3\otimes E_2)/\sqrt2 .
$$
Use the corresponding duals for covariant components. The symmetrized rotation $J$ on the two indices, with one-index generator $\epsilon_i{}^{1l}$, maps $P$ to $X_\times$ and $X_\times$ to $-P$.

A global projection onto transverse traceless (TT) tensors can spread a point source. Instead work on each **physical** round spatial slice with metric $\gamma$. Let $C$ be the metric linearization of the Cotton–York tensor
$$
 \epsilon_i{}^{kl}\nabla_k(R_{lj}-R\gamma_{lj}/4)
$$
and let $(K S)_{ij}=\epsilon_{(i}{}^{kl}\nabla_k S_{j)l}$, with symmetrization of weight one. The Cotton–York tensor is symmetric, trace free and divergence free and vanishes on the round background. Its linearization is therefore TT. On constant curvature $K$ preserves TT. Its trace vanishes by antisymmetry, and commuting derivatives in its divergence leaves only contractions of the alternating tensor against a symmetric tensor or the metric. Both operations are local. Raise one index of the output to define mixed stress.

Use a seed $S=P\delta_{\rm proper}$ at the source and prescribe, near onset,
$$
 \Pi=Q_s(f_6 C S+f_7 K C S).
$$
Here $Q_s$ is a small common normalization. The two terms have equal physical dimensions. The temporal part of linear stress conservation on a round evolving shell involves the trace, and the spatial part the divergence, both zero. This compatibility does not supply a microscopic device or energy budget.

For the symbol along $X_1$, the linearized Ricci tensor on the transverse seed has highest derivative $-\partial_1^2 S/2$ and the linearized scalar has zero principal part. Thus $C$ acts as $-J\partial_1^3/2$ and $KC$ acts as $+\partial_1^4/2$ on this seed at principal order. In the kernel each spatial derivative of a point gives $-b_e$ times a derivative in the time argument. Since $f_6^{(3)}=f_7^{(4)}=f_3$, the two terms have identical temporal shape. All lower derivatives cost at least one additional power of time. With the factor 3 from the junction,
$$
 \boxed{(H_\times,H_+)=
 \frac{4Q_s}{5\sqrt2\,\pi^2\sqrt{\mathcal A}}
 (b_e^3,b_e^4)(g\delta)_+^{5/2}+O(\delta_+^{7/2}).}
$$
The orthonormal spatial metric perturbation is $2H$. In this calculation the ratio of the leading plus and cross coefficients is $b_e$. An arbitrary source has no such calibration.

## Does a smooth pulse still arrive early?

Take smooth nonnegative profiles $\nu,\rho$ of integral one, supported in $|y|\le 1/4$ and $0\le w\le1/4$ respectively. Replace the point by $\epsilon^{-3}\nu(X/\epsilon)P$, smoothly extending the frame and normalizing in proper volume. Replace $f_m$ by $\epsilon^m(\rho*f_m)(\tau/\epsilon)$ times a smooth cutoff equal to one through scaled time 2 and zero by 3. For the two derivative orders $k=3,4$, the scaling of the stress is $\epsilon^{k+3}\epsilon^{-3-k}=1$. The peak stress stays bounded.

At $g\delta=\epsilon v$ for $v$ near 1, replace $(g\delta)_+^{5/2}$ in the box by
$$
 \epsilon^{5/2}\int\nu(y)\rho(w)(v+b_e y_1-w)_+^{5/2}\,d^3y\,dw.
$$
The error is $O(\epsilon^{7/2})$ for a fixed smooth transverse configuration. To see this, rescale the four source coordinates. The measure supplies $\epsilon^4$ and the leading distribution $\epsilon^{-3/2}$. Its rescaled argument has time derivative $-1+O(\epsilon)$, so changing to that argument as integration variable changes the smooth compact test function by $O(\epsilon)$ in each fixed derivative norm. The next kernel term, transport variation and lower source derivatives likewise contribute an extra power. Integration by parts in the leading term gives the integral above. The cutoff is inactive in this range of $v$.

At $v=1$ the integrand power has argument at least $1/2$. Thus if the central ray has a strict time advantage, sufficiently small smooth pulses with $Q_s\ne0$ give a nonzero earlier trace. The earliest shell-only causal arrival from the entire shrinking support converges to that from the central point. **The absolute signal shrinks as $\epsilon^{5/2}$.** This existence argument supplies neither a usable width nor an error below a part per million at any specified width.

## Timing consistency test

Put the receivers on the same great circle, with the same launch event. Let $r_i$ be the ratio of the two leading coefficients. For the calibrated source,
$$
 \frac{r_{\rm far}}{r_{\rm near}}
 =\frac{b_{e,\rm far}}{b_{e,\rm near}}
 =\frac{\partial_{x_e}\Theta_{\rm near}}{\partial_{x_e}\Theta_{\rm far}} .
$$
For each derivative hold that reception clock fixed and vary the common start. Measuring this derivative requires neighboring emission experiments and knowledge of the reach as a function of the endpoints. The ratio cancels a common relative source gain. Different receiver calibrations, polarization rotation or mixing can spoil it.

For comparison suppose the first reachable angle on the shell is $\int_{x_e}^{x_f}c(x)dx$ for a freely available isotropic speed $c>0$. The right side is exactly one even if $c$ changes. The same result follows on the polarization side **if** the local shell theory has a single nondispersive front, the same stress symbol and identical scalar transfer for the two components. Its tangential wave number per local frequency at launch is $1/c_e$ for both destinations. Relaxing those assumptions can break this comparison. Extra modes, dispersion, nonlocal transport and tuned sources are outside the test. There is no inference of dimensionality from a ratio alone.

See [controls and references](controls.md) for independent checks and prior work.
