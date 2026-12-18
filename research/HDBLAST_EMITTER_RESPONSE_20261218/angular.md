# Why the radial test is insufficient

[Study](README.md) · [Source junctions](../HDBLAST_STATIC_EMITTER_20261218/source.md) · [Response law](layer.md)

## A pressure requirement from the background

Consider **any** fixed emitting radius $r>0$ in the untrapped class of this study. The core is pure AdS, the gap is outgoing Vaidya–AdS, $0<\mu<r^2(1+r^2)$, and the local outgoing flux is $J\ge0$. Use the total isotropic surface stress of the inner source. The receiving wall with its own tension is a different interface.

At each event on the stationary trajectory, $A=\sqrt{1+r^2}$, $D=\sqrt{A^2-\mu/r^2}$ and $\Sigma=(A-D)/(2r)>0$. The time junction gives

$$
 6p+4\Sigma=\frac{r+\mu/r^3+2rJ}{D}-\frac rA .
$$

Substitute $\mu=r^2(A-D)(A+D)$ to find

$$
 \frac p\Sigma=
 \frac{r^2/A+A-D+rJ/\Sigma}{3D}
 >\frac{r^2}{3(1+r^2)}>0 .
$$

The strict inequality uses $0<D<A$. It survives setting the flux to zero. Lowering luminosity alone cannot switch this static source from net compression to net tension. The result relies on the stated bulk and normal orientation. It is independent of the choice of response times and does not require the stiff equation of state.

## A conditional angular test

[Yang, Bonga and Pan](https://arxiv.org/abs/2207.13754) analyze short-wave warping of self-gravitating membranes. [Pitre, Schneider and Poisson](https://arxiv.org/abs/2604.05980) find growing even-parity modes for sampled multipoles in a four-dimensional Schwarzschild exterior and flat interior. [AdS bubble calculations](https://arxiv.org/abs/2606.13014) also examine the pressure sign and high multipoles. Those geometries and stress histories differ from this radiating five-dimensional construction.

Here is the precise additional assumption to test. In an orthonormal frame, suppose a common proper normal displacement $\xi$ gives the leading contribution $-\nabla_a\nabla_b\xi$ to the **mean** extrinsic curvature perturbation. Suppose the metric response, perturbations of the matter and the jump of normal flux contribute only lower derivative orders in the short-wave normal equation. Then the principal part of $S^{ab}\bar K_{ab}=[T_{nn}]$ gives

$$
 \Sigma\,\partial_\tau^2\xi+p\,\Delta_{S^3_r}\xi=0,\qquad
 k_\ell^2=\frac{\ell(\ell+2)}{r^2},\qquad
 s_\ell^2=\frac p\Sigma k_\ell^2
$$

for a local dependence $\exp(s_\ell\tau)$ at frozen coefficients. Thus the principal equation predicts a growing branch for every member of the static class at sufficiently short wavelengths. Its predicted leading coefficient obeys

$$
 \frac{s_\ell}{\sqrt{\ell(\ell+2)}}=
 \frac{\sqrt{p/\Sigma}}r>\frac1{\sqrt{3(1+r^2)}} .
$$

At radius 1.8 this lower coefficient exceeds 0.28038 per emitter time unit. For the example $p=\Sigma$ the coefficient is $1/1.8$. The sign tests transverse bending. A positive intrinsic sound speed $dp/d\Sigma$ does not reverse it.

**This is a conditional warning.** The calculation establishes the pressure inequality exactly. It does not establish that a common displacement with these derivative orders solves the full gravitational constraints. Freezing both bulk metrics and displacing a gravitating shell can violate induced-metric matching. The principal relation gives no reliable growth factor for any specified low multipole, nor an observation.

## A way to disprove this extrapolation

Derive a scalar-harmonic perturbation of the induced metric and both Israel junctions on the emitting three-sphere. Include radiative stress conservation and impose regular core data and a consistent outer boundary at the receiver. Retain gauge-invariant observables, for example the perturbation of the trace-free spatial extrinsic curvature on a shear-free background in the material frame. Test whether the ratio of the fastest local growth rate to $k_\ell$ actually tends to $\sqrt{p/\Sigma}$. A constraint eliminating this displacement or another same-order contribution can invalidate the principal prediction.

For a layer of thickness $\delta$, the comparison requires a window $\delta\ll k_\ell^{-1}\ll$ the background variation lengths, with light speed one. Finite thickness, anisotropic stresses, bending stiffness or angular radiative transport require their own equations. Extrapolating an infinitesimal layer to arbitrarily short physical wavelengths would bypass this test.
