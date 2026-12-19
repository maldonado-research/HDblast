# Can a round source begin to shine unevenly?

Ricardo Maldonado · HDblast · 19 December 2026

[Illustrated brief](onset.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#onset) · [Proof and construction](evolution.md) · [Reproduce the numbers](checks.md)

**Yes, if the vacuum inside is allowed to develop a tidal field.** Consider a round, initially stationary layer that begins to radiate outward in five dimensions. Start with the same density and velocity everywhere. Let one small variation in an internal fraction make some regions emit more strongly. Holding the interior exactly anti-de Sitter makes that preparation inconsistent. An initially quiet interior that can respond gravitationally admits a linear solution under the stated conditions.

The distinction matters for a proposed higher-dimensional origin of the hot early universe. Even with all the particles moving outward, the gravity on the inner side cannot in general be held fixed. A calculation of total energy transfer alone would miss this test.

## What is established in the model?

* **A restriction on the source.** With an exactly anti-de Sitter core, spherical vacuum ahead, a regular first light front and no earlier returning data, the net angular modulation of the specified emission law must vanish at every time in the causal domain, for each scalar harmonic of degree two or higher. Delaying the drive cannot circumvent this [characteristic estimate](metric.md). [Curvature matching](curvature.md) independently tests the initial value. Perturbations of different markers that cancel at all times are invisible to this test.
* **A way to let gravity respond.** [Two sets of affine rays](evolution.md) determine both the directional curvature of the layer and the strain of its material. For a fixed angular degree the equations have a unique linear solution in these coordinates on the two regions that can send signals back to the source by the chosen time. The proof includes the remaining Einstein constraints, outgoing dust conservation, the junctions and a regular coordinate change at each front.
* **An early-time prediction.** Write $F_1(0)$ for the initial modulation, $\Sigma_0$ for the surface density and $c=\sqrt{1+e^2}/e$ for the background inner angular curvature at radius $e$. Project the tidal curvature along the same outward null direction on each face. The coefficients multiplying the trace-free angular Hessian obey
$$
 W_{\rm core}=-15\Sigma_0 F_1(0)t^2+O(t^3),\qquad
 W_{\rm gap}=\frac{\Sigma_0(c-2\Sigma_0)}4 F_1(0)t^3+O(t^4).
$$
See the [core wave](core.md), [curvature transport](gap.md) and [metric expansion](cubic.md). The two leading powers differ. Changing the marker relaxation rate alone cannot eliminate the initial interior response at fixed nonzero drive.

## Numerical experiment

The source radius is 1.8 in AdS units. One marker has gain 1 and a small initial perturbation $\epsilon Y_\ell$ of its fraction around one half. The entries below are coefficients per unit $\epsilon$. They use the source clock at $t=0.436969435$, the [last background launch label for reception by radius 6](../HDBLAST_CAUSAL_REPLY_20261218/README.md). A message from the receiver after first light could return only around 0.50491 or later.

| Degree | Rate | Spatial trace amplitude $X$ | Directional coefficient $K$ | $1000\, W_{\rm gap}$ | Numerical zero after launch |
|---:|---:|---:|---:|---:|---:|
| 2 | 1 | −0.084653 | +0.097189 | −1.55071 | 0.33274 |
| 2 | 3 | −0.066087 | +0.076503 | −1.41682 | 0.32732 |
| 3 | 1 | −0.087542 | +0.100084 | −0.83741 | 0.37850 |
| 3 | 3 | −0.068563 | +0.078983 | −0.80163 | 0.37250 |
| 4 | 1 | −0.091380 | +0.103936 | +0.04250 | None found by cutoff |
| 4 | 3 | −0.071855 | +0.082287 | −0.04417 | 0.43335 |

For the unit-rate quadrupole the surface calculation with the core artificially held fixed gives $X_0=-0.084903$ and $K_0=-X_0$. Allowing gravitational response reduces $|X|$ by **0.29%** but increases $|K|$ by **14.47%** relative to that approximation. The difference traces to the mixed tidal projection $M$ in $K=-X-3M/(2D)$. The frozen calculation fails the launch test and serves only to quantify approximation error.

The exterior tidal coefficient reverses near 0.33274 in the first example. It measures one component of curvature at the emitter. At its zero the interior tide cancels the jump across the layer. Radiated power stays positive. A finer degree-four pattern even gives opposite signs at the deadline for two rates with identical initial modulation. Three numerical formulations and full bulk equation residuals support these values. See [methods, tolerances and prior work](checks.md).

## What reaches the receiver?

A [separate first-light test](first_light.md) assumes the front continues to a spherical, perfectly absorbing wall. Uniform redshift and geometric dilution preserve the fractional contrast of the initial heating rate. For a regular isotropic radiation fluid the first tangential motion points toward lower deposition. These are starting conditions for a receiver calculation. The next step is to evolve the moving wall and determine whether a trace of the local reversal survives in its intrinsic curvature.

The calculation assumes a stiff source, a single normally emitted stream and a specific material response law. It does not construct the pre-launch engine, prove nonlinear stability, follow arbitrary short angular scales or show how a thermal plasma forms. These AI-assisted theoretical results have internal checks. They provide no observational evidence of extra dimensions or of the proposed origin of the Big Bang.

[Previous study](https://doi.org/10.5281/zenodo.25401369) · [Project archive](https://doi.org/10.5281/zenodo.17088132) · [License](LICENSE)
