# What would it take to stop a growing bend?

Ricardo Maldonado · HDblast · 19 December 2026

[Illustrated brief](bend.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#bend) · [Launch test](extension.md#a-regular-null-launch-from-a-spherical-vacuum) · [Tidal bound](response.md)

A thin spherical source radiates toward an expanding wall. Imagine giving the source a tiny quadrupole distortion, stretching it along one direction while compressing it along another. Two separate questions matter. **Can the source start with this bend? If it already has one, what controls its growth?**

## A restriction on how the blast can start

In the idealized launch below, every scalar harmonic of degree two or higher starts with zero bend, zero normal speed perturbation, zero tangential velocity potential and zero surface density perturbation. A model that puts a bent emitter at rest between two undisturbed spherical regions at this switch fails a curvature matching condition.

The result assumes an exactly anti-de Sitter (AdS) core, a spherical Schwarzschild–AdS gap ahead of a single smooth outgoing null front, a finite jump to positive normal emission, and a common continuously differentiable gap metric with regular one-sided second derivatives and a smooth intersection with the source. It uses a perfect stiff surface fluid. See the [launch proof and its assumptions](extension.md). The spherical background admits a chart with this regularity. The theorem does not require the metric derivative to be continuous across the material layer itself.

The physical reason is that the first light front and the source share a three-dimensional spatial section. Its curvature seen just ahead of the front must agree with that just behind. An initially bent emitter with an exactly AdS core requires a specific nonspherical field on the other side. Checking only a single null projection of the curvature misses a second condition on this shared section.

This result does not establish stability. Previously generated tides, a perturbed core, angular variation of internal material states or a different switch can change what happens. With initially unperturbed markers and an unchanged core the homogeneous linear equations preserve the zero solution. Growth of a seed and production of that seed are distinct problems.

## A bend during active emission

Now allow compatible gravitational data outside the source. Take an **already emitting** layer of radius 1.8 with a small, initially stationary quadrupole and unperturbed expansion, comoving density gradient and marker state. Normalize its initial amplitude to one. Use the [earlier reception clocks](../HDBLAST_CAUSAL_REPLY_20261218/README.md) as background durations. The calculation keeps the changing density and uses degree two directly, without a short-wavelength approximation.

| Duration in emitter proper time | Growth with an unchanged AdS core | Minimum required tidal norm to have $X\le1$ at the endpoint |
|---|---:|---:|
| 0.43696943, corresponding to reception at wall radius 6 | 12.743% to 12.997% | 0.72141 |
| 0.78910003, the limiting reception label | 43.541% to 46.251% | 0.96027 |

Numbers are rounded. The second duration assumes the background continues beyond the first opportunity for feedback through the source. The table compares different hypotheses about the core. In the middle column, positive material response alone cannot cancel the bend. The final column allows tides and gives a **necessary** bound, per unit initial perturbation, in the specified norm. It does not establish that compatible waves with this effect exist in the whole spacetime.

### The equation behind the test

On the emitting surface let $X$ be the scalar perturbation of the spatial trace of the core-side extrinsic curvature divided by $D=\lambda-3/e^2$. Here $e$ is the source radius and $\lambda=\ell(\ell+2)/e^2$. For an unchanged AdS core, $X$ equals proper normal displacement. With gravitational perturbations it is an invariant curvature variable. Shear requires an additional measurement.

The [junction calculation](core.md) gives an exact cancellation for pressure $p=\Sigma$, local normal emission $J=\Sigma(g-8\Sigma+F)$ and gravitational coupling $\kappa_5^2=6$. The [surface and vacuum equations](intrinsic.md) give, at first order,

$$
 \ddot X-\left(D-\frac{1}{1+e^2}\right)X
 =-F_1-\frac{dE+\lambda M}{D},\qquad
 d=\frac1{e\sqrt{1+e^2}}.
$$

Here $F_1$ is the material response. $E$ and $M$ are amplitudes of two tidal curvature components on the inner face. A vacuum may carry gravitational waves. The [general bound](response.md) uses $[\int(E^2+\lambda M^2)\,dt]^{1/2}$. The [initially quiet core](quiet.md) gives a second test on the single combination $dE+\lambda M$ by solving a wave propagation inequality. Neither norm measures heat or radiated energy.

The marker model allows any finite collection of positive gains totaling one and arbitrary positive response times. Its zero and instantaneous response limits give the tabulated endpoints. The ordering depends on initial data. An [example with initial tangential motion](response.md#a-counterexample-to-a-broader-claim) has a smaller terminal amplitude at an intermediate response time than at either tested neighbor.

### What remains open

A local analytic exterior exists for compatible active surface data, subject to the [conditions in the extension proof](extension.md). This construction does not determine the gravitational fields that actually reach the source from earlier data. The next test is a characteristic evolution with the outgoing radiation, the perturbed core and the expanding receiver. One useful seed is a perturbed internal marker fraction with the geometric launch data held at zero. Determine the compatible wavefront and both tidal histories before interpreting a calculated amplitude as a prediction.

The [previous nonradiating quadrupole](../HDBLAST_SHELL_RIPPLES_20261218/README.md) and [tensor wave bound](../HDBLAST_CAUSAL_REPLY_20261218/tensor.md) refer to different problems. The results here provide no observation of an extra dimension, demonstration of a visible plasma, or empirical confirmation of the origin of the Big Bang.

## Reproduce

Use Python 3.12 or later with assertions enabled. Keep the adjacent causal reply, emitter launch and static emitter studies in their original folders. From this directory run

    sha256sum -c SHA256SUMS
    python3 -I -B intrinsic.py
    python3 -I -B corner.py
    python3 -I -B bounds.py
    python3 -I -B tides.py

* [Surface checks](intrinsic.py) test the projection identities, frame terms, vacuum wave transformation and a regular solution. [Corner checks](corner.py) test curvature signs on a rational basis and a second coordinate construction for the spherical switch.
* [Interval checks](bounds.py) reuse the hash-checked [light travel calculation](../HDBLAST_CAUSAL_REPLY_20261218/bounds.py). The mass fixes the source density. The logistic solution $\Sigma=g/[8+(g/\Sigma_0-8)\exp(gt)]$ brackets each clock. Integer intervals in units of $10^{-26}$ enclose the constants, positive exponential series and the instantaneous-response integration. At each of 96 steps the code bounds the derivatives on a trial box by its radii divided by the step size. The strict bounds prevent exit. A degree-11 Taylor polynomial plus the degree-12 coefficient evaluated on the box encloses the next state.
* [Numerical control test](tides.py) integrates an adjoint for independently variable tidal histories and checks the minimizing input by forward evolution in different variables. With no response it recovers the analytic minimum. This relaxed problem does not impose both bulk junctions.

For additional checks with SymPy 1.14.0 and mpmath 1.3.0 run

    python3 -I -B core.py
    python3 -I -B independent.py

[Graph geometry](core.py) verifies normal force and gauge cancellation symbolically. [Independent integration](independent.py) compares two sets of material variables and two Taylor orders at three durations. Numerical agreement checks the implementation. Analytical arguments in the notes supply the statements about whole families of response times and the conditional launch restriction.

## Context

* [Mukohyama](https://arxiv.org/abs/hep-th/0006146) develops gauge-invariant junction perturbations. [Kodama and Ishibashi](https://arxiv.org/abs/hep-th/0305147) derive higher-dimensional gravitational master equations. [Anderson](https://arxiv.org/abs/gr-qc/0409122) explains limitations of analytic embeddings for physical prediction.
* [Yang, Bonga and Pan](https://arxiv.org/abs/2207.13754) discuss warping of compressed membranes. [Pitre, Schneider and Poisson](https://arxiv.org/abs/2604.05980) treat a different static self-gravitating shell. [Macedo and Pani](https://arxiv.org/abs/2612.23158) find a stiffness-dependent stability window in a gravastar model. The matter law and both bulk regions matter to the comparison.
* [Hu, Lan and Guo](https://arxiv.org/abs/2610.03798) study moving shell junctions in ringdown. [Chen et al.](https://arxiv.org/abs/2611.07341) calculate tidal response with full perturbed matching. Their spectra and response coefficients do not fix the inputs here.
* The [earlier HDblast scalar study](https://doi.org/10.5281/zenodo.23111008) checks the boundary equation separately from the bulk solution. The [companion gravitational-wave study](https://doi.org/10.5281/zenodo.25400740) separates material response from geometry in a tensor probe. These are methodological connections. Their material parameters and measured quantities are not imported.

AI-assisted theoretical work with internal checks. No claim of priority, external review or observational discovery. [License](LICENSE)
