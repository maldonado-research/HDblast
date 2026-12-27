# Reproduction and primary sources

[Study](README.md) · [Report](recoil.pdf) · [Nonlinear evolution](nonlinear/README.md)

## Reproduction

From this study directory use Python 3.12 with assertions enabled. The first group uses the standard library. It checks bounds by integer and rational arithmetic. The window check also evaluates a test function numerically. These are reproducible checks on a mathematical argument, with no claim of formal proof verification.

    sha256sum -c SHA256SUMS
    python3 -IB force.py
    python3 -IB tail.py
    python3 -IB nonlinear/bounds.py
    python3 -IB nonlinear/capacity.py
    python3 -IB front/check.py
    python3 -IB front/window.py
    python3 -IB steady/check.py

For the independent calculations install NumPy, SciPy and SymPy. The last command rebuilds the five-page brief with Matplotlib.

    export OPENBLAS_NUM_THREADS=1
    python3 -IB independent.py
    python3 -IB curvature/check.py
    python3 -IB nonlinear/geometry.py
    python3 -IB nonlinear/control.py
    python3 -IB nonlinear/bondi.py
    python3 -IB nonlinear/later.py
    python3 -IB numerical/fit.py --discrete
    python3 -IB brief/build.py

The assumptions use the [source jump conditions](../HDBLAST_JOINT_EMISSION_20261219/junction_check.md), [initial ramp](../HDBLAST_RETURN_PATHS_20261227/launch.md), [pressure bound](../HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.md), [fixed-age target](../HDBLAST_RETURN_PATHS_20261227/selective/check.py) and [stationary thermal measure and estimates](../HDBLAST_THERMAL_ROUTING_20261227/beam.md). These are model inputs.

## Independent checks and limits

1. [Energy and spectral tests](independent.py) verify the wave energy identity by symbolic differentiation and the cancellation of metric derivatives in the total mass constraint. For piecewise constant velocity, a piecewise linear primitive gives a stiffness and mass eigenproblem. With mesh width $h$ the exact mass matrix is the trapezoid mass minus $h^2/6$ times the stiffness. The squared norm error relative to $4/\pi^2$ drops from about 0.0003254 at 16 intervals to 0.00000509 at 128. Direct quantile quadrature confirms the rounded initial deficit.
2. [Full five-dimensional Ricci calculation](nonlinear/geometry.py) checks the null evolution including the radial constraints, unused Einstein equations, mass transported through a moving section, source balance and normal stress. [Mesh refinement](nonlinear/README.md) measures the mass residual. The separate [late calculation](nonlinear/later.md) uses both a rescaled gradient and the unscaled field as primary variables. Numerical agreement cannot establish the global existence of an emitter and receiver.
3. [Frozen curvature](curvature/README.md) tests one more order than the leading prediction. [The exact-current control](nonlinear/control.md) compares unscaled null evolution with a separate integral-equation solver. Neither includes the changing exterior geometry. The coupled calculation retains it.
4. [Stationary fits](numerical/README.md) compare quadrature orders, a direct sum of all 1299999 retained nonzero indices and an independent stored-energy calculation from free decay. Reversal at equal input tests a property of the device, without imposing a new thermal equilibrium. Neither the filter nor its ideal power supply has been identified in nature.

## Research context

These references motivate distinct checks. None supplies the HDblast thresholds or an empirical test of the hypothesis.

* [Alcubierre et al., dynamical multiplets](https://arxiv.org/abs/1906.08959) and [Megevand, angular multiplets in anti-de Sitter spacetime](https://arxiv.org/abs/2512.14921), revised April 2026, motivate using several scalar fields with spherical total stress. Here the angular section is a three-sphere, with an emitting inner boundary and massless fields.
* [Mädler, Gannouji and Gallo](https://arxiv.org/abs/2503.24162) develop a characteristic hierarchy for a different Einstein–Maxwell–scalar boundary problem. [Maeda and Nozawa](https://arxiv.org/abs/0709.1199) discuss quasi-local mass in higher-dimensional gravity. We derive the mass equations in pure Einstein gravity with a cosmological constant and use the mixed flux equation as a separate check.
* [Bolívar, Abellán and Vasilev](https://arxiv.org/abs/2612.29547), December 2026 preprint, analyze a recoiling shell emitting null radiation with a flat cavity. [Le](https://arxiv.org/abs/2605.25417), revised September 2026, studies finite-thickness elastic support. Both make the support question concrete. Our shell is fixed, idealized as thin and given adjustable tangential pressure.
* [Pilozzi, Danieli and Conti](https://arxiv.org/abs/2612.33589), December 2026 preprint, analyze coherent delayed optical feedback. Related work on [surface phases](https://github.com/maldonado-research/black-holes-hrf/tree/main/research/causal) and [propagation](https://github.com/maldonado-research/black-holes-hrf/tree/main/research/exterior) motivated checking reversal after attaching the guide. The [material cost study](https://github.com/maldonado-research/unified-theory-of-everything/blob/main/checkpoint_2026_12_18/emitter/COST.md) suggests a separate actuator budget. Its oscillator scaling is specific to that model.
