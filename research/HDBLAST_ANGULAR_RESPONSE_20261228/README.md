# Can a tiny change inside the emitter reverse the echo response?

Ricardo Maldonado · HDblast · 28 December 2026

[Illustrated report](angles.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#angular-response) · [Reproduction and primary sources](checks.md)

**Yes, in this five-dimensional model.** The [previous comparison](../HDBLAST_AUTONOMOUS_SOURCE_20261228/README.md) found opposite responses to a weak reflection for two prepared emitters. It held the initial angular pattern fixed. Here we rotate that pattern by a small angle inside the existing 64-component field, preserve the initial energy and evolve both shells, the waves and gravity again.

The receiver assigns net incoming power to a component with radiation pressure. Compare its density with reflection amplitude +0.05 against its own no-reflection control. The statistic is $100(\rho_{0.05}/\rho_0-1)$ in percent. These [numerical values](grids.csv) use a degree-five partner and 640 radial cells.

| Material and initial angle | At receiver radius 4.50 | At the control's corresponding proper age |
|---|---:|---:|
| A, $10^{-12}$ rad | +0.31437% | +0.31602% |
| A, $10^{-8}$ rad | **−0.12773%** | **−0.12731%** |
| B, $10^{-8}$ rad | −0.03490% | −0.03232% |

A and B have different quadratic responses in the fitted surface potential. At exactly zero angle they share the designed reference evolution. At nonzero angle even their control histories can differ. The unknown initial orientation therefore limits what one can infer from the **sign** of this one echo statistic. Resolving the size or timing of the response could still distinguish particular cases.

## A test with one history

[Normalize each density by its value at radius 3](ratios.md). With initial angle $10^{-12}$ rad, adjusting the reflection amplitude in A to about 0.0154 reproduces the radius-4 ratio of B at amplitude 0.05. At radius 3.5, left out of the fit, A is lower by about **0.053%** after normalization. Two numerical methods reproduce the difference. This identifies a possible test and a nuisance parameter. A constant reflection was assumed.

## Evidence and limits

* **Exact angular calculation.** The [linear test](angular.md) finds 2,050 independent directions per emitter with negative initial gradient curvature and zero first-order stress. The count refers to a sufficient condition. It does not count instabilities. The [degree-five polynomial](pair.md) and a [degree-four existence proof](compatible.md) each allow finite motion with spherical stress.
* **Dynamical calculation.** Before the estimated first return at source age 0.2224 on the reference background, degree-five displacement at age 0.220 has linear gain 346.65 in A and 1.0144 in B. A [finite launch](early.csv) at 0.001 rad reaches 0.342 and 0.00101 rad respectively. The [equations](model.md) include force, pressure work, backreaction and wall losses. A [reduced model](lag.md) illustrates a possible mechanism.
* **Failed prediction.** At radius 4.0, a cutoff of −0.36% separated the initial samples. It failed at $10^{-5}$ rad in the [expanded scan](scan.csv). Two numerical formulations give a positive response for A there. Changing the measurement radius alone did not produce a reliable rule.
* **Open physics.** The initial disturbance is chosen. No distribution of natural angles is known. General perturbations that distort the metric remain open. Coherent scalar fields and assigned radiation pressure do not establish visible particle production or equilibration. These are model calculations with no observational evidence for an extra dimension or a cause of the Big Bang.

Next, repeat the midpoint test with a causal receiver whose reflection depends on its past. Vary preparation and material independently and include disturbances that change the metric at first order. Resolve the high-gain regime at higher precision before assigning a threshold.
