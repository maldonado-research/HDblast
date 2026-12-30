# Can particles deliver the same pulse?

Ricardo Maldonado · HDblast · 30 December 2026 UTC

[Illustrated report](report.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#streams) · [Reproduction and sources](checks.md) · [Previous edition](https://doi.org/10.5281/zenodo.25778796)

**A stream of particles can reproduce a chosen final radius while getting the recoil direction wrong.** In the HDblast model a spherical source sends a pulse to an expanding shell in five dimensions. This study gives radial massless particles their own gravity and follows particles reflected back by the shell. It also derives two independent restrictions on what freely moving particles can reproduce.

## One radius, different physical histories

The particle calculation starts with the same radii, velocities, mass and tension as the coherent scalar model. We supply the net emitter power, pressure-to-density ratio and charge schedule from the wave run with its direct quantum drive disabled. The particle receiver stores absorbed energy as surface radiation. We tune one constant, the reflected fraction of incident power, using only the final radius at emitter age 0.516. Then we refine the integration with that fraction fixed.

| At the same emitter age | Scalar wave | Particle model reflecting 55.0367% |
|---|---:|---:|
| Receiver radius | 5.26660354 | 5.26660355 |
| Receiver proper time | 1.877648 | 1.875441 |
| Emitter radial velocity | +0.005159 | −0.014329 |
| Net energy deposited, two faces | 0.032650 | 0.134263 |
| Expansion work at receiver | 0.022296 | 0.051197 |
| Energy remaining on receiver | 0.010354 | 0.083065 |
| Gravitational mass parameter at receiver | 6.07106 | 5.48822 |

The radius fit is deliberate. The extra digits show the calibration, with no implication of physical accuracy. The particle model deposits **4.11 times** as much net energy. Its emitter moves inward while the scalar emitter moves outward. The wall material and the mode of propagation both change. The table alone cannot tell which change caused a discrepancy. [Equations and controls](evolution.md) · [Particle data](dust.csv) · [Scalar data](waves.csv)

## Two ways to test alternatives

1. **Across the pulse.** Integrate the square root of net emitted power on the source clock. On the receiver clock integrate the square root of its area factor times half the sum of normal pressure and net flux. Pair the interval endpoints with radial light. For any transparent gap carrying only radial massless particles the receiver integral must be at least the emitter integral, including when power returns. The ratio is **0.97234–0.97349** in nine scalar calculations at three resolutions. This is a finite-interval numerical violation of a conditional mathematical inequality. [Proof, error tolerance and minimum change](integral.md)
2. **Near launch.** Oblique and massive particles can exert less normal pressure per unit energy. Accounting for their travel time limits how much they can change the initial arrival profile. Under the regular, empty-gap conditions, the wave requires an opening loss coefficient of **2.27174**. The weighted ceiling for a collisionless alternative matching the specified emitter and receiver data is **1.36877**, even allowing massive particles. This argument uses more local information, including the receiver bulk energy density or its geometric equivalent, and applies in the short-time limit. [Scalar derivation](onset.md) · [Oblique example](oblique.md) · [Broad distributions and an ideal echo test](broad.md)

## What remains open

The earlier [mixture study](../HDBLAST_MIXTURE_20261230/README.md) allowed a stiff fluid alongside particles. Its [archived supplement](https://doi.org/10.5281/zenodo.25778796) could match analytic wall data locally by prescribing both streams. The pure collisionless alternative here faces additional restrictions because the particles must travel from one wall to the other. A fluid, collisions, earlier material in the gap, or additional sources could change these conclusions.

The next experiment should propagate angular particle distributions for a **finite** time and test how a causal scattering or conversion law changes the two clock integrals, while paying its energy, impulse and charge costs. The radiation equation of state supplies no evidence of microscopic thermalization. These results concern simulated matter models. They establish neither a cosmological observation nor the origin of the Big Bang.

[License](LICENSE) · AI-assisted theoretical and numerical research.
