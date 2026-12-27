# Can thermal radiation drive the resonators?

**Ricardo Maldonado · HDblast · 27 December 2026**

[Four-page report](thermal.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#thermal-resonance) · [Run the checks and see sources](checks.md) · [Prior study](../HDBLAST_RESONATOR_BUDGET_20261227/README.md)

**The tested resonators cannot sustain both the power of the pulse and its force on the emitting shell.** Even an unlimited number of parallel resonators with the specified couplings fails this test when the incident field is limited by the available local heat. The beam can change shape. The failure already occurs before steering begins.

This calculation concerns a proposed source in five-dimensional anti-de Sitter gravity. A stationary surface emits toward an expanding shell. Times are proper times at the source with light speed and the anti-de Sitter radius set to one. The two branches have energy lifetimes 0.00016 and 0.00032. Each emits half the required power. Nothing here measures a cosmic event or establishes a higher-dimensional origin of the Big Bang.

## The force test

Oblique rays supply less forward momentum per unit energy. To maintain a prescribed normal force, the source must provide enough energy at those angles. The [proof](force.md) counts stored energy with a weight that increases toward the edge of the cone. The weight itself decreases with time at each fixed direction. The following numbers are in units of 10⁻⁸ of the model surface energy density.

| What controls the weighted store | Constraint |
|---|---:|
| Initial pressure ceiling at age 0.10001 | Below 3.68 |
| Allowed change through age 0.5195, including short smoothing | Below −0.30 |
| Hence available at age 0.5195 | Below 3.38 |
| Needed at age 0.5195 to supply the last 0.0005 of the interval | Above 3.72 |

The bound allows arbitrary detunings, phases and input correlations. It assumes independent parallel paths in the sense of additive powers, direction-preserving storage, a fixed input coupling, direct power in each path at most 3.2% of its incident power and the initial pressure reserve. The input uses fresh thermal modes in the original cone. Stored radiation contributes one third of its energy density to pressure. The result survives averaging the launch over delays through 0.00001.

An [independent integration](moment_check.py) with the unsmoothed target gives a positive incompatibility gap of about 1.09 × 10⁻⁸. Artificially granting the entire shell density as heat changes the sign and leaves that test inconclusive. The relation between stress, stored energy and heat is essential.

## What happened to the short-delay peak?

The earlier [coherent control](../HDBLAST_RESONATOR_BUDGET_20261227/coherent/README.md) can supply the aggregate powers with a prepared input. The thermal spectrum also produces an appreciable correlation at a delay near 0.00003927, outside the earlier [replica exclusion](../HDBLAST_RESONATOR_BUDGET_20261227/coherent/thermal.md). A resonance samples many delays.

In a [calculation from empty](startup.md) the phase-aligned delayed copy still has real correlation near 0.637 at age 0.10001. The direct field and the actual resonant contribution correlate only at 0.0514 and 0.0367 in the two branches. They transmit 3.40% and 3.30% of their incident powers. The rest largely returns to the inlet. These are numerical examples for a specified time-dependent covariance at one direction.

## Three different ways to change the design

* **Choose more frequencies.** In the [stationary test](bank.md), arbitrary passive couplings and ideal sorting into disjoint single-resonance paths cannot meet the power budget with at most 200 available centers per direction and class. At temperatures from 1,350,000 to 1,410,000 this exclusion reaches 444. These bounds assume the direct field alone carries at most 4.008% of the required net output.
* **Increase internal capacity.** Under a separate [unequal-time covariance limit](capacity.md) and the prescribed real rotation, the changing launch through age 0.14001 needs a uniform cap of at least 1,667 complex amplitudes per harmonic copy and species across both branches. A stationary calculation gives at least 2,036. These counts use different assumptions and labels from the frequency test. None gives a sufficient design.
* **Move energy between directions.** For the original [full angular pattern](angular.md), the total local excess needed at the nominal coupling exceeds 0.84% of the energy emitted from 0.10001 to 0.10401. At fixed harmonic degree a single frequency conversion inside the cone with no increase in particle number cannot close the gap if every frequency changes by a factor of at most 1.004 in either direction.

## Next test

Return the reflected field to the source after a finite delay. Count the stored energy, normal momentum, phase correlations, conversion work and reset entropy of the return path. Reusing a reflected field as fresh thermal input would double count its energy. If a source survives, use its actual outgoing beam to recompute the moving receiver. Particle production and equilibration into a visible plasma remain separate questions.
