# What the outgoing field remembers about a pulse

Ricardo Maldonado · HDblast · 28 December 2026

[Four-page report](activation.pdf) · [Interactive profiles](https://maldonado-research.github.io/HDblast/arrival/#activation) · [Reproduce](checks.md) · [Previous study](https://doi.org/10.5281/zenodo.25708137)

**A receiver can leave a much stronger signature than the source that excited it.** In these simulations an energy cut distinguishes two preparations at least 96.76% of the time when the receiver changes along with the source. With the same receiver on both sides of the comparison, even the best energy test scores only 50.01% to 51.85% on the reference grid. Chance is 50%. These are ideal decisions between specified states with equal prior weights.

There is useful information in relative phases. At one shared threshold a [measurement using the first 64 harmonic levels](phase.md) reaches **58.67%**. Reading out the particle count in every standing wave through level 512 has an upper bound of **57.57%**. The phase measurement needs no absolute clock. It does require coherent access to the radiation across the sphere. The advantage persists when we freeze the measurement and change the numerical resolution. At the unmodified threshold even an unrestricted single measurement on the field reaches only **50.12%**.

## What is being tested

HDblast asks whether a higher-dimensional event could transfer energy to a region like the early Universe. The [model](../HDBLAST_SURFACE_FIELD_20261228/action.md) starts with two gravitating shells in a five-dimensional spacetime. Two equal-energy preparations A and B differ in stiffness and initial orientation. Each sends a classical wave to an expanding surface. A quantum field initially in its vacuum acquires a mass term when the squared wave amplitude on that surface crosses a threshold. It exchanges work with the surface and contributes pressure. We compare the field states at the same receiving radius. All quantities are dimensionless in units of the anti-de Sitter radius.

The [last study](../HDBLAST_INDUCED_EXPANSION_20261228/comparison.md) found two B thresholds that reproduce A's reference percentage change in expansion rate between radii 3.5 and 4. Here we ask what else matches. The four rows below use a common receiver for A and B. The second column describes B alone. The later columns give optimal single-trial success percentages on the outgoing field for three classes of measurements.

| Common threshold factor | Active intervals for B | Total energy | Coherent within each energy | Unrestricted |
|---|---:|---:|---:|---:|
| 1.00000 | 2 | 50.01 | 50.08 | 50.12 |
| 0.90252 | 1 | 51.65 | 59.34 | 59.80 |
| 0.91000 | 1 | 51.85 | 54.72 | 58.30 |
| 0.91884 | 2 | 51.34 | 53.67 | 54.94 |

The measurement and threshold are specified separately for each row. The calculation retains the pure Gaussian field on each self-consistent **mean** trajectory. It omits readout noise and uncertainty in the geometry. These limits apply to the outgoing field alone. Measurements of the classical shells or additional fields pose different questions.

## Where the interaction turns off

* [Two intervals from one](fold.md). Near a threshold factor of 0.91127, the wave just touches the threshold between two peaks. The new inactive gap grows as the square root of the threshold shift. The emitted energy varies smoothly to the accuracy tested. Counting sign changes only at accepted steps can miss the entire gap.
* [First activation](theory.md). In this particular vacuum model the incoming oscillator fluctuations cannot move the first crossing at linear order. Immediately afterward the mean excitation energy begins at sixth order in elapsed conformal time. After a first active interval the protection is lost. [An independent evolution](switch.md) checks the later sensitivity.
* [A failure of linear response](support.md). The square of a real field must be nonnegative. At the tangency even the first three moments of a proposed linearized readout are inconsistent with that requirement for one field. The linearized calculation cannot supply a physical probability that the gap opens.

## Is this a plasma?

The [count and energy laws](counts.md) rule out one route to a global thermal distribution. On eight mean histories the energy probabilities are at least 0.318 in total variation from the zero-chemical-potential Gibbs law at any temperature tested by the continuous bound. Even removing the parity mismatch does not resolve it. Reactions preserving each free energy sector cannot change these probabilities. A [single-oscillator test](single_mode.md) shows the distinction. Uniform redistribution within energy sectors brings four selected number distributions close to thermal for six inputs. It fails for the two reference inputs. This deliberately nonlocal model also suppresses phase information. The next test needs an actual interaction with angular selection rules and a computed rate.

This study uses synthetic data, a prescribed material law, a finite mode cutoff and an already existing geometry. It establishes neither a thermal visible sector nor an observed signal of a higher-dimensional origin.
