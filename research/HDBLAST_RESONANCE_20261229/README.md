# Scattering and the cost of switching on an expanding shell

Ricardo Maldonado · HDblast · 29 December 2026 UTC

[Illustrated report](resonance.pdf) · [Interactive phase test](https://maldonado-research.github.io/HDblast/arrival/#resonance) · [Reproduce](checks.md) · [Previous study](https://doi.org/10.5281/zenodo.25730225)

**The lowest mode fails a necessary thermal test in all eight simulated histories under resonant quartic scattering at unit coupling.** A short local interaction can give a much larger response at weak coupling. But it also excites a completely empty field, and its strongest phase effect survives after removing more than 97% of the incident excitation energy. A change in particle counts can be driven by the switch itself.

HDblast asks whether a higher-dimensional event could have contributed to the hot early Universe. The experiment starts with [two gravitating shells](../HDBLAST_AUTONOMOUS_SOURCE_20261228/README.md) in a five-dimensional anti-de Sitter model. Two equal-energy preparations A and B radiate toward a [receiver](../HDBLAST_SURFACE_FIELD_20261228/feedback.md). Its initially empty quantum field becomes excited above a threshold. We start the new interaction **after the last activation** and use the simulated flight time to receiving radius 4. The modes describe one real scalar field. There are no charged particles in this calculation.

## A clock for a collision

An [earlier experiment](../HDBLAST_ACTIVATION_20261228/single_mode.md) randomized entire energy sectors. Six histories could then pass four individual thermal count tests. Here the first model instead allows only energy-conserving two-particle scattering from a normal-ordered quartic interaction, with both directions and full angular selection. The initially squeezed lowest oscillator always gives an even count. The free thermal product with the same mean excitation energy gives odd counts 34–42% of the time. Any count distribution within 0.01 in total variation must come within one percentage point on that event.

| Source and threshold | Available conformal time | Thermal odd | Odd ceiling at unit coupling | Necessary coupling magnitude, rounded down |
|---|---:|---:|---:|---:|
| A original | 0.12962 | 34.22% | 0.000250% | 419.02 |
| B original | 0.12575 | 34.22% | 0.000235% | 431.70 |
| A lower | 0.01794 | 41.36% | 0.03025% | 39.58 |
| B lower | 0.01985 | 41.42% | 0.03864% | 35.04 |
| A middle | 0.02028 | 41.62% | 0.02965% | 40.13 |
| B middle | 0.02654 | 41.71% | 0.05232% | 30.24 |
| A upper | 0.03936 | 40.87% | 0.04531% | 32.10 |
| B upper | 0.04202 | 40.94% | 0.05250% | 29.85 |

Reference grid of 320 radial cells and 512 complete harmonic levels. Ceilings round up. The threshold multipliers are 1, 0.9025233, 0.91 and 0.9188443, using the [earlier expansion matches](../HDBLAST_INDUCED_EXPANSION_20261228/comparison.md). All four grids preserve a ceiling below 0.0525% at unit coupling. The last column is a necessary condition inside this generator and fixed geometry. It gives no assurance that such a coupling would work or be physically consistent.

* [Moment calculation](moments.md) and [speed bound](projector.md). Subtract phases that have no effect on the measured counts before bounding the speed of the state. The result holds at finite time for the resonant model.
* [Exact scattering examples](block.md) and [Cartesian checks](fock.md). The first family that can create an odd count has three coupled amplitudes and a common return time. Two paths can cancel initially and add later. Its weight in some inputs is tiny.

## The switch can supply energy

The second experiment keeps every frequency term over the actual short interval. An external pulse turns the coupling on and off with the same time integral. The calculation now concerns **the coefficient of coupling squared near zero**, with no extrapolation to unit coupling. A [vacuum calculation](switching.md) gives a lower bound for any sufficiently regular real profile of this area in the uncut free theory. Compressing the interval at fixed mean coupling raises the minimum excitation coefficient as the inverse cube of the duration. The minimizing profile itself gives divergent mean work at this order. We use a smoother finite-work profile for the numerical experiment.

At B's upper match, the [odd-count coefficient](rotation.csv) is 0.00013188. Reversing only the lowest squeeze amplitude at the same clock gives 0.06913, a factor of 524.21, with identical incident number probabilities. The all-vacuum value is 0.0031167. The original input suppresses the response relative to vacuum on all eight histories. The phase reversal enhances it.

The [decisive control](triplets.md) keeps just the squeezed homogeneous oscillator and empties every other wave. Those higher waves remain available for production. This changes the ratio by less than 0.175% across the 32 calculations. The residual effect requires no initial bath of higher modes. A single oscillator probes the entire sphere, and the phase reversal is a controlled preparation, with no established astronomical implementation.

## Replace the external switch with a finite energy source

The [quantum register test](battery.md) lets the field gain only what a finite controller loses, in units of free conformal energy. For the single populated oscillator control, a controller with no coherence between energies makes the phase-flip signal vanish exactly. A coherent controller with energy levels through 50 can reach the B upper ratio. Reproducing **both** response coefficients to within 10% requires levels through 270. The [explicit states](register.csv) and [smaller-cap exclusions](register_check.py) distinguish a large ratio from a large signal.

This energy-conserving unitary imports the pulse spectrum by construction. It leaves open how a local source could generate those transitions in the available time.

## What would change the conclusion?

A local measurement during production, extra species, an always-present interaction or a physical source of work can change the test. Next give the coupling a dynamical source with a finite energy budget. Compare each incident state to vacuum and to the single excited oscillator at the same initial source energy, evolving the geometry and the controller together. Check work, inverse production and local stress before using a thermal description. The present tests establish neither a plasma nor observational support for a higher-dimensional origin.
