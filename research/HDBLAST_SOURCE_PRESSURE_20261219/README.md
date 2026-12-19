# Can the emitter turn down its light?

**Ricardo Maldonado · HDblast · 19 December 2026**

[Five-page brief](pressure.pdf) · [Interactive schedules](https://maldonado-research.github.io/HDblast/arrival/#pressure) · [Data](cases.csv) · [Checks and sources](checks.md) · [Version history](https://doi.org/10.5281/zenodo.17088132)

A shell that emits less early on retains more mass and can send a brighter pulse later. Can the matter in the shell make that change? In this model **a source whose pressure depends only on density, with slope at most one, cannot reduce its emission from the saturated start**. A pressure controller can. A proposed thermal mechanism then faces an additional entropy constraint.

## What the wall receives

Take two identical stationary emitting layers at radius 1.8, each with an outgoing radial null stream in a five-dimensional Vaidya–anti-de Sitter gap. The expanding spherical wall with tension $9/8$ absorbs both streams. Follow the [same early history and junctions](../HDBLAST_LATE_RECEPTION_20261219/radial.md) through the first possible gravitational return. Allow the source pressure to change after that at a rate of magnitude at most $P$ per unit **emitter proper time**. The anti-de Sitter length and light speed are one.

At wall ages 3.671418 to 4.671418 after first reception, compare the mean incident flux per area with uninterrupted maximum emission. The right column compares stored radiation density at closing. The two measurements answer different questions.

| Pressure rate limit | Mean flux change | Closing density change |
|---:|---:|---:|
| 0.25 | +0.99% | −1.72% |
| 0.5 | +2.86% | −5.34% |
| 1 | +5.18% | −10.97% |
| 2 | +6.46% | −15.15% |
| 4 | +6.97% | −17.31% |

These numerical optima leave a lower final density in every displayed case. At $P=1$ the light goes out on the ray arriving at age 2.78101, resumes at 2.99029 and reaches full power at 3.67959. At $P=0.5$ the source turns upward while still emitting. Expansion work and the earlier shortfall both enter the receiver's energy balance.

## How to tell the mechanisms apart

1. **Measure the pressure demand.** The [previous study](../HDBLAST_LATE_RECEPTION_20261219/exposure.md) limited the arriving power fraction to a rate of two per unit wall time. [Replaying it](cost.md) needs a peak pressure rate near 1.57438. [Matching just the 5.68% gain](match.md) needs about 1.22039, a **22.48% reduction** with a different history. An integral alone cannot identify the source. The numerical difference in closing density is only about 0.00256 percentage points of the reference.
2. **Check the material.** Any qualifying schedule must generate a [pressure deficit](material.md) at least about **38.5%** of the source density at the return. No single-valued density law with the stated slope can do so. An additional internal variable or external influence must be specified.
3. **Account for the entropy.** In [one two-component model](entropy.md), a thermal stiff fluid can store energy in a component with negative pressure. A finite entropy allowance per emitted energy forbids a complete shutoff. The pressure optimum at the earlier target requires one. Even allowing arbitrarily rapid changes, [ideal one-way bosonic channels at the material temperature](channels.md) as the only entropy outlet allow at most about **3.29%** extra mean flux. The thermal assumption is testable and optional. The geometry alone assigns no entropy to radiation.

## How the limit was obtained

The [reduction](reduction.md) proves that the optimal histories lower pressure as fast as allowed, wait if emission reaches zero, then increase pressure as fast as allowed and follow the full-power limit. The [turn occurs before opening](interior.md), with full power reached strictly inside the window. The [maximum increases continuously and strictly](value.md) with the allowed rate. The minimum rate for a target is unique within the specified range. Uniqueness of the best turn is open.

The [search](search.md) bounds all intermediate turn times analytically and integrates the source clock numerically. A [separate calculation](independent.md) propagates the return and evolves on the wall clock. See [checks](checks.md) for reproduction commands. The brief illustrates the pressure cases. The entropy and channel tests are separate technical supplements.

## What remains open

This AI-assisted theoretical study presumes an emitting shell, an expanding wall, perfect absorption and a specified early history. It supplies no creation mechanism, demonstration of angular stability, microscopic realization of the required control, proof of plasma formation or observational evidence for a higher-dimensional origin of the Big Bang. The next test is to specify the modes and conversion law of one emitter and enforce power, entropy and pressure limits simultaneously before following relaxation in the receiver.
