# Can thermal radiation brighten a late pulse?

HDblast · 26 December 2026 · [Five-page report](bands.pdf) · [Reproduce](checks.md) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#bands)

**In this model, changing the directions of a finite band of radiation brightens a late interval by 5.73% at fixed emitted power. The previous interval dims by 3.83%, and the total energy delivered by closing falls by 0.0795%.** Timing and expansion work matter when interpreting a pulse. These are simulations of an idealized boundary in five-dimensional gravity. No astronomical data enter the calculation.

## The comparison

Two identical stationary emitters feed an expanding, perfectly absorbing spherical wall from its two sides. Keep the initial geometry, power at every emitter age, angular width, wall law and exposure times fixed. In one run briefly tilt the inner edge of the band away from the outward normal. The [required emitter pressure](launch.md) changes with the normal force. All directions gravitate together, and the metric and receiver evolve separately in each run.

The cleanest pair uses a gradual turn-on over 0.1 emitter time units, reference hemisphere power $K=800$ and peak inner-edge deficit $\delta=1-\cos\theta_{\rm inner}=0.004$ (about 5.13°). Both start from the same stationary vacuum configuration.

| Receiver quantity | Unsteered | Steered | Relative change |
|---|---:|---:|---:|
| Earlier mean power per area | 1.1532093 × 10⁻⁵ | 1.1089896 × 10⁻⁵ | −3.834% |
| Late mean power per area | 8.6899023 × 10⁻⁷ | 9.1877883 × 10⁻⁷ | +5.729% |
| Closing surface density | 3.0354162 × 10⁻⁶ | 3.0364971 × 10⁻⁶ | +0.0356% |
| Cumulative input | 0.26540790 | 0.26519692 | −0.0795% |
| Expansion work | 0.21302725 | 0.21279758 | −0.1078% |
| Stored energy | 0.05238065 | 0.05239934 | +0.0357% |

The last three quantities are per unit solid angle. Less work compensates for the smaller cumulative input. The [raw gradual results](gradual.csv) also give late gains of 5.102% and 7.276% for $\delta=0.0036$ and 0.005. These are chosen scenarios, with no fit to observations.

## Why change the angular model?

The [single-direction calculation](../HDBLAST_OBLIQUE_TRANSPORT_20261226/README.md) gave a 5.6824% late increase for a 4.28° peak tilt. Its exact combination of pressure and power [fails a thermal capacity test](../HDBLAST_OBLIQUE_TRANSPORT_20261226/width.md). We let the band occupy a finite interval in $\sin^3\theta$ and solve for a different pressure. Simply using the old angle as the inner edge of the wider band gives only a 4.03% increase over radial emission in the sharp-launch comparison.

| Sharp launch at $K=800$ | Late mean | Change from radial | Change from unsteered band |
|---|---:|---:|---:|
| Unsteered band | 8.384739 × 10⁻⁷ | −0.157% | 0 |
| Old tilt | 8.736227 × 10⁻⁷ | +4.029% | +4.192% |
| $\delta=0.0035$ | 8.859799 × 10⁻⁷ | +5.500% | +5.666% |
| $\delta=0.0036$ | 8.877761 × 10⁻⁷ | +5.714% | +5.880% |

The last two rows fall on opposite sides of the old benchmark under either comparison. The [sharp runs](cases.csv) isolate angular effects but require a pressure jump if preceded by a stationary vacuum. The gradual pair above removes that jump. Compare within a launch history. Changing the preparation also changes the baseline.

## What the calculations establish

* [Thermal ports](ports.md) and [gradual launch](launch.md) bound power, pressure, internal storage and local entropy demand through emitter age 0.8. The wider band's full hemisphere stays below 4350 in the continuum, within the earlier ceiling of 4484. The narrower $K=4000$ sensitivity runs exceed that ceiling at launch. The fixed angular prescription eventually runs short of power.
* [Spherical harmonics](modes.md) supply enough power with continuous normal frequencies for a [slightly shifted band](shift.md) at an illustrative temperature scale. Both transport solvers retain the 5.73% gain. This test excludes the monopole.
* [Common gravitational field](flow.md) derives a signed balance for the spread of impact parameters. It includes energy still in flight. The inequality holds for regular outward streams and constrains integrated fluxes, leaving room for a temporary local increase.
* [Source labels](method.md) and an [independent retarded grid](retarded.md) agree on the effect, including [gradual turn-on](ramp_check.md). Numerical agreement does not enclose the exact transport solution.

## What could change the conclusion?

A [uniform loss test](loss.md) puts the available power margin at 0.63180% to 0.63183% for the prescribed gradual continuum pair. With discrete spherical harmonics and a translated band, 0.57% loss still leaves enough power, while 0.635% fails. These are limits for retaining the prescribed history.

The spectral gates and negligible-entropy store are stipulated. Compute transmission with a finite response time, actual mode spacing, diffraction and loss. If the available modes cannot jointly carry the required power, normal stress and entropy, the proposed source fails. Compare timing changes from a different luminosity history before attributing a measured brightening to direction.

Even if this source can be realized, the receiver's assumed absorption and equation of state require a separate microscopic calculation. A coherent field, collisionless radiation and an equilibrated visible plasma are distinct. This example supplies no evidence that a higher-dimensional blast initiated our universe.
