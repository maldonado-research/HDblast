# Can the expanding shell distinguish two pulses amid quantum fluctuations?

Ricardo Maldonado · HDblast · 28 December 2026

[Illustrated report](induced.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#induced-expansion) · [Reproduce](checks.md) · [Previous study](https://doi.org/10.5281/zenodo.25704667)

**It depends strongly on the receiving material.** In these simulations, two equal-energy preparations send scalar waves through a five-dimensional gravitating region to an expanding shell. At the reference coupling, tracking the change in expansion gives a much clearer difference than measuring the rate at radius 3.75. Lowering the threshold for particle production by around 8–10% can erase that advantage even when the two receivers remain identical.

The [previous experiment](../HDBLAST_SURFACE_FIELD_20261228/README.md) produced a small population of quanta in an initially empty field. It found large fluctuations in that field's integrated energy. How much of that uncertainty reaches the expansion itself? Here the same two vacuum quadratures per harmonic level drive force, energy and pressure throughout each history. We differentiate the entire coupled system to first order, including the changing times at which the expanding shell reaches each radius.

## One field on each shell

The comparison uses the absolute difference of the two model means divided by the predicted root-mean-square fluctuation of that difference. The histories are independent. The only noise included in this table is the linear response to the conformal vacuum. All quantities use the simulation's anti-de Sitter units.

| Measurement | A minus B | Fluctuation of difference | Ratio |
|---|---:|---:|---:|
| Quantum energy density at 3.75 | +2.38 × 10⁻⁹ | 2.79 × 10⁻⁵ | 0.000085 |
| Expansion rate at 3.75 | −0.00002041 | 0.00004876 | 0.418 |
| Total matter density at 3.75 | +0.00006813 | 0.00002652 | 2.57 |
| Adjacent bulk mass from rate and density | −0.03418 | 0.00632 | 5.41 |
| Percent change in expansion from 3.5 to 4 | −0.06485 points | 0.00371 points | 17.49 |

The last comparison was chosen after inspecting the histories. It benefits from correlated fluctuations at the two radii. **17.49 is an exploratory model ratio.** It carries no statistical significance for an astronomical observation. The [receiver tests](comparison.md) include two different threshold choices for which B reproduces A's mean percent change. At the same settings applied to both A and B, the ratios drop to **0.53 and 0.62**.

A [mathematical bound](design.md) asks whether combining the percent change, the intermediate rate and the reconstructed mass can protect the comparison against uncertainty in B's receiver. For 15 B settings the best worst-case ratio of one fixed linear combination is 1.23 on the reference grid and 1.22 on the finer grid. Hypothetical independent rate errors of 200 parts per million push both optima below 0.84. It allows no conclusion about all possible observables or all source mechanisms.

## How to inspect the result

1. [Derive the covariance](response.md) from the vacuum kernel and the retarded response. [Check the gravitational comparison](comparison.md), including why sharing a random input across otherwise independent histories creates an artificially small uncertainty.
2. [Inspect the paired measurements](pairs.csv), [derivative columns](gradients.csv) and [balance errors](defects.csv). Two tests use independent radial evolution and finite differences at [one radius](independent.md) and [two radii](ratio_uniform.md).
3. [Check the limits of the joint readout](design.md) and [review numerical precision, commands and primary sources](checks.md).

## Interpretation

The incoming pulse, source preparation, wall material, field content and coupling are assumed. The calculation treats a round receiver, a finite number of harmonics and a chosen energy subtraction. Large stress fluctuations can invalidate linear predictions even when the discretization tests pass. Local anisotropies, intrinsic metric fluctuations and nonlinear quantum corrections remain open. The free radiation in the earlier calculation retained a nonthermal spectrum. Neither that result nor this response calculation establishes a hot plasma, a physical source for the pulse or a higher-dimensional origin of the Big Bang.

The next test should constrain the receiver independently of the pulse comparison. In particular, check the predicted duration of the interaction and the nonlinear response of the two matched settings before using these ratios to infer anything about a source.
