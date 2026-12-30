# Can a fluid and particles imitate the wave?

Ricardo Maldonado · HDblast · 30 December 2026 UTC

[Illustrated report](report.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#mixture) · [Reproduction and sources](checks.md) · [Previous edition](https://doi.org/10.5281/zenodo.25777858)

**A mixture that matches every component of the stress at an event can fail to follow the same history.** We test an alternative to a classical scalar pulse in a round five-dimensional bulk. A moving shell receives the pulse, exchanges energy with it and reacts gravitationally. We ask whether a stiff fluid and a massless gas could reproduce the full matter stress in the same geometry. A stiff fluid has pressure equal to its rest energy density.

## What the calculations show

1. **The start of the pulse.** An initially empty receiver in the [wave model](../HDBLAST_SUPPLY_20261230/checks.md) cannot respond without a period of negative bulk pressure along the shell. At the sampled minimum near radius 2.10 the pressure is about −35% of the energy density. Free particles and a positive stiff fluid have nonnegative spatial stresses at any velocity. Even massive particles cannot fix this sign. [Proof and checks](exchange.md)
2. **A later event.** Between radii 4 and 4.75, a fluid at rest relative to the shell plus massless particles matches the wave's entire stress tensor separately at all 5,732 original samples. At least 61.95% to 71.26% of the energy must lie outside the free particle sector, depending on the event, if the extra matter obeys the dominant energy condition. [Sharp local bound](local.md)
3. **Following the pulse.** Allow the fluid to move at any radial speed. If the sectors conserve energy and momentum separately and the tested bounds hold continuously, the fit cannot last 0.050 in shell proper time. The sampled span exceeds 0.35. Integrating from the most favorable initial rapidity gives a first sampled failure near radius 4.05. An interacting alternative would need a dimensionless weighted force integral above 3.31 under the same conditions. [Transport equation and force](transport.md)
4. **Compatibility at a point.** A smooth velocity field must have commuting mixed derivatives. Conservation gives a quadratic condition with no admissible root on the reconstructed wave data. The result also covers any traceless remainder satisfying the null energy condition under the same assumptions. Four radial scalar controls pass. [Derivation and controls](compatibility.md)

## How much depends on numerical resolution?

| Radial cells | Later events | Largest relative derivative discrepancy | Earliest sampled failure in elapsed time |
|---:|---:|---:|---:|
| 320 | 1,911 | 11.14% | 0.02584 |
| 640 | 3,821 | 5.67% | 0.02583 |
| 1,280 | 7,641 | 2.00% | 0.02583 |

Each grid covers three related drive settings. The discrepancy compares a six-point bulk derivative to the wave-equation value at the wall. The last column takes the shortest time across drives from the first tested node near radius four. Values are rounded to nearest. [Derivative tests](radial.md) · [Integration results](transport.csv) · [Finer-grid repeat](fine.csv)

The 13,373 events are samples from related numerical solutions. They cannot certify bounds between nodes or on the continuum solution. The proof concerns a specified alternative under the stated hypotheses. No particle distribution was evolved independently. A model required to match only the shell's motion, flux and normal pressure has more freedom. In particular, the [echo study](../HDBLAST_ECHO_TEST_20261230/README.md) does not give an instrument that directly measures the required spatial derivatives.

The next test should give that alternative its own gravity and a boundary rule fixed before fitting. Compare its predictions for the earlier echo experiment, outgoing energy, momentum and wall charge. Other matter with tension, interacting components or a different preparation may avoid the obstructions here. The work provides no observation of a higher-dimensional trigger for our Big Bang.

[License](LICENSE) · AI-assisted theoretical and numerical research.
