# Can resonant scattering thermalize the released field?

Ricardo Maldonado · HDblast · 29 December 2026

[Illustrated report](blocks.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#blocks) · [Reproduce](checks.md) · [Previous study](../HDBLAST_PROBE_20261229/README.md)

**A specific two-particle state rules out free thermal equilibrium for the resonant models tested here.** The result survives adding arbitrarily many initially empty harmonics. It requires conservation of the joint particle-number and free-energy distribution and support on angular singlets. A short local interaction can violate those assumptions. We quantify one reason that such a violation matters.

HDblast proposes that a higher-dimensional pulse could supply energy to the early Universe. Here we test whether a field released from a quantum pump on a self-gravitating shell could lose memory of its preparation. The [launch](../HDBLAST_PAIR_20261229/model.md) and [release](../HDBLAST_PROBE_20261229/clock.md) are model calculations. No cosmological data are fitted. A field of paired quanta, an oscillator in a coherent state and a thermal plasma have different statistics.

## A test that survives additional levels

The probability of a particular rotationally symmetric pair in the four frequency-two oscillators is at most **2.195%** in any mixture of free Gibbs states with a common geometric ratio within that level. For the offset preparation it stays above **7.185%** in any evolution satisfying the stated conservation and symmetry conditions. Consequently, even with extra initially empty harmonics, such an evolution cannot approach that thermal family arbitrarily closely. For the offset example the protected sector must lose at least **4.99 percentage points** of probability before an exact match is possible. The [derivation](higher.md) gives the corresponding test with a nonzero tolerance.

| Full grid | Pair probability at least | Lower bound on trace distance from free thermal mixtures, three levels | Lower bound with extra vacuum levels |
|---|---:|---:|---:|
| Centered pulse | 11.878% | 0.11290 | 0.10179 |
| Offset pulse | 7.185% | 0.06830 | 0.04991 |
| Switch alone | 9.789% | 0.09305 | 0.07595 |

Trace distance quantifies the greatest difference in outcome probability over measurements. Accessing the pair may require a collective measurement. A local detector need not see it. A [separate inversion test](obstruction.md) addresses some equilibrium models restricted to angular singlets. Other observables may relax, and additional conserved quantities may call for a different equilibrium comparison.

## What the scattering actually does

Start with the preceding study's 14 oscillators and its release of duration 0.15 in conformal time. Compare the centered and offset drives with the same switch on the interacting ground state. Use only $2+2\leftrightarrow1+3$ for this calculation. The area $\theta$ is integrated coupling after release. Its illustrative value 0.15 is independent of the release duration.

| Full grid at area 0.15 | Odd lowest count as released | Odd after independent level phases | Change in mean lowest count as released |
|---|---:|---:|---:|
| Centered pulse | 8.43–8.45% | 4.92–4.94% | +0.01014 to +0.01189 |
| Offset pulse | 17.68–17.93% | 11.15–11.36% | +0.03878 to +0.07313 |
| Switch alone | 13.40–13.56% | 8.27–8.41% | +0.02324 to +0.04483 |

These [numerical intervals](paths.csv) cover omitted particle-number and energy blocks. They exclude preparation error, propagation roundoff and additional interactions. At the same grid resolution the centered pulse lies below the control and the offset pulse above it on all four grids. The centered mean initially decreases, as shown by the [earlier expansion](../HDBLAST_PROBE_20261229/scattering.md), yet exceeds its initial value by area 0.10. The sign of an initial rate coefficient can mislead at finite coupling.

* The [calculation](method.md) follows the forward and inverse reactions through 454 blocks. A [Cartesian calculation](cartesian_blocks.md) checks the small blocks independently.
* A [quarter turn of the first oscillator](dark.md) before exchange, leaving all input counts unchanged, caps odd counts at **0.01485%** in the full offset example for every area. A common free delay cannot do this. The effect also occurs for the switch alone.
* A [local quartic interaction](local.md) changes the argument about exact returns. The sectors used in the earlier proof now return at area $2\pi$. A different sector prevents exact global return in the three-level resonant truncation. This still allows arbitrarily close returns.

## What changes on a short clock?

The [expansion clock](../HDBLAST_PROBE_20261229/clock.md) leaves less than 0.36 in conformal time on the specified branch after the switch. At weak coupling, for a nonnegative local quartic pulse fitting that window, one particle-producing outcome has a leading probability coefficient **over 12.66 times** the resonant odd-count coefficient across the recorded inputs, including [the two higher-frequency contributions](extension.md). This uses measurements of particle number and free energy before and after the interaction. The initial measurement preserves coherence within each sector. It can change the response relative to an unmeasured state. No net heating rate follows.

**Next test.** Keep the relative phases between sectors, compute the work and normal stress of the local interaction and follow the protected pair during the remaining expansion. Check whether its population can fall fast enough under transitions that change particle number, then test equilibration of other observables with inverse reactions included. The results here establish no thermal plasma, unique blast signal or observational confirmation of the proposed origin.
