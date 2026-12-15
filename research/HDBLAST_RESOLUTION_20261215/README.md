# Which energy measurements tell us the direction of transfer?

Ricardo Maldonado · HDblast · 15 December 2026 · [Two-page brief](brief.pdf) · [Interactive detector comparison](https://maldonado-research.github.io/HDblast/resolution/) · [Zenodo](https://zenodo.org/records/25229469)

**Even if most conversions gain energy, the mean can fall.** In one explicit scattering example, two incoming quantum states agree on the fraction of pairs above the parent energy, about 58%. They also agree on the probability of conversion, the incoming kinetic mean and variance and the complete free arrival-time distribution at the entrance. Their mean shifts per conversion have opposite signs. The size of each gain or loss matters.

## If the incoming state is unknown

**For every finite list of fixed sharp pair-energy thresholds, there are two allowed states with the same probability in every bin and opposite signs of mean energy transfer.** The other equalities above still hold. This is a statement about exact probabilities for a fixed, regulated Hamiltonian. Repeated independent bin labels have identical laws. Free entrance timing is a separate distribution. No assertion is made about joint timing and energy data.

The states can depend on the chosen thresholds. There is no uniform lower bound on the hidden shift. For example, in a histogram with maximum bin width $w$, the midpoint approximation to the mean has absolute error at most $w/2$. Sufficiently fine bins can therefore determine a sign separated from zero by a known margin.

1. The [two-bin counterexample](basis.md) gives explicit incident densities and bounds each shift magnitude between 0.32 and 0.54 parts per billion of the parent energy. Its [interval calculation](basis.py) places a determinant strictly below zero, even after allowing for repeated scattering.
2. The [upper thresholds](bins_limit.md) give distinct square-root onsets. A smooth polynomial change to the incident density can preserve all their counts while changing the mean.
3. [Continuing the exact amplitudes](continuation.md) in incident energy isolates the remaining interior cuts. The threshold at the parent energy needs the determinant from step 1. Together these arguments cover any fixed finite partition.
4. A **calibrated mean** directly gives the sign. Even a single bit per event suffices in principle if one independently draws each threshold uniformly over the entire continuous support. A complete ideal upper spectrum also determines the incoming energy density, although inversion is unstable. The [inverse analysis](inverse.md) gives the proof and sampling limits.

## If only two known states are possible

Return to the **different** [original timing packets](../HDBLAST_TIMING_20261215/README.md), with estimated shifts of ±3.39 parts per billion. A detector can identify the packet and use the model to infer its sign. The answer depends strongly on the measurement.

| Measurement | Sufficient independent sample for error under 5% | What the sample counts |
|---|---:|---|
| [Three energy ranges](design.md), ideal resolution | 15,800 | Conversions |
| Same ranges, bounded errors up to 0.001 gap units | 150,000 | Conversions |
| [Fourier phase](phase.md), arbitrary fixed energy offset with exact scale and no random error | 590,000 | Conversions |
| [Outgoing source momentum](recoil.md), with access to every outgoing source | 529 | Incident trials, almost all unconverted |

The first test fails at 15,500 conversions even with the best equal-prior decision rule for that bit. Each row is a sufficient bound under its own conditions. Measuring the outgoing source can reveal the initial preparation even when no pair was produced. That comparison does not establish an energy gain per pair.

[Certified probabilities](bins.md) show at least four individual thresholds with identical rates for the timing packets. The [spectrum calculation](projector.md) and [detector study](design.md) quantify how calibrated resolution affects a model-specific test. The interactive estimates use idealized independent responses. They are separate from the interval bounds above.

## Reproduce

Keep the [timing directory](../HDBLAST_TIMING_20261215/) and the [chart](../../site/resolution/index.html) in their relative locations. The [workflow](../../.github/workflows/resolution.yml) pins Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0. From this directory run

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B replay.py
~~~

The [runner](replay.py) repeats the timing certificate, the determinant and interval bounds, the independent scattering estimates, binomial tests and numerical refinements. It compares 126 estimates against enclosures, checks the phase angles, verifies the 28 chart settings and audits the sample thresholds by a second algorithm. Interval conclusions rely on the given analytic bounds and arithmetic implementation. Floating-point agreement alone supplies no proof. The optional [brief generator](brief.py) additionally needs ReportLab and DejaVu fonts.

## Physical scope

This is an AI-assisted theoretical study without external peer review. All examples keep the [finite quantum source](../HDBLAST_WORK_20261215/clock.md), interaction length, incoming band, coupling and cutoff fixed. The model conserves total energy. A positive shift means the auxiliary coordinate supplied energy to the pair. Inferring the sign of that exchange from a population count can fail even with exact counts.

The calculation supplies no observational evidence for a higher-dimensional origin of the hot Big Bang. It describes a static single-conversion experiment. It does not establish thermalization, an expanding plasma or a regulator-independent effect. An expanding calculation should track the source energy, pair energy and the work of expansion together and test whether inverse reactions erase the transfer.

[License](LICENSE) · [Program](https://maldonado-research.github.io/HDblast/)
