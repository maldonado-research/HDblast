# Where does the extra pair energy come from?

Ricardo Maldonado · HDblast · 15 December 2026

[Two-page brief on the timed models](brief.pdf) · [Autonomous clock](autonomous.md) · [Interactive energy comparison](https://maldonado-research.github.io/HDblast/unitary/) · [Numerical table](release.csv) · [Zenodo](https://doi.org/10.5281/zenodo.25241420) · [License](LICENSE)

HDblast asks whether a higher-dimensional event could supply the hot initial state of our universe. Here we examine one step after an energetic parent has been prepared. When it produces two particles over a short time, their average energy can exceed the energy of the parent. **What pays for the difference?**

We start with an empty pair sector and evolve the amplitudes for conversion and return together. We can track the energy of the interaction, the parent and the pairs throughout. The calculations describe idealized quantum systems. They provide no observational evidence for a higher-dimensional event.

## Main results

1. **An interacting pair can appear to carry extra energy.** In the [constant example](energy.md), negative interaction energy exactly offsets the gain. With a squared sine pulse the source supplies the gain as work. At cutoff 2 and strength 0.015 the pulse yields a pair with probability 0.0042472. The work per conversion is about 6.04% of the initial parent energy. A separate [continuum bound](driven.md) puts this cost above 6% at every positive strength through 0.015 for this pulse and cutoff.
2. **A short release with no additional energy is tightly constrained.** For a specified separable channel, duration at most 98.064 and an initially empty continuum, the [normalized yield](threshold.md) is below $4\times10^{-43}$ if the mean free pair energy cannot exceed 0.5. The normalization divides probability by the time integral of the squared coupling. The result allows arbitrary complex time dependence. The same rounded bound holds with the indicated slow expansion of a single parent level and nonpositive interaction work. For ordinary pulses of one sign a separate estimate proves a positive work cost under a limit on integrated strength.
3. **Extremely small and zero are different outcomes.** With a hard cutoff a [17-bin complex envelope](example.md) meets the mean energy constraint with normalized yield near $1.18\times10^{-57}$. It is a mathematical example with extreme cancellation. Its preparation by a physical parent has not been shown. The [sensitivity calculation](threshold.md) also shows how little of the strongest guarantee survives uncertainty in the spectral amplitude.
4. **A stored excitation changes the energy budget.** In a [separate two-level model](reservoir.md) with cutoff 0.04, releasing about 2.78% of the parent energy from storage per conversion allows zero mean switch work. At strength 0.015 the conversion probability is about 0.0023471. The proof gives a unique balancing gap within a stated bracket and a normalized yield above 0.21 there. A clock still times the pulse and work still fluctuates.
5. **The timing can come from within a closed Hamiltonian.** In the [autonomous extension](autonomous.md), a clock wave packet passes through a fixed interaction region. At time $5U$ the joint probability of a pair and a clock beyond the region is above 0.176%. At a unique gap in the stated bracket the clock has unchanged mean energy but greater energy variance. The clock starts with about 16 times the parent energy. The construction requires this preparation and proves a finite-time result.
6. **One clock can pass several prepared sites.** With [1,000 distinct sites](sequence.md) the probability of at least one pair with the clock past the last site at readout exceeds 82.8%. Each site has its own parent and store. The assumed clock energy is comparable to that of all 1,000 parents combined. The sites share a clock but have no common bath. This bound concerns one or more conversions among many trials.
7. **Waiting need not liberate the particles.** With constant coupling a [state below threshold](bound.md) can retain a large fraction of the original parent. At cutoff 2 and strength 0.015 the probability of finding the bare parent tends to about 76.96%. Reducing the strength to 0.005 gives a limiting probability below $3\times10^{-10}$. Both are properties of the chosen continuum at fixed bare energy.

## Relation to earlier work

The [previous finite-duration calculation](../HDBLAST_FEEDBACK_20261215/window.md) selected the angular weight used here. Its [expanding spinor extension](../HDBLAST_FEEDBACK_20261215/spin.md) treated the free parent mode to first order in the production vertex. The [earlier work balance](../HDBLAST_WORK_20261215/work.md) and [autonomous scattering coordinate](../HDBLAST_WORK_20261215/clock.md) used different channel weights. The present calculation includes repeated coherent conversion in a bounded single-pair model. It cannot be used as a multiplier for the [previous stimulated-emission estimates](../HDBLAST_FEEDBACK_20261215/README.md), which use populations, scattering and different dynamics.

The Hamiltonian belongs to the Friedrichs–Lee family. See [Giacosa](https://arxiv.org/abs/2001.07781) on decay models, [Facchi, Ligabò and Lonigro](https://arxiv.org/abs/1910.05957) on spectral properties and [Lonigro](https://arxiv.org/abs/2109.02939) on bound states and resonances. [Zhang, Xin and Chen](https://arxiv.org/abs/2512.17207v1) study multiple levels, and [Al-Qaiwani and Petrat](https://arxiv.org/abs/2607.29485) analyze how decay emerges from discrete spectra. The continuum limit matters for late-time survival. [Kamada and Sakurai](https://arxiv.org/abs/2609.08420v1) consider a distinct cosmological problem of coherent condensate decay.

The trade between concentration and yield has precedents in the superoscillation literature, including [Katzav and Schwartz](https://arxiv.org/abs/1209.6572), [Schwartz and Perlsman](https://arxiv.org/abs/1402.3089) and [Kempf and Prain](https://arxiv.org/abs/1510.04353v1). Here the constraint is a one-sided first energy moment of an emitted continuum. The proofs and numerical checks below concern that particular constraint. No priority claim is made.

**Next priority.** Test the sequence at fixed total resources. Bound the correlations of the actual outgoing particles, and ask what changes when they share final states and can scatter. Compare the finite-time construction with scattering at long times, then include expansion and a physically derived interaction spectrum. Many particles, scattering, inverse reactions in a bath, plasma formation and any higher-dimensional production mechanism remain open.

## Reproduce the study

Use the repository or extracted archive with the original directory structure. The [workflow](../../.github/workflows/unitary.yml) uses Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0.

~~~sh
cd research/HDBLAST_UNITARY_20261215
sha256sum -c SHA256SUMS
python3 -I -B replay.py
~~~

[Replay](replay.py) runs the rational and interval checks, the independent high-precision construction, two time evolutions, the energy-store comparison, the one-site and shared clock inequalities and all 12 embedded chart rows. The [PDF generator](brief.py) additionally uses ReportLab 4.4.9. To rebuild the brief run **python3 -I -B brief.py**. These are AI-assisted theoretical results. Independent review and reproduction are welcome.
