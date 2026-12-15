# Can the particle gas heat visible matter?

Ricardo Maldonado · HDblast · 15 December 2026

[Two-page brief](brief.pdf) · [Interactive heating histories](https://maldonado-research.github.io/HDblast/portal/) · [Zenodo archive](https://doi.org/10.5281/zenodo.25222231) · [Previous study](../HDBLAST_SEQUENCE_20261215/README.md)

**Giving all 160 parent particles exactly the same mass can prevent the simplest visible decay mechanism from working.** Only three independent combinations can couple directly to the three lepton flavours through the chosen interaction. Starting with equal populations, at least 157 of 160 combinations are protected from direct decay. A small spread of masses can change the outcome.

In HDblast, a hypothetical event in a higher dimension excites a field on an expanding shell. We study a later stage using homogeneous four-dimensional gravity. The field can produce a gas of heavy neutral fermions. We ask whether their decays into leptons and Higgs particles can supply visible radiation while leaving an earlier hidden fluid sufficiently dilute.

The [last study](../HDBLAST_SEQUENCE_20261215/bridge.md) found that converting 98.90% of nonhidden radiation into visible matter would suffice for an illustrative target in a particular set of late histories. It left the conversion mechanism open. Here we test a specific candidate. We take **0.10 equivalent neutrino species** as a trial ceiling for extra radiation under an ideal entropy convention. The ceiling is a modeling choice.

## What we found

| Question | Conditional answer |
|---|---|
| [What if all parent masses coincide?](flavor.md) | At least 98.125% of an initially uniform population cannot decay directly in the three-channel model. Other interactions could remove pairs. |
| [Can splitting the masses help?](flavor.md) | Yes. In a vacuum example with 1% full mass spread and fractional width $10^{-6}$, the mean lifetime is 1.000093 reference lifetimes. At width $10^{-4}$ it rises to 1.8442. |
| [What happens in the first 64 bursts?](trace.md) | On the 40 input histories the heavy gas and visible radiation together stay below 535 parts per million of the nonhidden energy, conditional on the formation and inverse reaction bounds. A bare mass adds a nonnegative term to the earlier dilution inequality. |
| [Can the gas still empty if the bath recreates particles?](theorem.md) | Yes at late times in the independent-species equations. A [matrix extension](mixing.md) permits shared decay channels with split oscillation phases. It keeps common kinematics for energy exchange. |
| [What happens to the hidden radiation?](match.md) | With an energy-preserving change of equations at one of three assumed rates and eventual transfer, the extra radiation stays below 0.067454 in 120 matching tests. These are bounds on 40 initial histories. |
| [Does heating just follow the vacuum lifetime?](transport.md) | No. In a separate example at fractional width $10^{-6}$, 50% visible energy takes 5.14 e-folds for one-way decay and 7.62 with inverse reactions and trial thermal masses. |

## How to interpret the timing

The [interactive chart](https://maldonado-research.github.io/HDblast/portal/) follows 12 comparisons starting with an empty gas at $H/\Gamma_0=20$. Set the parent mass to 1% of the field mass. Vary the fractional parent width and the reaction law. The timing calculation approximates the species as independent. It is invalid for exactly degenerate parents sharing only three decay channels. The [vacuum lifetime](flavor.md), [late matrix proof](mixing.md) and simulated histories answer different questions.

With rapid inverse reactions the bath can recreate heavy particles until it cools enough. An [equilibrium estimate](match.md) predicts that going from 50% to 99% visible energy requires 1.0595 e-folds of expansion. Four faster reversible examples give about 1.0593. The slowest cases take about 0.965 e-folds across that interval and are substantially colder. A separate [emission-time calculation](check.md) checks the one-way histories. The reversible rates also pass direct angular integration tests.

**The history before heating matters for observations.** With the previous field mass held fixed, the faster reversible examples reach 50% visible energy at about $2.63\times10^9$ GeV. A TeV-scale transition would have to describe another epoch or use different parameters. For a fixed, already emitted, freely propagating signal the [redshift calculation](match.md) gives 0.049–0.107 times the frequency inferred for immediate conversion at the first field zero. Applying the result to data would require a new expansion and perturbation calibration.

## Where the calculation can fail

* The early formation envelope, the switch to an averaged late field and the incoming phase prescription are assumptions. We have no continuous quantum solution from the higher-dimensional event through that switch.
* The bath is treated as instantly equilibrated at zero chemical potentials and 106.75 energy degrees of freedom. Inverse reactions, time dilation, quantum statistics and trial thermal masses are included in the corresponding tests. Scattering, medium-induced flavour dispersion, changing bath content and nonequilibrium visible distributions could materially change the result.
* The 160 species and their mass pattern are hypotheses. We assume no net particle excess. We do not predict neutrino masses, a matter asymmetry, or a measured excess of radiation. The calculations leave the origin of the Big Bang open.

**Next discriminating calculation.** Evolve split fermions together with separate lepton and Higgs distributions starting from an empty visible sector. Test whether scatterings build the assumed thermal bath before inverse production matters. The equilibrium interval and the protected-state fraction supply quantitative checks at opposite limits.

## Literature and related work

* [Bernal and Fong](https://arxiv.org/abs/2609.17681) study Pauli-limited heating through right-handed neutrinos. [Zhao](https://arxiv.org/abs/2610.17084) studies how decay changes occupation during preheating. [Zhang](https://arxiv.org/abs/2501.16114) connects neutrino reheating with inflationary observables. The fermions and transfer laws used here differ.
* [Hahn-Woernle, Plümacher and Wong](https://arxiv.org/abs/0907.0205) compare integrated and momentum-dependent Boltzmann equations with quantum statistics. [Besak and Bödeker](https://arxiv.org/abs/1202.1288) and [Laine](https://arxiv.org/abs/2203.05772) explain why thermal singlet rates can need scattering and multiple soft interactions. The trial threshold in our example cannot substitute for those rates.
* [Boyanovsky](https://arxiv.org/abs/1409.4265) analyzes common final states and interference of nearly degenerate heavy neutral leptons. The block spectrum and lifetime estimates in this study are conditional constructions. We make no claim of priority.
* The [AntiMatter transport study](https://github.com/maldonado-research/AntiMatter/tree/main/research/rounds/2026-10-01_transport_gate) motivates checking signed energy flow separately from the final inventory. The [earlier thermal study](../HDBLAST_THERMAL_BATH_20261215/README.md) motivates the entropy and length checks. Neither supplies measured decay parameters.

## Reproduce the results

From this directory with the repository structure intact, use Linux, Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and g++ with C++17 support.

~~~sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B replay.py
~~~

[replay.py](replay.py) checks **1,604 rows in eight tables** and the 1,164 chart points. The [workflow](../../.github/workflows/portal.yml) pins the numerical environment and lists the three input files. The optional [brief builder](brief.py) uses ReportLab and DejaVu fonts.

| Table | Rows | Use |
|---|---:|---|
| [Flavour](flavor.csv) | 32 | Survival and mean lifetime |
| [Mixing](mixing.csv) | 12 | Uniform dissipation estimates |
| [Early bounds](trace.csv) | 120 | 40 histories at three burst counts |
| [Matching](match.csv) | 120 | Three switches for each of 40 histories |
| [Histories](history.csv) | 1,164 | Twelve examples sampled at 97 times |
| [Run summaries](runs.csv) | 96 | Mass, onset and grid variation |
| [Grid comparison](grids.csv) | 36 | Differences across resolutions and cutoffs |
| [Timing](clock.csv) | 24 | Finer threshold times, equilibrium and redshift |

AI-assisted theoretical research with internal checks and no external peer review. The rows include repeated times and sensitivity tests. See the [license](LICENSE).
