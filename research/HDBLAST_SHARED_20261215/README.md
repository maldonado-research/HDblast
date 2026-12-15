# Can a thermal-looking spectrum hide an ordered source?

Ricardo Maldonado · HDblast · 15 December 2026

[Two-page brief](brief.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/shared/) · [Data](counts.csv) · [Zenodo edition](https://doi.org/10.5281/zenodo.25243579) · [License](LICENSE)

**Yes, in this model.** A single oscillator can acquire almost exactly the particle-count distribution of a thermal oscillator while its partners retain a strong record of when they were produced. Here “spectrum” refers to probabilities for the different occupation numbers of one oscillator. We do not compute the energy spectrum of a plasma.

HDblast asks whether a higher-dimensional event could supply the hot initial conditions of our universe. This study starts further downstream. Given prepared particles and an initially empty daughter sector, what would distinguish an ordered source of pairs from a bath? The calculation provides a test of a restricted equilibrium model. It supplies no evidence that the proposed cosmological event occurred.

## What the counts reveal

Take 1,000 occupied donor modes. Each donor encounters the same boson and fermion modes. After each encounter, move the shared fermion into a fresh output slot of equal energy. Starting with every daughter mode empty gives the following results.

* **One oscillator looks thermal.** The mean count is 9.94354. The total variation distance to the geometric distribution with that mean is about 0.60847%. Total variation is the largest difference in probability that can be found by selecting an event.
* **The outgoing fermions retain order.** On average 2.32 occupy the first 500 slots and 7.62 occupy the last 500. The [two-count test](thermal.md) finds a minimum distance of 48.31129% to models that treat slots as interchangeable. These models can choose any total particle distribution, even one that matches the source exactly. The test is stronger than simply detecting the equality of boson and fermion counts.
* **Mixing can hide order in a coarse measurement.** [Exchange one random early and one random late slot](exchange.md) per attempt. After 1,017 attempts the minimum two-count distance first falls below 1%. Counts in four quarters still distinguish the source by more than 1.72% at that time and by more than 1% through attempt 1,289. This is a property of the chosen channel and measurement. The number of exchanges has no measured cosmological time scale.
* **The fraction of energy transferred is small.** On average the daughters carry only 0.99435% of the initial donor energy. If the shared fermion stays put, it blocks further births after the first and the mean falls to 0.91023. Half-filled donors also allow inverse conversion. The [model](model.md) and [chart](https://maldonado-research.github.io/HDblast/shared/) compare ten settings.

The exact reference law describes a sequence of unitary operations. A [single quantum clock](clock.md) can drive all 2,000 rotations with a time-independent, bounded-below Hamiltonian on the stated sector. A prepared clock with mean energy close to 32 changes any final internal event probability by less than $10^{-8}$ relative to the reference. The clock bound includes the effect of imperfect translation. The separate random exchanges occur after this readout time.

## Why this can happen

With an empty fermion slot, a boson already present helps the next birth. At weak mixing this produces a [geometric count law during growth](renewal.md). The [timing calculation](model.md) shows that later slots remain favored even in that limit. At fixed angle the long-time behavior can differ completely. Exact zeros of the transition probability can stop further growth.

The [previous clock study](../HDBLAST_UNITARY_20261215/sequence.md) used a separate continuum at each site. Sharing daughter modes here makes stimulation, exclusion and reabsorption calculable in the same sequence. We pay for that simplicity with exact resonance, equal-energy output labels, fresh donors and a prescribed interaction array. The earlier [expanding calculation](../HDBLAST_FEEDBACK_20261215/README.md) uses a different momentum model. Its particle yields cannot be combined with this one.

Repeated quantum interactions have an established literature. See [Ciccarello et al.](https://arxiv.org/abs/2106.11974) for a review, [Bruneau](https://arxiv.org/abs/1312.6521) for mixing in the one-atom maser, and [Solano-Carrillo](https://arxiv.org/abs/1609.01620) for equilibrium and entropy production. Thermal atoms in a cavity and the pumped, cleared system here have different inputs. We make no priority claim.

Two recent preprints illustrate what a physical reheating calculation still needs. [Cosme](https://arxiv.org/abs/2612.17544) uses a momentum-dependent background with Pauli blocking and a phenomenological description of the energy loss of energetic Higgs particles. [Chávez et al.](https://arxiv.org/abs/2612.12005) study fermionic suppression and bosonic enhancement in a specific inflaton model. Their particle content, rates and cosmological predictions are separate from this benchmark.

## What if particles return during production?

In a [separate experiment with three reusable slots](returntest.md), the fermions can return and block later conversions. Two rotations give exactly the same individual transition probabilities for occupation states. Changing one phase lets a third mode participate. With half-filled donors the limiting mean count rises from 1 to 1.5. Removing the phase information at every encounter eliminates the difference. The [two-page brief](brief.pdf) and interactive curves concern the original fresh-output experiment.

The [weakening source calculation](exposure.md) asks how much interaction is enough to forget the empty initial state. Suppose the encounter angle at step $n$ scales as $(1+(n-1)/100)^{-p}$, with $p>0$. Given a fixed finite set of accessible modes, constant donor filling and the specified coherent return rule, the system approaches its constrained equilibrium exactly when $p\le1/2$. At $p=3/4$, even with every donor filled the mean stays below 0.624 for all steps. Applying an angle law to cosmology would require deriving it from a physical interaction.

## Can more channels compensate for weaker coupling to each one?

A [growing shell of matched pairs](shell.md) gives every fermion mode a distinct boson partner. With 20 doublings and the same 2,097,151 occupied donors, aligned couplings produce about 7 pairs on average. Changing only signs to visit orthogonal combinations produces about 5,037. The latter transfers about 0.24% of the initial donor energy. Independent random signs give a similar mean. Each individual channel weakens as the shell grows, but the total coupling strength per encounter stays fixed. This changes a central assumption in the preceding calculation.

**Next priority.** Derive the overlaps between the combinations selected by successive donors from a specified interaction in an expanding volume. Include detuning and energy-conserving scattering that can separate partners. Test whether the phase dependence and the order signal survive in measurable momentum bands.

## Reproduce the results

Keep the repository or extracted archive layout. The reference environment uses Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0. The [workflow](../../.github/workflows/shared.yml) pins the environment.

~~~sh
cd research/HDBLAST_SHARED_20261215
sha256sum -c SHA256SUMS
python3 -I -B replay.py
~~~

The [replay](replay.py) checks all 410 data rows and their embedded copies in the interactive comparison. It also runs these tests.

* A [fermionic Fock-space calculation](verify.md) checks the reduced rule using all 32 five-donor input strings, including phase-sensitive observables.
* Independent [waiting-time convolutions](renewal.py) and [population propagation](shared.py) agree within $1.5\times10^{-14}$ in individual probabilities in the reference run.
* [Integer bounds](thermal.py) enclose the distances. A [second integer calculation](exchange.py) and [dense matrix powers](dense.py) check the exchange threshold. The [clock inequalities](clock.py) use rational bounds.
* [Shell recurrences](shell.py) are checked against covariance matrices, a sum over sign choices and [296 full quantum readouts](paircheck.py) for three labels.
* [Coherent return](returntest.py) compares unitary, dephased and randomly permuted slots. [Variable strengths](dilution.py) checks the three-slot schedule, including a second implementation of the fixed-angle evolution.

[PDF build and font credits](fonts.md) are separate from the numerical replay. This study used AI assistance for analysis, computation and writing. Independent reproduction and critical review are welcome.
