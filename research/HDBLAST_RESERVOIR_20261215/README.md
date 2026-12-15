# Can a finite energy supply change the sign of the scattering effect?

Ricardo Maldonado · HDblast · 15 December 2026 · [Stationary thresholds](stationary.md) · [Finite-time example](calibrated.md) · [Results table](values.csv)

In this model, **more pairs can remain even when less energy reaches them**. The [preceding study](../HDBLAST_TRANSFER_20261215/README.md) showed that a source of dephasing can supply energy without a budget. Here we give the surrounding system a finite energy supply, then ask how much the outgoing particles retain. We test two different assumptions about how the number of available reservoir states depends on the energy left.

## What changes?

Use the same [one-dimensional grid B](../HDBLAST_TRANSFER_20261215/grid.md) with two initial donors. Each can convert into a boson and a fermion. All daughter modes start empty. With scattering enabled the two daughter fermions can redirect into other species. Every edge allows the reverse reaction. We now use a continuous-time classical jump process. At each jump the reservoir supplies the change in bare energy or receives the energy released. The system and reservoir together have fixed total energy. This model omits interaction energy, work from switching and cosmic expansion.

Let $R$ be the energy initially in the reservoir, and $\delta_i$ the energy of state $i$ minus the initial energy of the two donors. The assumed number of reservoir states available to configuration $i$ is proportional to $(R-\delta_i)_+^\alpha$. Here $x_+=\max(0,x)$. The power $\alpha$ is specified separately for each test. The comparison is always scattering on minus off within that test.

### With a linear density of states, the energy gain has a threshold

At equilibrium for $\alpha=1$, scattering increases the expected pair count for **every** $R>0$ in this model. The [bounds](stationary.md) cover the full range between the sample points as well. Daughter energy behaves differently.

| Initial reservoir energy in model units | Effect of scattering at equilibrium |
|---|---|
| Below about 8.548 | More pairs carry less total energy. |
| Between about 8.548 and 9.444 | More pairs carry more energy, even though the reservoir supplies less. |
| Above about 9.444 | Both the daughter energy and the draw from the reservoir increase. |

The thresholds depend on the allowed states and the assumed density of states. At $R=9$ the extra donor energy released is about 0.17751. The reservoir supplies about 0.08933 less. The daughters keep the difference of about 0.08818.

### With a quadratic density of states, two models agree at equilibrium and disagree earlier

At $R=20$, $\alpha=2$, hold all conversion rates fixed. Match both the equilibrium distribution and the mean scattering activity there. At time 300, two [choices of scattering rates](calibrated.md) raise the number of pairs by about 0.084 each. One raises daughter energy by about 0.09285. The other lowers it by about 0.03839. Both obey detailed balance and conserve total energy with the reservoir.

A test of early plasma formation therefore needs a physical prediction of **which transitions are fast**, even if the equilibrium state is known. These calculations do not derive the donors, their couplings, or a thermal plasma from a higher-dimensional event. The finite reservoir is an assumption for testing the sensitivity of a model. No observational claim follows.

## Reproduce the calculations

Run from this directory with the neighboring HDBLAST_TRANSFER_20261215 directory present. The [automated check](../../.github/workflows/reservoir.yml) pins Python, NumPy and SciPy.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B replay.py
~~~

The [stationary certificate](stationary.py) uses only the standard library. [independent.py](independent.py) checks its results with a second enumeration and 65-digit arithmetic. [calibrated.py](calibrated.py) encloses the rates, bounds the finite-time probabilities using integers and compares the answer with a separate [sparse calculation](rates.py).

## Related research

[Esposito and Gaspard](https://arxiv.org/abs/cond-mat/0612251) derive a quantum master equation for a microcanonical environment with finite heat capacity. [Riera-Campeny, Sanpera and Strasberg](https://arxiv.org/abs/2108.01890) study how to retain information about a finite bath as it evolves. [Gorban](https://arxiv.org/abs/1205.2052) studies the range of Markov dynamics compatible with a given equilibrium. Here the weights and rate laws are postulated. A microscopic model would need to justify them, the memory assumptions and the energy accounting in a growing volume.

This is a GitHub follow-up to [the preceding Zenodo edition](https://doi.org/10.5281/zenodo.25249393). That edition contains the source grid and earlier study. The finite-reservoir extension is separate. AI assisted with the calculations, writing and code checks. Independent review is welcome. See [license](LICENSE).
