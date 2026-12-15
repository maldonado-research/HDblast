# Can a reservoir’s memory reverse energy transfer?

Ricardo Maldonado · HDblast · 15 December 2026 · [Two-page brief](brief.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/memory/) · [Zenodo](https://doi.org/10.5281/zenodo.25251113)

In a finite model of two particles feeding an initially empty sector, **the same initial reaction rates can lead to opposite predictions for the energy left in the new particles**. The difference is whether a reservoir remembers which of its internal states was available. Even matching the eventual equilibrium leaves this ambiguity.

Each initial particle, called a donor, can turn into a pair and can form again by the inverse reaction. Scattering can redirect the two new fermions into other species and back. At each time we compare the mean with scattering enabled to the mean without it, using the same reservoir rule in each comparison. The reservoir can supply or take up energy. Particle energy plus reservoir energy is conserved.

## What changes when the reservoir remembers?

The [previous study](../HDBLAST_RESERVOIR_20261215/README.md) assigned a finite energy supply. Here we give a reservoir actual, discrete states called labels. Both rules use the same reservoir energies, numbers of labels and particle interactions. One rule always pairs the same labels across an edge. The other draws a fresh pairing at each attempt. From a uniform initial label each particle transition has the same single-attempt probability under both rules.

For **every integer initial label count $n\ge16$** on the chosen grid, scattering increases the mean pair count and the energy released by the donors at every positive time. The effect on the energy of the new particles changes from negative to positive exactly once for each rule. Throughout $3.75\le t\le4$ the effect is positive with aligned labels and negative with fresh pairings. Time is in units of the mean interval between attempts on one edge.

Here are numerical examples at $t=3.875$. All columns are differences of means. Energies are in units of one daughter rest energy.

| Initial labels | Pairing | Pairs | Energy released by donors | Energy drawn from reservoir | Energy in new particles |
|---:|---|---:|---:|---:|---:|
| 16 | Aligned | +0.044132 | +0.151008 | −0.137711 | **+0.013298** |
| 16 | Fresh | +0.046717 | +0.161645 | −0.171220 | **−0.009575** |
| 64 | Aligned | +0.044370 | +0.151957 | −0.140159 | **+0.011799** |
| 64 | Fresh | +0.047082 | +0.163101 | −0.176915 | **−0.013814** |
| 400 | Aligned | +0.044319 | +0.151757 | −0.140138 | **+0.011619** |
| 400 | Fresh | +0.047010 | +0.162820 | −0.176265 | **−0.013445** |

With fresh pairings, the reduction in energy supplied by the reservoir more than offsets the additional donor loss. A negative entry for reservoir draw means less energy supplied relative to the comparison run. Rounding can affect the final digit of a sum.

## How to test the explanation

1. [Collision rules and two tests](collisions.md). Check the distribution of the first waiting time. Then erase the hidden label once halfway through the experiment and measure the probability of returning to the initial particle state.
2. [Proof over all sizes and times](crossing.md). An integer calculation bounds the coefficients of a Poisson series and every later step. [Independent rational checks](tail.md) give narrow intervals for the crossing times in the three examples.
3. [Stationary predictions](stationary.md) and [rates of relaxation](relaxation.md). Rare label changes can make equilibrium unique without eliminating the opposite signs. Rapid changes approach the fresh rule uniformly in observation time.
4. [A separate closed quantum example](coherent.md). A two-state memory changes the interference between the two possible conversion orders. With equal scattering and conversion strengths, changing a phase changes the long-exposure mean effect from **+5.00 to −9.78 percentage points** of the initial donor energy. Neither example draws energy from that memory. A larger construction preserves the entire interaction spectrum in each comparison and matches the short-exposure site probabilities through eighth order. These are engineered examples with coherent evolution.

## Significance for HDblast

A hypothesis in which an earlier event feeds the visible sector must specify how its products share energy and lose coherence. Counting pairs or matching initial transition rates cannot determine even the sign of the energy effect here. The calculation begins with **prepared donors** and empty daughter modes. The grid is one dimensional. The reservoir and event clock are assumptions. There is no calculation here of a higher-dimensional source, cosmological expansion, a temperature, a thermal plasma or an astronomical observable. The results neither establish a cosmic origin nor determine which rule nature selects.

The [finite-density study](../HDBLAST_LATTICE_20261215/README.md) extends the coherent example to a lattice with mobile fermions, local memory loss and a number of occupied donor modes that grows with the volume. At two ranges of reset rates the calculation shows how memory loss can reverse the sign of the energy effect. The priority is to derive the memory time from a physical environment and compare relaxation and expansion. The first waiting time and the midpoint intervention give concrete checks on a proposed reduction to rates.

## Reproduction

From this directory, with the neighboring [transfer study](../HDBLAST_TRANSFER_20261215/) and the [interactive file](../../site/memory/index.html) in their repository locations, run

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B replay.py
~~~

Reference environment uses Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0. Keep assertions enabled. The [workflow](../../.github/workflows/memory.yml) pins the environment. [crossing.py](crossing.py) uses NumPy integer arrays and Python integers and fractions. [tail.py](tail.py) gives a separate check for three sizes. [independent.py](independent.py) computes sparse exponential actions. Run it with the option `--csv` to regenerate [comparison.csv](comparison.csv), where “scrambled” means fresh. The rows are calculated means at 86 times per setting. [curves.py](curves.py) uses symmetric diagonalization. The replay checks the chart against both routes where they overlap. See [font and PDF instructions](fonts.md) for the separately reproducible brief.

## Research context

* [Ciccarello et al.](https://arxiv.org/abs/2106.11974) review quantum collision models. [Nishii, Nagai and Abe](https://arxiv.org/abs/2610.02854) study memory and thermalization in a repeated-interaction model. These motivate testing how an intervention changes subsequent dynamics.
* [Hilder and Sharma](https://arxiv.org/abs/2201.10256) study errors in coarse-graining Markov chains. The [Cai and Li preprint](https://arxiv.org/abs/2612.09719) gives a different example of persistent hidden information in random walks. The estimates here use the specific geometry of the finite grid and the label reset rule.
* [Harigaya and Mukaida](https://arxiv.org/abs/1312.3097) address thermalization of an underoccupied plasma during reheating. Their physical processes set a more demanding target for any cosmological application.

These references provide context. The sign claims above follow from the stated models and checks. This is an AI-assisted research calculation without external peer review. See [licensing](LICENSE) and [embedded font terms](fonts.md).
