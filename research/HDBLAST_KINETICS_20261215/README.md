# Can scattering make a thermal plasma?

Ricardo Maldonado · HDblast · 15 December 2026

[Two-page brief](brief.pdf) · [Explore particle budgets](https://maldonado-research.github.io/HDblast/kinetics/) · [Calculation](spectrum.md) · [Quantum occupation test](pauli.md) · [Zenodo record](https://zenodo.org/records/25236515) · [License](LICENSE)

A few fast particles can carry as much energy as a whole population of cooler particles. How do we tell which population an initially empty visible sector has produced?

In one expanding example, **the particles that have collided carry enough energy to pass the earlier cooling test, yet the thermal target requires over 9.12 times their number**. Two numerical methods estimate the factor at 9.51. Even with the most favorable distribution at that count, more than 76% of the processed energy has to move between momentum ranges to match the target. The distance is the total variation of normalized energy distributions. It does not measure energy lost.

**A shortage overall can coexist with overcrowding at low momentum.** Give each pair one lepton and one Higgs particle. In [a test of the unprocessed particles](pauli.md), an isotropic assignment exceeds the Pauli limit in a narrow momentum band by $n=0.00048$. Changing which particle takes the higher energy can avoid that conflict without changing the total spectrum. At $n=0.0008$, keeping the lepton mean at or below one then requires over 6.42 particles per Higgs state on average in a particular band. This is allowed for bosons. It calls for checking quantum effects before treating that part of the gas as dilute.

**GitHub supplement · 15 December 2026.** In [a separate test of quantum statistics](statistics.md), hold the unprocessed distribution fixed at $n=0.001$ and evaluate the forward source once. The change in pair supply is less than 0.628%. Even after restoring the original pair count and energy, injection into the inverse momentum moment rises by over 65.6%. The latter weights low momenta heavily in the collision law. This calculation and its [bounds](statistics_bound.py) and [numerical checks](statistics_check.py) extend [the version archived in Zenodo](https://github.com/maldonado-research/HDblast/tree/fac978f35bd2d39cfba62e4d69168712f9f6113e/research/HDBLAST_KINETICS_20261215). They are outside record 25236515.

## What was tested

1. [An expanding source with a continuous spectrum](spectrum.md). Heavy parents emit pairs isotropically in their rest frames. The boost gives a wide range of energies. Each first binary collision transfers both particles into a processed population. Take $\sigma(s)=16\pi/s$ as a deliberately strong example. At $n=\log a=0.01$ the numerical solution places about 8.76% of emitted energy and 16.28% of emitted particles in that population. Its energy corresponds to $aT/m\simeq0.004718$ if thermal. The earlier sufficient level for one cooling inequality was $0.00467$.
2. [A supply test independent of that example](count.md). Under the original emission bounds and a two-daughter interpretation, even giving **all** emitted particles to a component at $aT/m=0.00467$ leaves a factor greater than 1.36 to supply. If only daughters selected from ballistic isotropic decays may contribute, the factor exceeds 4.75. A common momentum-independent selection rate raises it to over 14.6. The [chart](https://maldonado-research.github.io/HDblast/kinetics/) varies this target energy and illustrates the all-particle and common-rate bounds. It does not simulate the moving source.
3. [Power, collisions and entropy](collisions.md). A finite constant cross section gives a leading processed energy proportional to $n^5$. With an energy-dependent cross section, [two injection spectra](pooled.md) with identical energy and count can pass and fail the same energy test. [Separating forward and reverse power](routing.md) preserves certain earlier bounds but presents a problem for assigning counts to coherent power. [A two-state test](entropy.md) shows how treating both reservoirs as thermal can violate entropy production.

## What would close the gap?

The target is an ideal massless gas with 28 bosonic and 90 fermionic states and zero chemical potentials. Holding the entire first-collision history fixed, add net growth of the processed count without adding energy. A ceiling of $650H$ per particle is insufficient. A constant $700H$ overshoots. The numerical count-matching rate is about $670.63H$, where $H$ is the Hubble rate. These are requirements of a simplified growth law over this short interval. They give no prediction of an interaction strength. Matching the count alone cannot ensure kinetic or chemical equilibrium.

The moving source uses prescribed expansion and production. It omits feedback from processed particles, quantum statistics in collisions, medium screening and inverse decays. The [earlier mixed-state and delayed-reservoir analysis](https://github.com/maldonado-research/HDblast/tree/967af76c8cead537bdeb6c9f7b4278a7bf53b623/research/HDBLAST_OVERLAP_20261215) has different assumptions. Its expansion limits do not carry over automatically. This is an AI-assisted model study with internal cross-checks. It has not had external peer review and provides no observational evidence of reheating or of a higher-dimensional origin.

## Connections to kinetic theory

* [Bazow et al.](https://arxiv.org/abs/1607.05245) analyze an expanding relativistic gas with a constant cross section. [Mullins, Denicol and Noronha](https://arxiv.org/abs/2207.07786) show how the collision law in scalar field theory couples momentum moments. Their full redistribution problems differ from counting first collisions here.
* [Harigaya and Mukaida](https://arxiv.org/abs/1312.3097) explain why hard, sparsely populated decay products need inelastic processes. [Mukaida and Yamada](https://arxiv.org/abs/2402.14054) treat thermalization in a pure gauge plasma. These studies motivate following soft daughters and their effect on scattering.
* [Mukaida and Tsuji](https://arxiv.org/abs/2609.01480v1) examine gravitational radiation during perturbative reheating beyond instantaneous thermalization. [Yamada](https://arxiv.org/abs/2612.02563v1) follows energetic particles from bubble collisions through energy loss in a developing bath. The sources differ from HDblast. These papers motivate including the suppression of radiation when formation overlaps multiple scatterings. Neither supplies a reaction rate for this example.

The next test is to specify particle species and couplings, evolve splitting and inverse reactions with screening and finite formation times, and measure the count and spectral distance again with feedback. A useful control is to verify conservation of energy and detailed balance for the same kernel before adding the source.

## Reproduce

Keep the repository or archive layout. From this directory run the following commands with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0 as in the [workflow](../../.github/workflows/kinetics.yml).

```sh
sha256sum -c SHA256SUMS
python3 -I -B replay.py
```

[Replay](replay.py) runs fourteen programs. It checks the [table](kinetics.csv) against [series bounds](count.py), [independent quadrature](count_check.py) and the data embedded in the website. It then covers the supporting tests and compares results from [momentum discretization](spectrum.py), [birth-time integration](volterra_check.py), [outward bounds](enclosure.py) and a [kernel audit](audit.py). It verifies the [occupation inequalities](pauli.py) and checks sample modes by [numerical integration](pauli_check.py). The programs check shared ranges, with the two numerical estimates printed for comparison. The routing check uses the three sibling files `delay.py`, `split.py` and `split_check.py` from `../HDBLAST_OVERLAP_20261215/`.

The PDF is optional for the calculations. To regenerate it run `python3 -I -B brief.py` with ReportLab 4.4.9 and the DejaVu font files. The printed text summarizes this edition. Platform and font differences can change PDF bytes.
