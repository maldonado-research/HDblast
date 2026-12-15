# When does energy escape along the internal chain?

Ricardo Maldonado · HDblast · 15 December 2026 · [Two-page brief](brief.pdf) · [Interactive energy balance](https://maldonado-research.github.io/HDblast/partition/) · [Zenodo edition](https://doi.org/10.5281/zenodo.25254481)

**One donor can make new particles. In this model and energy window it takes two donors to send a wave down the internal chain.** The difference means that a measurement of the chain can depend on how often donors occur together, even at the same average abundance.

A particle moving in one dimension encounters a short region where each donor can convert into a boson and a fermion. The daughters start absent. The conversion can reverse. A spin shared by the two reactions couples them to a semi-infinite chain of internal states. The moving particle acts as an energy source and can recoil. The Hamiltonian is time independent. The chain index labels a state of the environment, with no identification with a spatial dimension of our universe.

There are two ways out. The source can escape to the left or right, leaving the chain in its ground state. Or it can stay near the interaction region while an excitation travels down the chain. Call the second outcome **guided**. The [previous calculation](../HDBLAST_OUTGOING_20261215/README.md) estimated its probability at one energy. Here we establish when it must occur, resolve its energy balance, and calculate what changes when the source arrives as a wave packet.

## A test using donor correlations

Take an unconverted packet incident from the left with any normalized energy amplitude supported in $[4.98,5.02]$ and the dressed environment initially in its ground channel. We use mass 10, region length 9.7, donor energy 2.125, pair energy 2, the chain band $[6.125,10.125]$ above its ground energy, and the four coupling choices below.

The [selection proof](selection.md) shows why a guided state is energetically forbidden with one donor. With two donors, an attractive spatial state lowers the energy enough to open this route. We then show that the incoming state actually excites it. Analytic continuation rules out a vanishing coupling on a set of energies of positive measure. The proof also shows that some converted particles escape in the free branch. It gives no practical lower bound on the guided probability.

For equal marginal filling $p$, the mean number of donors is always $2p$. For a fixed incident packet, the guided probability and chain excitation both equal the two-donor result multiplied by the **joint** filling probability.

| Preparation at half filling | Probability of two donors | Guided probability relative to a full cell |
|---|---:|---:|
| Exactly one donor, either slot equally likely | 0 | 0 |
| Two independent slots | 1/4 | 1/4 |
| Both slots filled or both empty | 1/2 | 1/2 |

These predictions apply to a classical mixture of isolated cell preparations. The full-cell result and the preparation of the incoming source must be controlled to infer joint filling from a signal.

## How the energy adds up

Both donors are present in the numerical examples. A and B have spin axes with relative cosine $3/4$ and $1/4$. Off and on describe whether scattering can redirect the two daughter fermions. Use uniform incident energy density on $[4.999,5.001]$ for the narrow packet and $[4.98,5.02]$ for the broad one.

| Setting | Narrow guided probability | Chain energy per incident packet | Chain energy per guided outcome | Change in source kinetic energy, all outcomes | Energy in daughters, all outcomes |
|---|---:|---:|---:|---:|---:|
| A off | 0.19793% | 0.012891 | 6.5132 | +0.09652 | 1.6922 |
| A on | 0.19078% | 0.012612 | 6.6107 | +0.16997 | 2.8605 |
| B off | 0.07880% | 0.005040 | 6.3962 | +0.13504 | 2.2219 |
| B on | 0.05127% | 0.003302 | 6.4398 | +0.08800 | 1.4473 |

**Scattering reduces the probability of entering the chain but raises the energy carried in each such outcome.** The average chain gain falls in both A and B. The daughter energy rises in A and falls in B. These numerical trends persist for the two packet widths tested. Chain energy alone can therefore give the wrong sign for a change in particle production.

The mean incoming kinetic energy is 5. Why can the chain receive more than 6? In A off, conditioning on the guided outcome gives an incoming energy close to 5, another 0.135 from conversion, and a drop of 1.846 in the interaction energy. The source retains 0.468 as kinetic energy. That leaves about 6.513 for the chain. The interaction persists because the source is spatially bound. Even the most favorable energy budget in this window needs **at least 0.855** extra units to separate the guided system while keeping the chain entirely excited with all other energy sources excluded. Counting the chain excitation as freely available heat would miss this cost.

For each converted donor, 2 units enter the daughters and the donors lose 2.125. With $N$ the number converted, the full packet balance is

$$
5+\langle N\rangle/8=T_{\rm free}+T_{\rm loc}+\langle h\rangle+\langle V\rangle .
$$

The [data](ledger.csv) give each contribution per incident packet. The freely escaping part includes both directions. For the narrow packet all these means have ordinary late-time limits. The source gains kinetic energy overall, even though some of its probability stays localized.

## Does the output settle?

The [level counts](states.md) certify open channel counts and same-parity spacings by rational bounds. The broader packet crosses one opening in B off near 4.9939403 and another in B on near 5.013046. More than one localized spatial pattern can now accompany the same chain energy. For constant incident spectral phase, the [calculated oscillations](beats.csv) are small. In B on the sum of the absolute occupation amplitudes is about $1.47\times10^{-6}$ per incident packet. The energy terms cancel at each beat frequency. The [channel derivation](late.md) explains why some entries for this packet are time averages, and why changing the incident phase could change the oscillations.

## Evidence and reproduction

* [Packet calculation](numerics.md) and [source code](packet.py). Three numerical resolutions, two energy windows and four settings. The [independent spatial calculation](states.py) checks 66 levels and their normalized moments.
* [Bond current calculation](cross.md) and [source code](cross.py). At energy 5 a second boundary method checks five quantities. The largest difference on the longer chain is below $10^{-8}$ in absolute model units. Agreement and grid refinement cannot certify the scattering amplitudes or the sizes of the beats.
* [Replay](verify.py), [workflow](../../.github/workflows/packet-partition.yml) and [brief build instructions](fonts.md). From this directory in the repository, or the cumulative archive with its sibling studies in place, use Python 3.12, NumPy 2.3.5 and SciPy 1.17.0.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B verify.py
~~~

## Relation to earlier work

[Jacob and colleagues](https://arxiv.org/abs/2012.01062) analyze the role of packet width relative to level spacing in quantum collisions. [Khosravi and colleagues](https://arxiv.org/abs/0803.0914) study persistent oscillations due to bound states in electronic transport. In this calculation a localized spatial mode is paired with a propagating internal continuum. [Simon, section 13](https://par.nsf.gov/servlets/purl/10093266) reviews the trace-class scattering theory used in the channel argument. [Ballesteros and colleagues](https://arxiv.org/abs/2008.02177) study band edges for discrete matrix Schrödinger operators. Here we treat the half-line square root directly. [Santos and Latune](https://arxiv.org/abs/2601.01272) discuss how autonomous energy exchanges can be classified. We report only Hamiltonian contributions, with no assumption that a chain excitation has equilibrated.

**Limits.** These are mathematical and numerical results for one selected, nonrelativistic model. Independent particle motion between cells, a common source acting on several cells, thermalization and expansion all remain open. No observational evidence or higher-dimensional origin follows. A [follow-up study](../HDBLAST_SEPARATED_20261215/README.md) puts the donors in separate regions. If both share a moving source and an internal chain, energy can reach the chain even at large separation. A chain signal alone cannot establish that both donors occupied the same region.

AI assisted with analysis, implementation, writing and checks. The results have not been independently peer reviewed. [License](LICENSE) · [Earlier work on the moving source](../HDBLAST_SLAB_20261215/README.md) · [Spin and environment](../HDBLAST_BAND_20261215/README.md)
