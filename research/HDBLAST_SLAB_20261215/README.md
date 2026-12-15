# Can a moving source replace the external switch?

Ricardo Maldonado · HDblast · 15 December 2026 · [Derivation](source.md) · [Numerical checks](numerical.md) · [Reference pulse](../HDBLAST_BAND_20261215/README.md) · [Zenodo](https://doi.org/10.5281/zenodo.25253009)

**Yes for the direction of energy flow, given enough incoming kinetic energy.** A separate low-energy calculation shows why this condition matters. In that regime the moving source cannot supply positive mean energy to the cell. At an intermediate energy, a usually convenient numerical check misses a possible way for energy to escape.

## The experiment

In the [pulse model](../HDBLAST_BAND_20261215/certificate.md), a controller chooses when donors may convert to new particles and when those particles may scatter. Here a particle moves through a fixed interval. The interaction acts only while the particle is inside. We measure the change of its kinetic energy after the encounter, counting reflection as well as transmission. A positive work value means the moving particle loses energy. All interactions permit the reverse process.

The new coordinate describes a source in a model apparatus. It has no assigned relation to a cosmological extra dimension. Use a single cell with no intercell hopping, a shared spin, a semi-infinite internal channel of band center 8 and excess donor energy $1/8$. Fix source mass $2K$ and interaction length $L$. A source with incident kinetic energy $E=K$ would cross the interval in time $L$ if free. Use one fixed incident packet independent of filling, initial donor configuration, spin branch and scattering choice. The calculation uses a static Hamiltonian bounded below.

| Regime | What follows |
|---|---|
| $K\ge16384$, packet supported on $K-1\le E\le K+1$, $9.6\le L\le9.8$ | The direction of energy flow with scattering on differs between A and B throughout 26–29% filling. A gains source kinetic energy and B loses it. Each setting has exactly one positive filling at which mean kinetic transfer vanishes. |
| Any $K>0$, packet supported on $0<E<23/8$ | The environment ends in its ground sector. Mean source kinetic energy cannot decrease. The two opposite signs above are impossible. |
| $K=E=5$, $L=9.7$, two donors | An internal propagation channel exists with the source localized near the interaction. A [numerical supplement](../HDBLAST_OUTGOING_20261215/README.md) estimates its share of the incident flux. A rigorous error bound remains open. Estimates based on reflection from the end of a finite chain are unstable here. |

The high-energy requirement is sufficient. It is **not an estimate of the minimum energy**. It exceeds the initial energy of two donors by more than three orders of magnitude. At fixed $E=K=16$ the numerical signs already agree with the high-energy case, without a comparable bound. The two energy ranges in the table can be tested at the same fixed mass. Varying $K$ itself also changes the mass.

## How the filling threshold follows

Let $w_1,w_2$ be the source's mean kinetic energy **loss** divided by four in runs with one and two donors. The one-donor value is common to both orientations and scattering settings by spin rotation symmetry. Empty cells have no interaction. At independent occupation probability $p>0$ per donor slot, mean work divided by $4p$ is

$$
2(1-p)w_1+p w_2 .
$$

For the high-energy packets the [comparison proof](source.md) bounds the change from the square pulse by less than 0.00069 for each $w_i$. The [pulse bounds](../HDBLAST_BAND_20261215/certificate.md) give $w_1>0.004$ and $w_2<-0.0056$ before that allowance. The signs persist. Thus the expression decreases through zero exactly once, at $p_*=2w_1/(2w_1-w_2)$. This threshold increases with $w_2$ for a common positive $w_1$.

The pulse change in $w_2$ from scattering has magnitude above 0.0052, negative for A and positive for B. Its sign survives twice the allowance. Scattering therefore lowers $p_*$ for A and raises it for B. With scattering on, use the stronger pulse bounds $0.004<w_1<0.005$ and $w_2<-0.035$ for A or $w_2>-0.014$ for B. [Checking both endpoints](verify.py) of the affine expressions after allowing for recoil proves the 26–29% split. The change in daughter energy from scattering retains its own sign as well. The reference changes divided by four exceed 0.063 in magnitude, while the two errors together cost less than $46/K$. Dilution multiplies this contrast by $p^2$.

The [lattice results](../HDBLAST_BAND_20261215/lattice.md) allow spatial particle motion under prescribed pulses. This source calculation removes the imposed timing in one cell. A common moving source interacting with many coupled cells requires its own analysis.

## Scientific context and checks

[Jacob and colleagues](https://arxiv.org/abs/2108.13369) analyzed how quantum scattering can act as a work source. Here we compare selected outgoing energy averages. Reproducing the whole internal state or its entropy would require more. The construction differs from the project's [earlier clock](../HDBLAST_UNITARY_20261215/autonomous.md) by using a quadratic kinetic energy, a different interaction and incoming and outgoing packet limits.

Run from this directory alongside the unmodified reference calculation. Use Python 3.12 with NumPy 2.3.5 and SciPy 1.17.0. The [workflow](../../.github/workflows/finite-band.yml) pins a Linux environment.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B verify.py
python3 -I -B scatter.py
~~~

The first program checks rational inequalities and reruns the reference enclosures. The analytic scattering and operator arguments require reading the derivation. The second program compares finite internal cutoffs. The parameters were selected through exploration. AI assisted with the analysis, writing and checks. This calculation neither models cosmic expansion nor establishes a plasma or the origin of the donors. See [license](LICENSE).
