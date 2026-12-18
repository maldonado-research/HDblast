# When one particle leaves two pairs behind

Ricardo Maldonado · HDblast · 18 December 2026 · [Three-page brief](brief.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/pairs/) · [Zenodo edition](https://doi.org/10.5281/zenodo.25394712)

**The energy range changes the answer.** A moving particle crosses two regions. Each region contains a prepared donor that can convert into a pair and back again. The outgoing particle may leave behind neither pair, either one or both. Does giving each pair three directions to separate make it easier to produce both?

At the same hopping strength of 0.08 per bond the estimated probability at contact rises from **0.126% to 22.0%**. But the cubic lattice then has three times the range of kinetic energies. Match that range instead, and the cubic geometry yields **fewer** double conversions at both widths and all four gaps tested.

## The comparison at contact

| Relative coordinate of each pair | Hopping per bond | Kinetic range | Both pairs | Source share of pair kinetic energy |
|:--|--:|--:|--:|--:|
| [Half-line](both_packet2.csv) | 0.08 | 0 to 0.32 | 0.12554% | 22.97% |
| [Cubic lattice](cubic_width_packet2.csv) | 0.08/3 | 0 to 0.32 | 0.06610% | 23.29% |
| [Half-line](line_wide_packet2.csv) | 0.24 | 0 to 0.96 | 32.60589% | 73.73% |
| [Cubic lattice](cubic_bond_packet2.csv) | 0.08 | 0 to 0.96 | 21.96975% | 74.05% |

These are numerical scattering estimates in model units. The incident energy is uniform on 4.999 to 5.001, moving from left to right. Both output directions count. The last column divides the mean kinetic energy lost by the source by the total mean kinetic energy in the pairs. **All outcomes enter these means**, including single conversions. The remainder comes from the energy surplus of the converted donors. There is no external switch doing work in this Hamiltonian.

At fixed range the contact states have equal mean kinetic energy. The cubic state's variance is two thirds of the half-line value. Their low-energy densities both vanish as the square root of energy, with different coefficients. The calculation is sensitive to how the conversion samples the energy band. Two widths cannot establish a general trend or isolate one feature of the spectral distribution.

## An exact distinction between two ways for energy to leave

The [previous study](https://doi.org/10.5281/zenodo.25256720) gave each donor a separate internal environment. Here each daughter pair also has its own coordinate describing the distance or displacement between its two members. Propagation along an environment chain and separation of the daughters measure different things.

* **An environment wave.** For the tested energy interval, the [two-region bound](sharp.md) reduces closure of this route to a single bound-state calculation, for every gap including contact. At the upper energy 5.001 the critical half-line hopping lies between 0.0605559026689 and 0.0605559026690. The cubic value per bond lies between 0.0199726494008 and 0.0199726494009. Above these values there is a uniform exponential bound on the environment tails. [Directed arithmetic](cubic_edge.md) gives the brackets.
* **A discriminating case.** At equal bandwidth 0.24 the half-line hopping is 0.060 and the cubic hopping is 0.020. The half-line model admits an outgoing environment wave near the high-energy end. The cubic model excludes it throughout the window. An available channel may have zero amplitude for a particular input. Establishing its excitation probability remains open.
* **Separating daughters.** At all four settings in the table, the environment exits are closed. Scattering can still put positive probability into freely separating pairs in either direction of the outgoing source. The [one-pair](production.md), [multiple-pair](multiple.md) and [cubic](cubic.md) arguments concern positive probability for incident packets. They supply no useful minimum yield.

## Dependence on the source

Both conversions occur more often together than the product of their separate probabilities would suggest. Conditioning on the source being reflected reverses the comparison in both narrow bands. In both wide bands that reflected sample still shows positive association. A [finite-data test](numerics.md) verifies that all these signs survive arbitrary **incoherent mixtures of the four tested gaps**, even if every recorded directional current is perturbed by up to one part in ten million in absolute probability. This tolerance is a sensitivity test. The continuum error at the computed grids has no certified numerical bound.

The particle can revisit both regions and undo a conversion. Its final direction selects different histories. The association alone cannot identify entanglement, direct pair interactions or thermal equilibrium.

## Evidence and limits

The [model](mobile_bounds.md) uses a one-dimensional nonrelativistic source and two distinguishable prepared donors. Only the **relative motion** within each pair changes geometry. Neither pair can exchange particles with the other. The [convergence argument](convergence.md) accounts for repeated reflections and identifies the infinite-model output probabilities for the four settings. Two implementations use different pair quadratures and different scattering solves. See [methods and results](numerics.md), [site checks](cubic_verify.md) and [the original half-line check](mobile_two.md).

This tests an energy-transfer mechanism that would be needed in a theory of reheating. The incoming source and donors are assumed. No higher-dimensional gravitational source, common daughter field, plasma, spacetime expansion or observable cosmological signature is derived. There is no observational evidence here for a higher-dimensional origin of the Big Bang.

[Why this cannot determine dimension](context.md) shows that one contact per pair admits an exact chain replica. A proposed second probe on a common lattice gives a squared projection residual of 5/6 for a cubic neighbor and zero for a chain with the stated contact restriction. The next test is to compute which mixed spectral data a shared field can actually transmit.

## Reproduce

Use Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0 for the reference environment. Run from this folder with assertions enabled. The first replay checks the thresholds, convergence inequalities and mixture signs. The second performs the numerical comparisons one case at a time. Allow several GiB of RAM and tens of minutes for a serial run. No network or credentials are required after installing the dependencies.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B -u verify.py bounds
python3 -I -B -u verify.py both cubic_width line_wide cubic_bond
~~~

[verify.py](verify.py) with no arguments runs all tests. It uses a temporary directory for regenerated tables. The [brief generator](brief.py) is optional. See [font information](fonts.md) and [licensing](LICENSE). The proof notes include work developed on 15 December and extended in this edition. AI-assisted exploratory research with internal mathematical and computational checks. No external peer review is claimed.
