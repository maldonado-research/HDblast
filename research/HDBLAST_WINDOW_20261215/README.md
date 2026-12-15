# How long does particle sharing affect production?

Ricardo Maldonado · HDblast · 15 December 2026 · [Two-page brief](brief.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/window/) · [Zenodo](https://doi.org/10.5281/zenodo.25247511)

Suppose a source particle can convert into a boson and a fermion. Initially both outgoing species are absent. A single source particle gives exactly the same yield in the two models here. With many sources, one yields **more pairs** than the initial quadratic prediction and the other yields **fewer**. The difference survives taking the volume to infinity at fixed incoming density.

The change is which final states are concentrated in momentum. Sharing boson modes can stimulate production. Sharing fermion modes can block it. Both models conserve momentum and allow the two daughters to recombine. A large box has more incoming particles and more possible final states. A calculation of derivatives at zero time alone leaves open whether the effect persists at any fixed time as the box grows.

## Main findings

The count $Y$ is the mean number of pairs per mean initial donor. The dimensionless time unit sets the isolated donor's total squared coupling to one. The initial donor band contains $m^3$ modes at independent quarter filling, $m=4,8,12,\ldots$. We compare model B with narrow boson momenta and model F with narrow daughter fermion momenta.

| Setting | Reference | Guaranteed result |
|---|---|---|
| [Flat resonant energies](radius.md) | $t^2$ | B exceeds it by more than $1.09t^4$ and F falls short by more than $1.76t^4$ through $t=0.04$. |
| [Massive relativistic energies](dispersion.md) | $t^2$ | B exceeds it by more than $0.73t^4$ and F falls short by more than $1.39t^4$ through $t=0.02$. |
| [Prescribed expansion](expansion.md) | Common leading count $Q$ with redshift and coupling envelope | B exceeds it by more than $0.75\tau^4$ and F falls short by more than $1.42\tau^4$ for duration and integrated coupling $\tau$ each at most 0.02. |

These are positive-time guarantees in the specified models. At flat resonance and $t=0.04$ the leading prediction is 1,600 pairs per million expected initial donors. The bounds separate the two yields by more than 7.29 per million. The [interactive study](../../site/window/index.html) and [brief](brief.pdf) use the simpler shared interval through 0.02. The limits established here concern the mean. The Hamiltonian has no independent collisions between daughters, and the initial donor population is an input. No measured cosmological signal, thermal plasma or mechanism producing the donors follows from these inequalities.

**A warning about small simulations.** The [sixth-order coefficient](diagrams.md) in B is positive for the smallest box and negative for every larger allowed box. For that smallest box the enhanced yield eventually drops below the quadratic prediction near 0.82917 and below the isolated donor probability near 0.88535. The [crossing proof](ladder.md) applies only to that box.

## What changes when daughters scatter?

A [two-family extension](scattering.md) lets a daughter fermion from each family scatter into new species and return. The new species gain particles while the total pair yield initially decreases. At leading order the decrease in pair count is one fifth of the mean number of redirected fermions. This is a coherent effect. In a separate one-dimensional calculation with two donors, the sign switches near 1.68 in B and 1.59 in F. Each crossing is unique through time 2 for that input. A macroscopic plasma has many more channels.

**How general is the initial reduction?** For a weak source with fixed phase, arbitrary unitary scattering that acts only from two pairs onward can only lower the fourth-order yield or leave it unchanged. The [sharp bound](variance.md) gives the largest possible loss and shows why reversing the source phase can change the sign. For the [constant two-family interaction](strength.md) the fourth-order loss is at least one fifth of the redirected count at any duration. This last comparison holds for coefficients in the production strength. The finite-strength crossing example above shows why that qualification matters.

## How to check it

The [previous study](../HDBLAST_DELAY_20261215/density.md) obtained a fourth-order coefficient for finite density. This edition uses tapered coupling profiles and a sharp initial band. It proves a finite time interval for these new profiles. The [common proof](window.md) first sums absolute values of connected momentum diagrams. At high orders it pairs the vacuum bosons while retaining the fermion operators. The second count gives a convergent series that controls the tail uniformly in volume. The [signed sum](diagrams.md) and [sharper estimate](radius.md) further improve the flat case. A [local sixth-derivative bound](local.md) independently guarantees the initial signs on a shorter interval.

In the repository or extracted cumulative archive, from this directory run

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B replay.py
~~~

The numerical replay uses the Python 3.12 standard library. It also checks the presence of the matching website files. Run individual scripts for a calculation alone. The [workflow](../../.github/workflows/window.yml) repeats the checks. The [PDF instructions](fonts.md) cover the optional document build.

| Program | Check |
|---|---|
| [certify.py](certify.py) | Exact overlapping momentum sums, two path recurrences and uniform error budgets |
| [words.py](words.py) | 5,040 commutator histories plus a separate recursion |
| [ladder.py](ladder.py) | Rational certification of the two crossings, including errors between grid times |
| [fock.py](fock.py) | Direct sparse quantum evolution on 544 one-dimensional input patterns and reverse transfer outside the prepared band |
| [diagrams.py](diagrams.py) | Signed connected processes through six vertices, with checks against direct evolution |
| [sixth.py](sixth.py) | Polynomial reconstruction from integer momentum sums over 14 grids and a fifteenth check |
| [redistribution.py](redistribution.py) | Error bounds for two-body scattering and its inverse at fixed density |
| [scatter.py](scatter.py) | Exact checks on 512 initial patterns and two finite-time sign changes |
| [variance.py](variance.py) | Ordered integrals, 27 noncommuting pulse schedules and signed-drive counterexamples |
| [strength.py](strength.py) | Constant-coupling response and momentum sums through side 32 |
| [radius.py](radius.py) | Refined kernel and fermion bounds, including the 0.04 guarantee using the sixth coefficient |

## What the literature changes

* [Wild and Alhambra](https://arxiv.org/abs/2210.11490) develop convergent dynamical cluster expansions for short-time evolution. [Huang et al.](https://arxiv.org/abs/2411.08741) bound changes in Gaussian environment models. Here the momentum and spatial estimates address the intensive pair count and an unbounded boson field in a particular conversion model.
* The smallest B example is a resonant Tavis–Cummings ladder with an initially inverted ensemble and vacuum radiation. [Keeling](https://arxiv.org/abs/0901.4245) discusses collective oscillations and the approach to a semiclassical limit. The specific crossing tests here average a binomial distribution of donor numbers.
* In [Bernal and Fong](https://arxiv.org/abs/2609.17681) expansion opens new fermion states in a restricted momentum range. In [Chávez et al.](https://arxiv.org/abs/2612.12005) additional bosonic channels affect energy transfer. [Cosme](https://arxiv.org/abs/2612.17544) models energetic particles and their scattering in a related reheating scenario. These preprints motivate testing moving physical acceptance and scattering separately. In this study the filters stay fixed in comoving momentum.

The next physical test is to combine the reversible scattering channel with nonconstant energies, an expanding background and a physical angular kernel. The calculations do not identify the origin of the universe or establish priority for the mathematical techniques. AI assisted with analysis, code, checks and writing. See [license](LICENSE).
