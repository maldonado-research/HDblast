# How fast can a local source populate distinct pair states?

Ricardo Maldonado · HDblast · 15 December 2026

[Two-page brief](brief.pdf) · [Shared bosons](overlap.md) · [Finite density](density.md) · [Explore 253 spacings](https://maldonado-research.github.io/HDblast/delay/) · [Numerical table](delay.csv) · [Zenodo edition](https://doi.org/10.5281/zenodo.25245465) · [License](LICENSE)

**The number of available states can be a very poor guide to how many actually fill.** In a model with 64 occupied donors and 64 empty pair modes, the same 64 complete conversion pulses can produce one pair or 64. The difference is the waiting time between pulses. At an intermediate spacing, reducing the transfer probability of each isolated pulse from 100% to 50% nearly doubles the yield.

HDblast asks whether a higher-dimensional event could supply the initial conditions of the hot universe. Here we ask a narrower question. Given a population of donor particles, how quickly could one local coupling fill many independent combinations of their decay products? We assume an initially empty band, a separate boson partner for each fermion, and coherent conversion in both directions. We have no observation of the proposed event or demonstration that a plasma forms.

## How waiting helps

In the [previous experiment](../HDBLAST_SHARED_20261215/shell.md), changing individual coupling signs by hand let successive donors address different combinations of pair states. A spatially uniform local interaction at fixed parent momentum has less freedom. For one helicity in the [massless daughter model](expansion.md), it selects one combination. Free evolution changes the relative phases at rates set by the summed energies of the pairs. At precisely equal energies even a very long wait reaches only one combination.

Let $W$ bound the spread in angular frequencies and $T$ be the elapsed time. Put $x=WT/(2\pi)$. In the following example, the 64 frequencies have spacing $W/64$, spanning $63W/64$. All have equal contact weight. Each donor receives one ideal pulse and the 63 gaps have equal duration. The column labels refer to the probability of converting one donor into an **empty** band. The last column bounds the mean for any schedule through one fixed direction, even with additional donors. Upper limits in the table round up.

| $x$ | Mean at 100% | Mean at 50% | Upper limit |
|---:|---:|---:|---:|
| 0, ordered impulse limit | 1.000 | 1.000 | 1 |
| 1 | 1.051 | 1.254 | 3.418 |
| 10 | 5.090 | 10.152 | 14.856 |
| 32 | 27.622 | 24.439 | 39.146 |
| 63 | 64.000 | 32.000 | 64 |

At $x=10$, successive directions overlap by 0.959 in amplitude. A complete pulse fills the direction the next pulse mostly revisits. That fact alone [limits the complete schedule](pulses.md) to a mean below 6.051. At fixed elapsed time and fixed nonzero angle up to a full swap, packing ever more equally spaced pulses into the interval eventually drives the mean toward **one**.

## What the bounds say

* **First two modes.** With two possible pair modes and free choice of the contact weights, the [exact supremum](short.md) for positive duration is $1+\sin^2(\min(WT/2,\pi/2))$. Two ideal swaps attain it in the pulse limit.
* **Many modes.** A [finite inequality using Hermite polynomials](bound.md) bounds how quickly occupation can pass from the contact into the rest of the band. To reach 64 pairs on average through one direction requires $x\ge55.3996$. A designed sequence spanning the full width achieves it at $x=62.015625$. The chart's slightly narrower band accounts for its value of 63.
* **Long times and multiple directions.** The sharp leading capacity with one direction, growing supply and enough modes is $x$. Even a [chain with constant, bounded coupling](bound.md#can-a-source-with-bounded-strength-reach-the-same-rate) reaches that coefficient. For [several independent directions](multi.md), the leading upper coefficient counts the rank of the coupling from the directly addressed subspace into its complement. A direction isolated from the rest adds no sustained flow. The estimates allow arbitrary donor mixing and inverse transfer. If donor filling is bounded by $f$ in the covariance sense, multiply the normalized limits by $f$.
* **Finite duration and energy.** In a separate [16-mode calculation](finite.md), reducing the gap between pulse starts by a factor of four at unchanged strength and pulse width lowers the mean from 15.981 to 3.497. A smaller timing adjustment can improve the yield. We derive its leading optimum for short rectangular pulses. Mean switching work vanishes in the symmetric example while individual energy changes fluctuate.
* **Expansion.** For the moving parent in the [expanding benchmark](expansion.md), the mean inside the narrow band swept by its instantaneous resonance stays below $f(1+9.64\times10^{-11})$ for a single fixed momentum and helicity. The system may populate modes outside that band. Many parent momenta can also share daughters. Adding single-momentum bounds indiscriminately would double count physical states.

## Relation to other work

The bandwidth coefficient and the use of independent wave packets have established precedents. [Biborski](https://arxiv.org/abs/2606.19012) constructs orthogonal packets for Landauer transport. [Santos Pires, Amorim and Lopes](https://arxiv.org/abs/1909.12402) analyze transients and recurrences in finite leads. [Moriya, Nagao and Sasamoto](https://arxiv.org/abs/1901.07228) study a domain wall and Bessel statistics in the XX chain. Here the finite inequalities ask what **any** donor control can do before a steady state is assumed. We make no priority claim.

[Israel and Mayeli](https://arxiv.org/abs/2301.09616) discuss spectral concentration in time and frequency. [Umanskii et al.](https://arxiv.org/abs/2608.18049) bound a reservoir truncation error in quantum transport. The multichannel calculation here instead bounds the occupation left outside an explicitly constructed subspace, using only the spectrum and the contact rank.

[Bernal and Fong](https://arxiv.org/abs/2609.17681) study expansion opening fermion states in a specific seesaw cosmology. [Bhusal et al.](https://doi.org/10.1088/1475-7516/2026/06/064) examine Pauli suppression and fragmentation in a quartic inflaton model. Their sectors and production mechanisms differ from this benchmark. Neither their reheating rates nor their temperature laws follow from our bounds.

## What changes when two parents share a boson?

In a [four-pulse calculation](overlap.md), two parent momenta have distinct outgoing fermions and share two boson modes. All pairs have the same total energy. A donor converts and returns, leaving a relative phase that lets a second donor access a previously blocked combination. Three donors can now transfer all three pairs with certainty. The total free energy and momentum remain fixed. Giving every fermion its own boson would have limited the count to two.

This example assumes selected momenta and controlled timing. A 5% error in one pulse area lowers the three-pair probability to 72.25%. Averaging that area over a full cycle gives 25% and a mean count of 1.97444. The [second chart](https://maldonado-research.github.io/HDblast/delay/#three) varies that one pulse. The brief and first chart describe the original matched case.

* **Control cost.** For arbitrarily large powers of two $K$, [a construction with two fixed coupling patterns](capacity.md) approaches $K+1$ pairs from $K$ independently addressable donors of one family and a single reusable donor of the other. The required absolute pulse area grows at least as $K^{3/2}$. The construction can take far longer.
* **A short expansion interval.** With [two selected plane-wave modes](volume.md) and the specified bound on the sum of Yukawa strengths, even the probability of all three transfers is below $1.058\times10^{-12}$. Keeping a [whole momentum region fixed](slab.md) instead, the limiting upper bound on that probability is about $2.901\times10^{-5}$. The latter calculation retains three incoming donors and disjoint outgoing fermion sets. The effect of sharing on count probabilities is bounded by a constant divided by the volume.

## What if the incoming density stays fixed?

A [short-time calculation](density.md) lets different parent momenta share both bosons and fermions. The first correction to the mean count contains a positive sum of squared boson weights and a negative sum of squared fermion weights. A third term accounts for depletion of the donors. Detuning lowers the correction further.

In two model examples with 25% donor filling, every donor behaves identically in isolation. Concentrating the emission into a common cube of boson momenta gives a limiting fourth-order coefficient of **+0.285108** per initially occupied donor in expectation. Concentrating it into a common cube of fermion momenta gives **−0.951775**. Both quadratic coefficients equal one in the chosen time unit. A simple factorized rate equation fitted to that first term exaggerates the magnitude of the next one by 50%.

These are derivatives taken in finite boxes before taking the large-volume limit. The calculation leaves open the time interval over which the expansion is useful at fixed density.

**Next physical test.** Bound the short-time error uniformly in volume, use a relativistic dispersion with a physically motivated vertex, and let daughters scatter independently. Test the result against a kinetic calculation at the same density.

## Reproduction

Use Python 3.12 with NumPy 2.3.5 and SciPy 1.17.0. From this directory in the repository or extracted archive run

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B replay.py
~~~

[delay.py](delay.py) uses integer arithmetic for the Hermite limit on a quarter-step grid, and floating-point matrices for the three pulse sequences. Its optional **--write** flag regenerates [delay.csv](delay.csv). Columns give $x$, the dimension-capped path limit, its minimum with two short-time bounds, and means for angles $\pi/2,\pi/4,\pi/64$. The [independent check](independent.py) uses triangular response equations, a separate eigensolver and rational bounds for the two expansion examples. The replay also runs [short pulses](short.py), [several directions](multi.py), [constant coupling](chain.py) and [finite contacts](finite.py), then checks the embedded chart against all 253 rows. It also tests [elementary particles](overlap.py), [area bounds](area.py), [angular geometry and signs](walsh.py), [finite box probabilities](volume.py) and [increasing volumes](slab.py). The [direct occupation expansion](seriescheck.py) and [cube sums](density.py) check the finite-density result. The [PDF instructions](fonts.md) are optional.

AI assisted with analysis, code, verification and writing. These are theoretical calculations and numerical checks. Independent scientific review is welcome.
