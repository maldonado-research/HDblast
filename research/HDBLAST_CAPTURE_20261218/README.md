# Where does the energy go after a collision?

Ricardo Maldonado · HDblast · 18 December 2026 · [Three-page brief](brief.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/capture/) · [Zenodo edition](https://doi.org/10.5281/zenodo.25395571)

**A particle can leave behind a lasting excitation even when the target starts empty.** A nonrelativistic particle hits a fixed target and leaves with lower kinetic energy in the excited outcomes. The target has two internal sites, called donors, each able to exchange an excitation with a common lattice describing the relative displacement of a pair. A bound state includes a localized pair component. A freely separating pair carries energy away in the relative coordinate.

At a precisely tuned coupling, shifting the two donor energies in opposite directions by 1% barely changes how much energy enters the target. It changes how much stays bound by a factor of about 3,208. **This contrast depends on tuning.** When the coupling parameter $q=g^2/a$ varies uniformly by ±1% across trials, the bound probabilities come within 0.17 percentage points of each other.

## The comparison

The particle arrives from the left with energy uniform on 2.24 to 2.26. Probabilities and mean energies count every incident particle. Both outgoing directions are included.

| Outcome | Equal energies | Opposite 1% shifts |
|---|---:|---:|
| Any excitation | 47.705795% | 47.705801% |
| Bound excitation | 31.511025% | 0.010310% |
| Freely separating pair | 16.194770% | 47.695490% |
| On either donor at late times | 22.590294% | 0.005905% |
| Mean energy transferred | 0.55619855 | 0.55619897 |
| Mean energy remaining bound | 0.31511025 | 0.00009823 |
| Mean energy in the escaping channel | 0.24108829 | 0.55610074 |

Bound and free probabilities add to total excitation, up to rounding. The late donor signal is a subset of the bound probability. Energies include the common excitation gap. Both the [stationary and packet data](capture.csv) have [arithmetic enclosures](bounds.md). The source coupling is 2, the gap is 1, the bare donor energies are $d\pm h$ with $d=0.125$ and $h=0$ or $0.00125$, the cubic hopping is $J=0.08$, $a=6J$ and $g^2=ad$. The 1% shifts apply to $d$ before adding the gap. All quantities use model units.

* [How the collision works](scattering.md). The static point interaction couples the internal vacuum to the antisymmetric donor combination and includes the inverse transition. A one-sided packet excites the target with probability strictly below one half. The passing particle can escape while the target stays bound. The fixed contact can take momentum.
* [Why the totals are misleading](ordering.md). Increasing the mismatch spreads the odd spectral law in convex order. In the stated range the probability of excitation and the total mean deposit both strictly increase. The bound probability has a discontinuity at zero splitting when the infinite-time limit is taken first.
* [Why short runs can mislead](clocks.md). At matching destructive interference supports an eigenstate at the lower band edge. A small mismatch turns it into a narrow resonance. For this fixed incident packet the donor signal at $t=T/h^3$ tends to about $0.225903\exp(-93.8081T)$ as $h$ decreases to zero for fixed $T>0$. A different [coupling path](crossover.md) changes the underlying internal time scale to order $h^{-4}$.
* [How much tuning matters](variation.md). A static uniform ±1% spread of $q$ gives 15.88% versus 15.72% bound probability. The spread calculations are numerical sensitivity tests and include a separate analytic limit. Neither the tuning nor the spread is measured.
* [What an observer can tell](resolution.md). For any fixed incident packet even the optimal source-only measurement loses discrimination as $h$ tends to zero. At the specified 1% shifts, adding Gaussian noise of standard deviation 0.01 to signed source momentum limits any event probability change to less than 0.000672, uniformly over packets in this band. With sufficiently narrow preparations and finer resolution, the change can remain detectable.

## What changed and what remains open

The [previous study](https://doi.org/10.5281/zenodo.25394712) followed two prepared donors on separate pair lattices. Here the target starts in its vacuum. One incoming particle can create at most one excitation, shared between both donors and one pair lattice. The additional outgoing particle is essential to this preparation. An incoming wave in the isolated pair lattice [cannot populate a bound state permanently](focus.md). Excitation from the vacuum in this model is possible because the interaction explicitly supplies the required matrix element.

This is a controlled energy-transfer calculation. The model has no dynamical brane, cosmological expansion, plasma collisions, derived temperature or observational signature. It cannot establish extra dimensions or a cause of the Big Bang. [Related work and next tests](context.md) connect the problem to brane collisions, measurement limits, inverse processes and thermalization.

## Reproduce the results

Use Python 3.12 with NumPy and SciPy. The reference environment used Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0. Run in this folder with assertions enabled.

~~~sh
python3 -I -B verify.py
~~~

The verifier checks SHA-256 digests and runs 14 scripts. No network or credentials are needed after installing the packages. [capture.py](capture.py) alone uses the standard library. [A separate finite calculation](grid.md) diagonalizes boxes, matches both directions and tests the inverse transition. It uses an independent infinite-lattice integral for the atom. The largest numerical distance from the 44 intervals was below $7\times10^{-16}$ in the reference run after conversion to floating point. Finite boxes alone cannot certify the fate of a narrow peak.

With mpmath 1.3.0, run **python3 -I -B highprecision.py** for the optional [50-digit comparison](highprecision.md). All 362 integer moment comparisons matched and all 44 numerical values fell in their intervals. See [the brief generator](fonts.md) and [licenses](LICENSE).

## Internal controls

[Threshold state and lifetime](threshold.md) · [Return integral](watson.md) · [Relative phase and memory](phase.md) · [Finite-volume check](finite.md) · [Initial donor preparation with a coupling spread](spread.md) · [Crossing and distribution limits](crossover.md)

These controls start from an excitation already present or from a pair wave. Their probabilities differ from the empty-target scattering experiment above. This is AI-assisted exploratory research with internal proof and computation checks. No external peer review or historical priority is claimed.
