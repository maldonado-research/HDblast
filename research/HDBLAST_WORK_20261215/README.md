# Who pays for a rapid decay?

Ricardo Maldonado · HDblast · 15 December 2026 · [Two-page brief](brief.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/work/) · [Zenodo](https://doi.org/10.5281/zenodo.25228049) · [Earlier study](../HDBLAST_SOFT_20261215/README.md)

HDblast asks whether a higher-dimensional event could start a hot Big Bang. One proposed sequence involves heavy particles converting into leptons and scalars. In an [earlier short-time calculation](../HDBLAST_SOFT_20261215/cost.md), the pair received at least 25.3% more energy on average than the participating parents would carry at readout. That pulse was imposed from outside. Here we ask where the energy goes when the source can recoil.

**A source with its own energy can give energy to the decay products or take some back.** In a static quantum example, doubling the length of the interaction region reverses the mean transfer. The sign survives a bound on repeated conversions. The effect is small in the example. In a second, exactly solvable model, two interactions can convert the same fraction of parents and transfer energy in opposite directions. A conversion rate alone cannot determine how much energy the products receive.

## What changes when the source moves?

Imagine a coordinate moving through a region where the parent can become a pair. The coordinate slows down if the products gain energy, and speeds up if they give energy back. An energy-conserving Hamiltonian accounts for both. The coordinate is a test system. We have yet to identify a cosmological field that would play this role.

In the [scattering example](clock.md), the parent has momentum $P$, energy $\Omega$ and gap $d=\Omega-P$ above the lowest pair energy. The source enters with kinetic energy $K=0.42d$. The illustrative choices are $P/\Omega=\sqrt{0.9996}$, width-to-mass ratio $\eta=10^{-6}$ and a cutoff at pair energy $P+4d$. The interaction has a sine-squared spatial profile of length $L$. Its length also gives its unperturbed duration in the chosen units.

| Interaction length $dL$ | Mean change per conversion, first approximation | Direction with repeated conversions included |
|---:|---:|---|
| 8 | +5.32 parts per million of $\Omega$ | Source gives energy to the pair |
| 16 | −0.70 parts per million of $\Omega$ | Pair gives energy to the source |

The [error bound](certificate.py) establishes the signs at these parameters. The parts per million are estimates from the first Born approximation. Both cases use static free energies. They cannot be compared numerically with the 25.3% bound as if only the source had changed.

With finite $K$, no pair can receive more than $K$ **in addition** to the parent energy in this model. A very short interaction then produces vanishingly few pairs. Taking the infinite-source limit first gives the opposite short-duration behavior for the total energy in the leading approximation. The order of these limits matters.

## What happens in the expanding calculation?

Here expansion is prescribed and a pulse still switches the interaction on and off externally. These tests examine that prescription separately from the moving quantum source.

* **The youngest particles.** Giving all births the same rise and fall time $\tau$ allows the two parts of the pulse to overlap. [Integration over birth times](ramps.md) gives finite energy at any fixed positive $\tau$. For the cubic ramp studied here, the leading pair energy per incoming parent scales as $6\eta/(5\tau)$ as $\tau$ tends to zero. The count grows only logarithmically. The [interactive chart](https://maldonado-research.github.io/HDblast/work/) compares 24 settings. The energy ratio can be large even when scarcely any pairs form.
* **The clock used to time the pulse.** [Sixteen further comparisons](ensemble.md) fix the duration in either conformal time or the proper time of a comoving observer. With the shortest readout and proper duration 6,400 in inverse field-mass units, the pair energy is about 39% above its parent reference. The count per incoming parent divided by $\eta$ is only about $10^{-21}$. The reference counts parents in proportion to their conversion probabilities.
* **The energy accounting.** During switching, the calculated number of bare particles depends on how many high-frequency modes are retained. For the [two terms in the energy balance](work.md) the same logarithmic dependence cancels in the final difference. A change of subtraction convention shifts both terms. The [one-parent calculation](ledger.md) shows how a low cutoff can even give the wrong sign. A smooth cutoff that moves with expansion contributes its own work if it changes the interaction.
* **A useful baseline.** For a real pulse that vanishes at both ends, the [static external-source calculation](static.md) bounds the work using the integral of the squared rate of change of the pulse. The work is strictly positive at this order for a nonzero pulse. The recoiling source evades that conclusion because the prescribed waveform has been replaced by a dynamical interaction.

## What remains unresolved

The expanding examples use leading spontaneous amplitudes and free massless daughters. The static models keep one parent and a continuum of pairs, with no background expansion. The exact point interaction has a serious limitation. Sending its high-energy cutoff to infinity at fixed bare parameters suppresses conversion to zero. The smooth example's finite-coupling sign guarantee also assumes a fixed cutoff. None of these calculations yields a temperature, a measured signal or evidence that a higher-dimensional event occurred.

The next test is to specify a source with a physically motivated spectrum in the expanding model. Match its parameters at more than one energy, track the source, interaction and particle energies together and check stability as the cutoff changes. The [flavor rank](../HDBLAST_PORTAL_20261215/flavor.md) and [fermion count](../HDBLAST_PLASMA_20261215/bound.md) constraints still apply to their respective models. Producing an actual plasma also requires mixing, inverse reactions, scattering and redistribution of particle momenta.

## Related work

* [Jacob et al.](https://arxiv.org/abs/2108.13369) relate changes of internal and kinetic energy in quantum scattering. [Cepollaro et al.](https://arxiv.org/abs/2607.20602) discuss making quantum control autonomous. We use the spectral density of the earlier HDblast calculation and make no priority claim for autonomous control or scattering theory.
* [Baacke and Pätzold](https://arxiv.org/abs/hep-ph/9912505) and [del Río et al.](https://arxiv.org/abs/1703.00908) address renormalized fermion stress and Yukawa interactions in an expanding background. [Baacke, Boyanovsky and de Vega](https://arxiv.org/abs/hep-ph/9907337) discuss initial-state singularities. [Herring and Boyanovsky](https://arxiv.org/abs/2511.22465) treat self-consistent energy-conserving condensate dynamics. The finite-part comparison here does not perform that field-theory renormalization.
* [Boyanovsky and Herring](https://arxiv.org/abs/1904.12343) study cosmological Yukawa decay with a scalar parent. [Mukaida and Tsuji](https://arxiv.org/abs/2609.01480) examine reheating without immediate thermalization. These systems give context for future work and differ from the proposed initial state.

## Reproduction

This is AI-assisted theoretical research without external peer review. Keep the repository or cumulative archive layout. Use Linux, Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0. From this directory run

~~~sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B replay.py
~~~

[Replay](replay.py) verifies 360 rows in [clock](clock.csv), [contact](contact.csv), [static](static.csv), [ramps](ramps.csv), [ledger](ledger.csv), [moving](moving.csv) and [ensemble](ensemble.csv), the interval sign check and 24 [offline chart](../../site/work/index.html) cases. See the [workflow](../../.github/workflows/work.yml) and [inherited horizons](../HDBLAST_PLASMA_20261215/duration.csv). Use **--write** in a working copy to regenerate the tables. The [PDF generator](brief.py) uses ReportLab and DejaVu fonts separately. See [LICENSE](LICENSE).
