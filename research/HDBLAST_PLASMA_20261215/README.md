# Can the first decay products fit?

Ricardo Maldonado · HDblast · 15 December 2026 · [Research archive](https://doi.org/10.5281/zenodo.25224331)

[Two-page brief](brief.pdf) · [Explore the lepton count](https://maldonado-research.github.io/HDblast/plasma/) · [Reproduce the results](replay.py) · [Previous study](../HDBLAST_PORTAL_20261215/README.md)

HDblast asks if a higher-dimensional event could have supplied the initial conditions for the hot Big Bang. Here we test a subsequent step in four dimensions. Suppose the proposed oscillating field has already produced heavy fermions. Each can decay into a lepton and a Higgs particle. What keeps the decay products from running out of available states before a plasma forms?

**Three of four earlier one-way decay histories cannot retain every emitted lepton at the computed final energy.** The Pauli exclusion principle limits how many leptons can fit. Even assigning them the energy of both products, the fastest history would need at least 2.83 times the available energy to retain them all, to the precision shown. Alternatively, at fixed energy at least 54.17% of the lepton count would have to go elsewhere. A delay can change the available energy as massive particles continue to store rest energy during expansion.

| Parent rest width / mass | Final energy | Minimum lepton energy / final energy | Minimum reduction in lepton count | Minimum reduction in both counts for smooth thermal equilibrium |
|---:|---:|---:|---:|---:|
| $10^{-10}$ | 113,167 | 0.121 | 0% | 0% |
| $10^{-8}$ | 9,511 | 1.436 | 23.78% | 79.46% |
| $10^{-6}$ | 5,034 | 2.714 | 52.71% | 87.26% |
| $10^{-4}$ | 4,827 | 2.830 | 54.17% | 87.65% |

The [endpoint table](threshold.csv) uses the earlier one-way energies at $\ln a=14$, in units of $3M_{\rm Pl}^2\Gamma_0^2$ per comoving volume with the radiation redshift removed. Compare complete conversion at these energies. Retaining the full count needs at least 13,660.73 for the leptons alone and 78,484.40 for a smooth thermal gas of both products at equal counts. For the last column reduce both counts by the same fraction. Percentages are rounded. Particles and antiparticles both count positively. None of these percentages is a matter–antimatter asymmetry.

The previous calculation assumed the energy could be redistributed at once. The comparison tests the much more restrictive hypothesis that the only remaining reaction is decay and its inverse. It leaves open whether interactions in the Standard Model can redistribute energy and change counts fast enough. A failure of this restricted reaction does not rule out other heating mechanisms.

## Five tests that answer different questions

1. **Can the particles fit at any momenta?** [The energy inequality](bound.md) fills the lowest allowed states. With conserved counts and an empty incoming parent shell at every production event, the scale factor must grow by more than 1,000 before 99% of nonhidden energy can be visible. If particles can refill the incoming shell, the energy inequality still applies but this timing proof need not. Under further assumptions, purely forward decays can still finish asymptotically.
2. **Which momenta fill first?** [Reconstructing the free spectra](source.md) gives a local failure in all four examples, even the slowest. In the fastest case at $\ln a=0.125$, the peak lepton occupation would be about 66,000 but just 0.048% of lepton energy is over the local limit. By $\ln a=12$ the excess reaches 80.4%. A peak alone says little about the overall energy transfer.
3. **Does the first crowding survive inverse reactions?** [Bounds on the collision equations](onset.md) allow Pauli blocking, Bose enhancement, inverse decay and expansion without imposing thermal distributions. In the four closed cases a low-momentum Higgs mode reaches unit occupation before the visible share exceeds $7\times10^{-13}$. Its local Bose factor doubles. At that time the change averaged over angles is below 0.63% of the empty-state rate on every crossed parent shell. The estimates also locate the momentum of the first mode. Its free phase is less than one oscillation, calling into question the time resolution of the collision prescription.
4. **What changes if the decay takes time?** [A first-order finite-duration test](duration.md) uses a spin-dependent transition amplitude in the expanding background. By the time the free on-shell calculation reaches unit scalar occupation, the finite-time estimate remains below one for every momentum in the original band in all four cases. In the fastest case the upper bound is 0.000264. Softer modes outside that band and repeated interactions could change the result.
5. **Can the gas reach the prescribed thermal state?** [The constrained equilibrium calculation](equilibrium.md) allows even the ratio of parents to daughters to change at fixed injected counts and energy. Of 384 earlier snapshots, 139 violate the joint fermion energy floor, 225 would require a formal excess of very low-momentum scalars at thermal equilibrium, and 20 admit a smooth thermal solution. These are separate comparisons. They show no actual condensate. Decay and its inverse preserve a 1:1 lepton to Higgs count. A massless gas at zero chemical potentials needs 9:4 with these states.

## What a better model must resolve

The reference starts with an empty gas and visible sector at $H/\Gamma_0=20$. It adopts one narrow production shell, independent parent populations and massless daughter dispersion between events. In an exactly degenerate three-flavour interaction, [at least 157 of the 160 parent combinations](../HDBLAST_PORTAL_20261215/flavor.md) cannot decay directly. A consistent model needs to address that obstruction too.

Next resolve the production interval itself and the coupled decay amplitudes at comoving momenta near $5\times10^{-5}m$. Compare the finite-time spectrum against the first-mode brackets as the switch time and initial state change. Then include screening, particle redistribution and number-changing reactions. An energy-conserving calculation must track how the counts change and which other species carry the energy. Matching a temperature inferred from energy alone would leave those questions unresolved.

These tests cannot distinguish a higher-dimensional cause from a four-dimensional source with the same subsequent particle populations. They give no observational detection, unique cosmological signature or evidence that the proposed transition took place. This is AI-assisted theoretical research without external peer review.

## Relation to earlier work

* Stimulated decay into very soft bosons has long been studied. See [Kaiser, Malaney and Starkman](https://arxiv.org/abs/hep-ph/9302261), [Hannestad and Madsen](https://arxiv.org/abs/astro-ph/9702125) and [Yin](https://arxiv.org/abs/2301.08735). Here we bound the time, momentum and angular effect for a specific expanding source. We claim no priority for stimulated emission.
* [Hahn-Woernle, Plümacher and Wong](https://arxiv.org/abs/0907.0205) study momentum-dependent equations with quantum statistics. [Bernal and Fong](https://arxiv.org/abs/2609.17681) and [Zhao](https://arxiv.org/abs/2610.17084) treat parent occupation and heating or decay in related cosmologies. Our lepton count limit concerns the emitted fermions.
* [Herring et al.](https://arxiv.org/abs/1808.02539) derive a cosmological decay law. [Rai and Boyanovsky](https://arxiv.org/abs/2012.10727) examine finite-time interaction rates. The phase test here supplies a consistency check at fixed momenta. A separate finite-time bound uses a prescribed leading adiabatic spinor.
* [Harigaya and Mukaida](https://arxiv.org/abs/1312.3097), [Mukaida and Yamada](https://arxiv.org/abs/2402.14054) and [Mukaida and Tsuji](https://arxiv.org/abs/2609.01480) study the delay before thermalization and the role of scattering and splittings. Their particle contents and initial conditions differ. The trial removal rate in our comparison does not implement those cascades.

## Reproduction

Use Linux, Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0. Keep the repository or cumulative archive layout. From this directory run

~~~sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B replay.py
~~~

The [workflow](../../.github/workflows/plasma.yml) lists the three inherited inputs, [late.csv](../HDBLAST_SEQUENCE_20261215/late.csv), [history.csv](../HDBLAST_PORTAL_20261215/history.csv) and [runs.csv](../HDBLAST_PORTAL_20261215/runs.csv). The replay recalculates 864 rows in [bound](bound.csv), [source](source.csv), [onset](onset.csv), [duration](duration.csv), [equilibrium](equilibrium.csv) and [threshold](threshold.csv), compares the independent energy estimates and checks all 392 data rows in the [offline chart](../../site/plasma/index.html). Each technical note documents assumptions, columns and numerical checks. The 388 history samples in the chart end at $\ln a=12$. Its four final comparisons use the archived energies at 14. Those energies and the independent estimates at 12 agree within 0.002% relative.

Add **--write** to rebuild the tables in a working copy. The included PDF was generated separately with [brief.py](brief.py), ReportLab and DejaVu fonts. See [LICENSE](LICENSE) for terms.
