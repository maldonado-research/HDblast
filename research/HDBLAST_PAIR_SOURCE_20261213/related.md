# Related calculations and limits of the comparison

The [HDblast matter study](https://github.com/maldonado-research/HDblast/blob/c0154edeb586fdc53ddcbb0115c034c8e57459cb/hdblast/checkpoints/2026-09-22_scalar-profile-branch-and-matter_zenodo-22922928/HDBLAST_SCALAR_PROFILE_BRANCH_AND_MATTER_20260922/matter/MATTER_EXTENSION_AND_RESIDUAL_VACUUM.md#L49) requires compatible renormalization of the matter stress and its source. That study used a scalar coupling. The corresponding electromagnetic calculation needs a current and stress tensor obeying the same work identity. An asymptotic occupation multiplied by a time-dependent energy during the pulse cannot establish that identity.

The [earlier production review](https://github.com/maldonado-research/HDblast/blob/c0154edeb586fdc53ddcbb0115c034c8e57459cb/research/HDBLAST_CHECKPOINT_20260927/literature/methods.md#L376-L390) pointed to reflectionless profiles as a useful null test. [Ahmadiniaz et al., sections V.3 and VII](https://arxiv.org/abs/2205.15946) distinguish a vanishing signal at a selected momentum from the yield in the other modes. Their spinor example in equation 44 gives a calibration of the present pulse calculation. Neither test identifies the in-pulse particle energy.

## Cross-checks from other projects

* The [fixed-state comparison](https://github.com/maldonado-research/dmde-research/blob/34c6347fab1018f9e4bd707c5270270bbabe5ba6/research/rounds/2026-10-02-source-adapter-preflight/README.md) separates differences in the source from differences in the trajectories it produces. A quantum and a local calculation should first see exactly the same external fields.
* The [signed transport example](https://github.com/maldonado-research/AntiMatter/blob/69c01f5e3fb6567933383cbaca8b1760371c34d8/research/rounds/2026-10-01_transport_gate/README.md) illustrates how a source with zero time integral can still drive a response. For a Dirac field the issue is coherence. Even when the vector potential returns to its starting value the evolution operator can mix positive and negative energies.
* The [closed-shell transfer study](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/cc46c81000db55e21b652f124db2659a605b6de1/checkpoint_2026_12_12/coherent/00_READ_FIRST.md) illustrates how storing energy before dissipation can affect a bounce. It uses different input and damping assumptions. No bounce condition follows here from the particle number.

The project calculations share an author and provide methodological comparisons. Independent observational evidence is absent.

## What was checked

On 13 December 2026, before this edition, the Zenodo [creator search](https://zenodo.org/api/records?q=metadata.creators.person_or_org.name%3A%22Maldonado%2C%20Ricardo%22&all_versions=true&size=25&sort=mostrecent) returned 160 distinct versions. The [ORCID search](https://zenodo.org/api/records?q=metadata.creators.person_or_org.identifiers.identifier%3A%220009-0009-3937-6527%22&all_versions=true&size=25&sort=mostrecent) matched 150, all in the creator set. The ten others shared a series with an ORCID match. Both searches returned the same nine latest records. The only addition since the [spherical-current inventory](https://doi.org/10.5281/zenodo.25141685) was that edition. We checked public metadata and selected methods.

## Literature used to test the source

* The logarithmic cost of pulse design has a precedent in [Magland, theorem 1.7.1](https://arxiv.org/abs/0903.4363). The spectral variable, factors of two and target state matter. [Our derivation](scattering.md) keeps the one-sided inequality and treats moving energy projectors explicitly. We claim no priority for the underlying scattering principle.
* [Kamiński and collaborators](https://arxiv.org/abs/1807.05386) study interference in pulse trains at the level of momentum modes. [Scattering calculations with resolved spin and helicity](https://arxiv.org/abs/2403.15206) also distinguish amplitudes from their spin sums. These motivate working with a full four-component propagator and bounding the integrated signal, including modes far from a selected cancellation.
* A [2026 analysis of fermionic correlations](https://arxiv.org/abs/2611.25507) distinguishes oscillator labels from physical Landau levels. In [the parallel magnetic test](levels.md) each excited physical level has multiplicity two and the lowest has multiplicity one. Correlation measures alone do not determine the current.
* The [2026 analysis of vacuum polarization for arbitrary electric polarization](https://arxiv.org/abs/2602.00873) treats the induced current and energy-momentum tensor together, including the subtraction in section V. It gives a route to testing the regulator dependence in our [local model](cone.md). Its homogeneous results cannot by themselves establish transport on a curved shell.

These links document selected methods and prior results. The bounds on the specific shell, the tests on its sampled histories and the pulse comparisons in this edition should be checked against their own derivations.
