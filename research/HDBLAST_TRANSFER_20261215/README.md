# Can scattering leave more energy in the new particles?

Ricardo Maldonado · HDblast · 15 December 2026 · [Two-page brief](brief.pdf) · [Interactive comparison](../../site/transfer/index.html) · [Zenodo](https://doi.org/10.5281/zenodo.25249393)

Two initially present particles, called donors, can each turn into a boson and a fermion. Both daughter species begin empty. Two newly made fermions can scatter into other species. Every reaction can run in reverse. When the interactions have been switched off, how much of the original energy is in the daughters?

**Particle counts alone can give the wrong answer.** In one calculation, scattering raises the final mean number of pairs and lowers their energy. A longer pulse in the same system increases both. The external control can supply energy or take it back, so we also calculate its work. In a second regime, the energy gain survives a bound that makes the external work negligible.

## Read the results by question

| Question | Result in the stated model |
|---|---|
| [Can the gain survive switch-off?](grid.md) | Yes. At duration 15 the daughters retain about 1.08736 energy units with scattering, up from 0.69109 without it. The control extracts about 0.08549 units with scattering. At duration 5 the count increases but the energy falls by 0.04929. The calculation includes the whole connected momentum grid. |
| [What if the pulse does no work?](resonant.md) | With exactly matched free energies, the pulse does zero net work. For equal scattering and conversion strengths the fraction in daughters averages to **43/68 or 63.24%**, versus 50% without scattering, as the uniform exposure range grows. At more than twice the conversion strength this mean falls below 50%. |
| [Do other momentum states erase the gain?](shell.md) | In a finite one-dimensional model with a decay above threshold, the gain exceeds 13% of the initial energy averaged over the specified pulse durations. The magnitude of the net switching work is below 2 × 10⁻⁸ of the initial energy in each run. The proof requires weak interactions, a long time and two prepared donors. |
| [How does a changing energy mismatch affect the answer?](detuning.md) | In a separate expanding model with a decay below threshold the difference in counts changes sign once through time one, between 0.366 and 0.368. This example retains redshift, scattering and inverse reactions. The guaranteed gains are tiny and the source is externally controlled. |
| [Can gradual switching remove a positive count change?](pulse.md) | A smooth switch-off can leave a positive gain over a band of mismatches. Varying duration and varying energy at fixed duration can give opposite signed averages, even when the distribution of their product is the same. |
| [What if individual mismatches vary across the source?](spectrum.md) | For a common pulse and the stated centered Gaussian or Cauchy distributions, the fourth-order change in count is negative at any nonzero scattering strength. A selected mismatch can give the opposite sign. |

The first three results concern **energy** and two donors. The last three primarily concern **counts**. Their parameters and approximations differ. In particular, the fourth-order coefficient in weak production at fixed scattering and the sixth-order coefficient when both couplings are reduced are different limits. The [preceding study](../HDBLAST_WINDOW_20261215/README.md) explains the early resonant decrease and the role of recombination. Here, completing the pulse lets us measure free energies unambiguously.

## What if the particles lose phase coherence?

The [interactive curves](../../site/transfer/index.html) and brief show the coherent model. We also let the system lose phase information while the particles can still react.

* **Noise that follows the pulse.** At exact energy matching, the long-exposure daughter fraction depends on [which states the noise distinguishes](dephasing.md). It tends to 60% if the noise distinguishes individual occupations and 62.5% if it distinguishes only pair counts. Without scattering both tend to 50%. For weak scattering, the [time needed](slow.md) grows as the inverse square of its relative strength at fixed positive dephasing per exposure.
* **Allowing other momenta.** In [model F with occupation dephasing](noisy_shell.md), scattering still adds more than **8.5 percentage points** to the mean daughter energy fraction for a uniform range of finished exposures from zero to 100. Mean exchanges with the drive and noise are bounded separately. The pulse is very weak and long.
* **Noise at a fixed physical rate.** On the previous exposure scale, conversion vanishes as the coupling goes to zero in a fixed box. At [longer durations in model B](kinetic.md), a rate equation with an explicit error bound shows how the energy source changes. At scaled duration 20, scattering raises the count but lowers the daughter energy. At 150, the donors supply the gain despite less energy from the noise. At 300, the noise supplies about 79% of the gain. In this model the noise has no finite energy budget.

These are separate assumptions about the loss of coherence. The numbers cannot be combined into a prediction for a single physical environment.

## Why this matters for HDblast

A model of the onset of a visible plasma needs energy transfer that survives decoupling. The examples show how to test that requirement and why it is insufficient for a thermal plasma. All start with prepared donors, specified couplings and initially empty daughter modes. The main zero-work example assumes coherence over long times. Its noisy extensions prescribe a measurement process. The expansion example prescribes the scale factor. Neither the source population nor the pulse is derived from a higher-dimensional event. These calculations supply no observational evidence for such an event or a temperature prediction.

The next test is a **population at fixed density with open channels, redshifting energies and a finite coherence time**. Replace prescribed noise with a reservoir whose energy is tracked and whose forward and reverse rates follow from its available states. Increase the number of occupied modes with volume. Keep a record of the free daughter energy, the donor loss, interaction energy and work due to changing couplings and background. Test whether a gain survives the spread of energy mismatches and the additional inverse channels before fitting a kinetic description.

## Reproduce the calculations

Run from this directory in the repository or the cumulative archive. We used Python 3.12 with NumPy 2.3.5 and SciPy 1.17.0. The [workflow](../../.github/workflows/transfer.yml) pins the environment and numerical packages. The replay checks the local files and uses the preceding study's verified graph bound.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B replay.py
~~~

* [resonant.py](resonant.py) compares the formulas against five-state matrix exponentials, eigenvectors and exact coefficients. [shell.py](shell.py) reconstructs the matched subspaces and tests the analytic error bounds.
* [grid.py](grid.py) enumerates the connected occupation basis, integrates the full evolution and measures work. [grid_exact.py](grid_exact.py) uses a different enumeration, integer arithmetic and a Taylor remainder bound on the two model B examples. Use the flag `--cross-check` to compare to the numerical integrator.
* [detuning_check.py](detuning_check.py) verifies the change of sign with redshift and [record_check.py](record_check.py) compares two independent single-channel treatments.
* [pulse.py](pulse.py) gives rational bounds for pulsed conversion. [spectrum.py](spectrum.py) checks the ordered integrals for averaging over mismatches.
* [dephasing.py](dephasing.py) checks the exact mean bound and compares two solvers. [slow.py](slow.py) checks the time scale and [noisy_shell.py](noisy_shell.py) verifies the error and work bounds in the box. [kinetic.py](kinetic.py) compares an integer calculation with a separate sparse rate evolution.
* The [brief](brief.pdf) can be rebuilt using the [font and build notes](fonts.md). The [interactive comparison](https://maldonado-research.github.io/HDblast/transfer/) runs offline from the archive.

## Connections to other work

* [Guarnieri et al.](https://arxiv.org/abs/2001.01723) account for switching work in a collision model. Here we separate the work done by the pulse from energy exchanged with a dephasing channel.
* [Burgarth et al.](https://arxiv.org/abs/2301.02269) and [Balmaseda et al.](https://arxiv.org/abs/2608.31090) study errors in resonant approximations. A finite-dimensional integration by parts controls the effect of discarded transitions here.
* [Herring et al.](https://arxiv.org/abs/1808.02539) study how cosmic expansion changes decay kinematics. [Bhusal et al.](https://arxiv.org/abs/2512.16203) compare perturbative and nonperturbative fermion production in a specific reheating model. These works motivate tests of time dependence and of the regime in which a kinetic approximation is useful.
* [Bonitz et al.](https://arxiv.org/abs/2612.16379) review distinct relaxation processes in nonequilibrium plasmas. A retained energy fraction alone cannot establish that a distribution has relaxed.

AI assisted with the analysis, drafting, code and checks. The calculations have internal cross-checks and remain open to independent review. No claim of priority is made for the techniques. See [license](LICENSE).
