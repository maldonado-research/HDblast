# What does a quieter start cost?

Ricardo Maldonado · HDblast · 1 January 2027 UTC · AI-assisted theoretical and numerical study

[Five-page report](report.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/coupling/#reservoir) · [Previous edition](https://doi.org/10.5281/zenodo.25858975) · [Sources](sources.md)

HDblast asks whether a pulse in a higher-dimensional space could have driven a hot phase on a lower-dimensional shell. The example starts with an expanding shell and a prescribed source. It leaves the origin of both open.

**Two different problems can hide behind the same expansion history.** The mean drag leaves the size of quantum fluctuations undetermined. The expansion rate can also conceal how little visible radiation remains after heat escapes into the bulk. This study examines those two problems in separate calculations.

## A lower limit on initial uncertainty

The [previous test](../HDBLAST_STATE_TEST_20270101/README.md) found that one classical noise prescription violated quantum uncertainty. An alternative Gaussian channel supplied additional noise. The [new oscillator model](model.md) derives both fluctuations and drag from a positive, explicitly time-dependent Hamiltonian. The commutator check at 0.05 e-fold passes, and a separate time-domain calculation reproduces the late variance. Keeping the same response while changing the initial correlations changes both the late power and the energy cost.

For response time .00343 and starting momentum twice the Hubble rate, impose the smallest length meeting the two scale tests. Ask how quiet the field velocity can be while still giving the target variance at that point. The normalized field and velocity covariance determinant has a quantum minimum of one.

| Allowed preparation at this boundary | Smallest determinant |
|---|---:|
| One common momentum shift fraction | 17.60 |
| A fraction for every frequency and reservoir | 4.19 |
| The same freedom with excess energy at most 100 | 54.13 |

The energy cap is illustrative, in units of half the physical Hubble rate per real mode. A [global inequality](bound.md) and an attaining profile give the minimum in this family. No conclusion about arbitrary quantum states follows. The [fixed illustration](cost.md) in the interactive article uses a different temperature.

## What survives the scale checks?

In the [120 calibrations](fits.csv) we use the same finite relaxation time for both drag channels. For the lower of the two starting momenta, four out of 15 histories meet the curvature and launch momentum benchmarks with independent inputs. None of the 15 meet both when initial correlations cancel the extra velocity noise completely. The [local proxy index](band.md) spans 0.96265 to 0.96373 over all fits. The amplitude at one wavelength is imposed. Neither that calibration nor the proximity of the slope to a reference value establishes a fit to cosmological data.

## Can the shell stay hot?

A [separate calculation](feedback.md) reopens one thermal continuum after acceleration in the earlier one-spring example. At full transmission with no return the shell reaches $H=.01$ only 0.139 bulk time units earlier. Yet the bulk mass term supplies **99.81%** of the expansion constraint there. The visible comoving energy is down to **0.181%** of its opening value. The fully open channel is an extreme assumption.

The [first-return calculation](return.md) finds that some grazing rays come back. At weak broadband emission in the planar limit, about 0.119% of emitted comoving energy meets the wall again by the reference cut. A large-loss case requires tracking transport in the changing spacetime. The two calculations cannot be combined by simply adding this fraction back.

## Derivations and checks

| Question | Analysis | Reproduce |
|---|---|---|
| Which direction carries quantum noise? | [Stationary junction](bath.md) | [bath.py](bath.py) |
| Can displacement coupling reproduce the response? | [Expanding line](expansion.md) | [expansion.py](expansion.py) |
| Does the velocity model preserve the commutator and project correctly? | [Hamiltonian and spectrum](model.md) | [Startup](startup.py) · [Late projection](projection_check.py) |
| How does preparation change energy and uncertainty? | [Optimal shifts](cost.md) | [cost.py](cost.py) |
| What length fits the reference amplitude? | [Calibration](scales.md) · [Boundary data](thresholds.csv) | [calibrate.py](calibrate.py) |
| What minimum uncertainty is necessary? | [Inequality](bound.md) · [Energy limits](budget.csv) | [bound.py](bound.py) · [budget.py](budget.py) |
| What changes at nearby wavelengths? | [Slope and running](band.md) | [band.py](band.py) |
| How fast can the shell cool? | [Prescribed history](heat.md) · [Gravity](feedback.md) | [heat.py](heat.py) · [feedback.py](feedback.py) |
| What reaches the shell again? | [Planar propagation](return.md) | [rays.py](rays.py) |

Keep [the receiver](../HDBLAST_COUPLING_20270101/README.md) and [state test](../HDBLAST_STATE_TEST_20270101/README.md) in their sibling directories. Run here with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. Checks require assertions enabled.

    set -e
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    sha256sum -c SHA256SUMS
    for test in bath expansion startup projection_check cost calibrate bound budget band heat feedback rays
    do
        python3 -IB "$test.py"
    done

For all slopes use the --rows option of [band.py](band.py). To regenerate the tables use the --write option of [calibrate.py](calibrate.py) followed by [budget.py](budget.py) with the same option. The optional [report builder](report.py) also uses Matplotlib 3.10.8. The [workflow](https://github.com/maldonado-research/HDblast/blob/main/.github/workflows/pulse-reservoirs.yml) runs the numerical checks. See [LICENSE](LICENSE).

**Decisive next calculation.** Derive the frequency and direction dependence of absorption, emission and their fluctuations for a single wall material. Evolve the returning radiation, metric, field and visible fluid with that same response. Then test the predicted visible entropy and perturbation spectrum without adjusting initial correlations at each wavelength. A model that gets the expansion right while leaving the shell cold has failed the intended hot-phase test.
