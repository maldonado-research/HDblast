# Can a hidden bath heat the visible universe?

Ricardo Maldonado · HDblast · 15 December 2026 · [Zenodo edition](https://doi.org/10.5281/zenodo.25216780)

[Two-page summary](brief.pdf) · [Interactive radiation and timing test](https://maldonado-research.github.io/HDblast/thermal-bath/) · [Previous pulse and scalar power study](../HDBLAST_SCALAR_POWER_20261214/README.md)

**The question after the blast is where the energy goes.** A scalar field on the expanding shell can lose energy to an unseen hot fluid. The same interaction must respect thermodynamics and leave a universe filled mostly with visible radiation. In the model tested here, replacing constant drag by a force that responds to chemical potential changes the expansion enough to require a new calculation of primordial fluctuations.

## What changes when the bath carries charge?

A [recent five-dimensional model of warm inflation](https://arxiv.org/abs/2612.08191v1) gives a concrete relation between charge, temperature and energy transfer in a slowly evolving state. We test that relation on the HDblast histories, then propose two ways to continue it in time. The extensions are hypotheses. We use a homogeneous four-dimensional approximation after the shell match.

* **The simplest force fails a thermodynamic check.** If the force is proportional to field velocity and one source supplies both energy and charge, the bath would lose comoving entropy just before a smooth reversal at finite charge. The [derivation](evolve.md) identifies exactly when that happens.
* **One alternative passes this check.** Let the force depend on field velocity minus a chemical drive. Then the rate of change of log comoving entropy per e-fold is a nonnegative square. Two numerical implementations agree through the first reversal for eight starts at the old reference crossing and ten earlier starts.
* **The old scale calibration changes.** In the strongest original minimal example, applying this new law at the old crossing reduces the remaining accelerated expansion from 56.44 to 35.05 e-folds. Starting earlier and locating the reference wavelength again gives the [following results](remap.csv). These use the old length choices, initial charge parameter 1/3, thermal normalization 1000, and instantaneous decay of the remaining scalar into visible radiation at the end of acceleration.

| Original input 0, initial drag | E-folds after the new crossing | Temperature / expansion rate | Extra radiation in neutrino units |
|---:|---:|---:|---:|
| .01 | 57.32 | 1.13 | .033 |
| .03 | 57.01 | 2.03 | .097 |
| .10 | 56.58 | 4.13 | .302 |
| .30 | 56.23 | 7.48 | .755 |

**Can we improve the last column just by changing the split?** Pool all the field and fluid energy and allow any instantaneous split at the same endpoint, with no other entropy reservoir. For initial drag .30 and initial charge parameter 1/3 the [entropy bound](exit.md#4-can-pooling-the-scalar-and-fluid-energies-rescue-the-strongest-drag) still requires at least .2205 extra neutrino units in all five examples. In the original .30 history the bath already holds 20.89% of the energy. The illustrative target of .20 extra units requires at most 19.97%. At drag .10 the bound is much lower, leaving room for an alternative decay mechanism.

**The initial charge matters.** In [35 additional histories](exit.md#5-sensitivity-to-the-initial-charge-and-coupling) we change the initial charge and the coupling scale together. At charge .350, entropy still forbids the trial target .20 in all five strong-drag examples. At .375 it permits the target, yet leaving the bath isolated gives more than .74 extra units. We need a mechanism to discharge the fluid and heat visible particles.

At the baseline charge, increasing the initial drag here makes the high-temperature approximation more plausible but leaves more energy in hidden radiation. The last column depends on the exit. A comparison with observations needs the actual perturbations of this fluid and a likelihood. The calculations do not establish a higher-dimensional origin of the Big Bang.

## Which assumptions can be kept?

| Question | Result within the stated assumptions |
|---|---|
| [Can the two descriptions share one extra dimension?](bath.md) | [Matching both gravity and length scales](hierarchy.md) gives a formal temperature below 0.410 times the expansion rate in all 48 calibrations, outside the high-temperature regime. |
| [Can the earlier oscillator reservoir supply the force?](oscillator.md) | Even the exponential response with adjustable constant coupling misses the target by over 95.1% somewhere in 20 e-folds on each of the 32 histories. |
| [Does the duration of noise matter?](memory.md) | At fixed response, exponential noise with a correlation time of one expansion time retains 52.66–57.47% of the white-noise contribution to power. |
| [Can a single source maintain thermal fluctuations?](charge.md) | The minimum charge implied by equilibrium covariance conflicts with [constant drag](persistence.md) by ten e-folds before the end in [all 48 tests](transport.md). Extra transport or a different state could change the conclusion. |
| [Could the hidden fluid itself become visible radiation?](exit.md) | With conserved radiation energy after accounting for expansion, no other entropy reservoir and thermal normalization at least 1000, even the most favorable limiting case leaves at least 0.8745 extra neutrino units. Decay of the remaining scalar is a separate energy source. |
| [What happens if we only change the temperature in the old power model?](refit.md) | One of 20 recalibrations narrowly clears 90% of incident energy below a trial cutoff. The result changes with the initial prescription. |

**Next discriminating calculation.** Evolve scalar, radiation, charge and metric fluctuations together for the new force. Compute the response and noise consistently, including the correlations of energy and charge. Track relative density fluctuations through a specified decay into visible matter and recalibrate the length, tilt and tensor ratio before testing against data. [Dynamical holographic evolution](https://arxiv.org/abs/2302.06618) and [fluctuating fluids with chemical potentials](https://arxiv.org/abs/2611.35959) offer relevant methods. No new scalar power prediction is assigned to the evolving force here.

## Reproduction

Keep the sibling research directories and their input files in place. The [workflow](../../.github/workflows/thermal-bath.yml) lists the exact checkout, Python image and wheel hashes. On Linux with a C++17 compiler, Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0, run here

```sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B replay.py
```

[Replay](replay.py) checks the previous input manifest and recomputes thirteen CSV tables with 330 rows. It compares each numeric field at relative tolerance 0.000003 and runs the tighter internal checks described in the notes. The optional PDF generator [brief.py](brief.py) requires ReportLab and DejaVu fonts. The interactive page is [self-contained](../../site/thermal-bath/index.html).

AI-assisted theoretical and numerical research. This study has not been externally peer reviewed. [License](LICENSE) covers text, figures and data under CC BY 4.0 and code under MIT.
