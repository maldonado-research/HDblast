# Reproduction and research context

[Study](README.md) · [Particle evolution](evolution.md) · [Numerical comparisons](counterexample.md)

## Standard checks

Use Python 3.12 with assertions enabled, with the earlier research folders beside this one. Run from this directory.

~~~sh
sha256sum -c SHA256SUMS
python3 -IB front.py
python3 -IB pressure.py
python3 -IB storage.py
python3 -IB charge.py
python3 -IB four.py
python3 -IB check.py
python3 -IB run.py --check
python3 -IB four.py --check
~~~

The first six Python commands use the standard library. The last two also require a C++17 compiler called c++. They compile in temporary directories, repeat the calibrations, integrate all standard runs and compare the numeric tables within 5 × 10⁻⁹ absolute tolerance. Use **python3 -B report.py** with Matplotlib 3.10.8 for the illustrated report in a working copy. PDF metadata can differ.

The [launch program](launch.csv) and [wave endpoints](waves.csv) are unchanged from [the radial study](../HDBLAST_STREAMS_20261230/README.md). The particle solver uses the fine disabled program only. To regenerate the three full wave comparisons follow [the earlier instructions](../HDBLAST_STREAMS_20261230/checks.md) through the nine raw diagnostics from capture.py. Use their directory as RAW and a separate existing directory as OUT.

~~~sh
python3 -IB pressure.py RAW OUT
python3 -IB storage.py RAW OUT
python3 -IB charge.py RAW OUT
python3 -IB run.py OUT --extra
python3 -IB four.py OUT/four.csv --extra
~~~

The last two commands independently add the 16,512-step particle grid. Both particle fits hold the training parameters fixed on all finer grids. The full scalar diagnostics contain 86,697 samples. The [pressure](pressure.csv), [charge](charge.csv) and [storage](storage.csv) tables use all of them. The included [bulk histories](targets.csv) and [source budgets](budgets.csv) use 517 nodes per run for separate checks.

## Numerical checks and limitations

* [front.py](front.py) integrates the absorbing background and its test rays independently. The sampled thresholds apply to that background. The [clock check](angle.md) uses rays leaving at a common angle through the last observed hit.
* [check.py](check.py) compares the radial limit with the earlier code. At 8,256 steps the largest discrepancy over selected endpoints at half reflection is below 8 × 10⁻¹⁰. The [24 runs](runs.csv) include 9 cases on each of the first two grids and 6 on the third. The traces in [paths.csv](paths.csv) use the middle grid. The sentinel −1 indicates no hit yet. A zero-reflection front is a probe.
* On the 8,256-step grid of those runs the largest absolute mass, expansion-rate, work, charge and packet balance error is below 8.1 × 10⁻⁹. The largest relative adjacent-ray identity residual is below 9.41 × 10⁻⁸. The absolute two-interval residual is below 2.36 × 10⁻⁹. The smallest sampled spacing divided by the label step exceeds 1.73.
* [four.py](four.py) checks a separate calibration with higher wall pressure and a different angular ramp. Its minimum recorded spacing per label step is about 0.708. Its largest combined diagnostic including the relative ray residual decreases from 3.61 × 10⁻⁶ at 2,064 steps to 2.29 × 10⁻⁷ at 8,256 steps and 5.73 × 10⁻⁸ at 16,512. These numerical diagnostics give no rigorous continuum or stability guarantee.
* Windows, parameter starts, stress examples and the charge multiplier were selected while examining the data. The tests have no assigned significance level. The targeted fits are specific to a single simulation and include a change of receiver material.

## Literature and connections

* [Langlois and Sorbo](https://arxiv.org/abs/hep-th/0306281) study bulk graviton emission and return in five-dimensional brane cosmology. [Iofa](https://arxiv.org/abs/1502.01855) treats return times and the stress from repeated bounces. These are precedents for considering a distribution of angles. The present system has two finite moving walls.
* [Moschidis](https://arxiv.org/abs/1812.04274) gives a characteristic initial-boundary value analysis for spherically symmetric massless Einstein–Vlasov matter with reflection at AdS infinity. Its regularity results do not certify this moving-boundary discretization.
* [Wu and Most, November 2026 preprint](https://arxiv.org/abs/2611.12831) develop a fully kinetic numerical relativity approach in three spatial dimensions. Their work motivates an independent particle method to test the single-family approximation.
* [Ben-Dayan et al., December 2026 preprint](https://arxiv.org/abs/2612.13982) study static photon shells with a cosmological constant. Their results concern equilibria and cannot set a return fraction for this time-dependent model.
* [Zou, 29 December 2026 preprint](https://arxiv.org/abs/2612.46186) constructs static spheres with a common metric and different velocity distributions. Compare [Maldonado's related static study](https://doi.org/10.5281/zenodo.25776343). Here we ask what remains distinguishable during a pulse, with finite endpoint accuracy and additional measurements. Neither static construction is a proof of the dynamical result.

The next calculation should evolve simultaneous return angles and allow recapture at the receiver. First recover the radial and one-cone limits. Then check the order and energy of every crossing, and test the [three-moment bound](pressure.md) even when the [charge argument](charge.md) ceases to apply. A separate physical step is needed to derive an observable tied to the early universe. The model here has no calibrated map from AdS units to a cosmological data set.
