# Reproduce the surface-field experiment

Run from this directory with the adjacent [autonomous source](../HDBLAST_AUTONOMOUS_SOURCE_20261228/README.md) directory present. The latter supplies source.py and material.csv. All data are synthetic. Tested with Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8. Leave assertions enabled. The first three Python tests use just the standard library.

```sh
sha256sum -c SHA256SUMS
python3 -IB action.py
python3 -IB feedback.py
python3 -IB audit.py
export OPENBLAS_NUM_THREADS=1
python3 -IB tail.py
python3 -IB reproduce.py
python3 -IB windows.py
python3 -IB distance.py
```

For the 57 trajectories including the fine grids, the second transfer test and a PDF rebuild, use

```sh
python3 -IB reproduce.py --full
python3 -IB windows.py --transfer
python3 -IB brief.py
```

The default reproduction integrates two B trajectories and one fixed-history check. Full mode compares the four CSVs numerically (relative tolerance 5e-6 plus absolute 1e-8 per number). Add --write to --full only in a separate working copy to regenerate the reference tables. Rebuilding the report can change PDF bytes across platforms. The [table audit](audit.py) separately checks signed budgets, Planck integrals by bisection, fluctuation formulas and classifications. The [linear program](distance.py) checks the sharp redistribution constraint with HiGHS.

## Specification

Keep the [two-shell Einstein and scalar dynamics](../HDBLAST_AUTONOMOUS_SOURCE_20261228/gravity.md), [angular multiplets](../HDBLAST_ANGULAR_RESPONSE_20261228/model.md) and the zero initial displacement slopes from the receiver study. Set the AdS radius to one. Mirror the gap, identify the two round traces and count a single new quantum field on their common wall. Initially the outer radius is 2, the gap mass parameter is 8, the tension is 9/8 and both trace and velocity vanish. The emitter spring and angular seed are (0, 3.16e-9) for A and (200, 1e-12) for B. Its initial clock speed compensates the orientation energy. Use degrees 7 and 5, changing the latter to 4 only in the angular test.

The reference [wall action](action.md) has Z = 0.05 and mass 8. The [quantum field](feedback.md) starts in the conformal vacuum. Its squared mass is the cube of the positive part of the fractional excess of squared trace over squared threshold, multiplied by the squared coupling. Use coupling 1, threshold 0.0055 and total weight 0.0001 including the volume conversion. This threshold was selected to give production and a subsequent free interval. This is a finite spectral Hamiltonian model with instantaneous ground energy subtracted from each oscillator, including the derivatives of that subtraction. It uses mean stresses, retains coherent reverse exchange and has no decoherence, scattering or stochastic gravity.

## Files and independent checks

* [results.csv](results.csv) has 22 classical histories and 35 with quantum feedback through emitter age 0.42. The weight column is in millionths. Fields with suffix 375 and 4 are spline evaluations at common receiver radii 3.75 and 4. Other endpoint quantities use the common emitter age. Density and pressure include all matter and omit tension. The gross incoming and returning energies and signed work are per unit solid angle and use receiver proper time. Pump and returned pump are the positive and negative parts of the internal transfer integrated separately. The four cases ending with nonzero mass squared F have blank free-state statistics. Even a free endpoint cannot exclude later recoupling.
* [surface.py](surface.py) evolves inverse-radius cells, the wall trace and complex mode ratios by fourth-order Runge–Kutta. Use four samples per 0.001 of emitter age, cells/40 steps per 0.001, at least 40 for A after 0.18. The refined B control halves the step. The [uniform grid](uniform.md) and its [coupled version](uniform_coupled.md) independently evolve rescaled waves and rotated canonical oscillators. The label high selects a higher-order radial stencil there. The 128-level 320-cell energies agree between grids within 1.2 parts per million for both sources. They share the same model and emitter table.
* At 320 cells, increasing the cutoff through 64, 128, 256 and 512 gives A energies 33.36546, 35.59151, 35.62305 and 35.62540. At 256 levels, doubling the cells to 640 changes A by 0.000031 and B by 0.000037. Halving the time step changes B by less than 9e-8. The strong-weight runs show greater sensitivity. For B at weight 1000, changing both the grid and cutoff changes 47.62 to 54.68. These checks supply no rigorous continuum error bars.
* The two 512-level histories have maximum sampled absolute defects below 0.000287 for the receiver mass, 1.52e-6 for expansion, 2.30e-6 for the trace, 1.51e-6 for charge, 1.58e-10 for the wall energy balance and 8.1e-12 for the quantum energy balance. For A the internal forward integral is 0.00156641, the reverse is 0.00023726 and the expansion work is 0.00048587. Subtract the last two to obtain the remaining proper energy per solid angle. Sector balance alone cannot verify the gravitational trajectory.
* [histories.csv](histories.csv) records 401 nearest samples for each reference trajectory from radius 2 to about 4. [replay.csv](replay.csv) reports eight separate [transfer matrix calculations](spectrum.py) on cubic Hermite interpolants of the mass potential using all 1681 time samples. The energy-weighted sum of absolute occupation differences with the original 512-level solver is below 2.7e-7 for either input. Step halving changes the transferred spectra by less than 6e-9 in this norm. The [high-mode bound](tail.md) on omitted conformal energy is below 0.0023 for those prescribed interpolants. It does not cover interpolation error, renormalization or a change in the trajectories from adding modes.
* [spectra.csv](spectra.csv) gives mean occupations per real standing wave. The classical label denotes passive quantum propagation on a classical background, while coupled uses the evolving feedback system. Multiply by the squared level for counts and cubed level for free energy. Each Planck comparison is matched separately. The [window test](windows.md) uses full-rate histories, including signed amplitudes absent from the compact CSV.

## Literature and scope

[Wentzell boundary dynamics in AdS](https://arxiv.org/abs/1802.00283) motivate kinetic terms on a boundary. Here the receiver is a moving gravitating shell. [Smooth mass quenches](https://arxiv.org/abs/1712.01400) motivate keeping coherent pairs. [Quantum fluctuations during reheating](https://arxiv.org/abs/0909.2712) motivate checking the mean-field approximation. The [resonant selection rule and references](relaxation.md) concern a possible weak interaction after decoupling.

Two recent preprints provide distinct comparisons. [Pair production on prescribed modified-gravity histories](https://arxiv.org/abs/2612.03284) illustrates independent state evolution. [Thermalization after runaway phase transitions](https://arxiv.org/abs/2612.02563) treats the subsequent transport problem. Neither supplies the wall interaction assumed here. The [companion echo study](https://doi.org/10.5281/zenodo.25701682) motivated testing on held-out intervals. No parameter or evidence for this cosmology is inferred from those projects.
