# Do probability-conserving spin-one corrections change the fate of the particle beam?

A previous HDblast pulse simulation found that collisions removed about one third of the directional stress supplied by electric acceleration. Near a resonance, one quantum state of two opposite charges exceeded a probability limit. Two ways of correcting that spin-one channel were available at individual collision energies. Here we use each correction in every opposite-charge encounter throughout the recorded pulse. [Preceding study](../HDBLAST_VECTOR_PULSE_20261129/) · [Definitions of the two corrections](../HDBLAST_VECTOR_PULSE_20261129/repair/)

**The beam survived both corrections.** In the finest paired runs, the largest of its three directional pressures reached **78.54%** or **78.69%** of the final gas energy density. At these particle speeds, comparable pressure in all three directions would give about **33.33%** in each. Both treatments left roughly **two thirds** of the directional stress produced by other processes in the gas. This narrows the physical issue for this benchmark. Enforcing elastic probability conservation in this one channel still leaves the electric drive strong enough to sustain a preferred direction. [Paired results](live/COMPARISON.json)

![Directional pressure in the finest three runs and correction-dependent changes in angular scattering at selected energies](dressed-vector-pulse.png)

## The same expanding shell with three collision laws

The radius, birth history, incident waves, fermion and mediator masses and coupling are the same as in the preceding study. Each trajectory evolves the local fields using the actual particle current. The comparison uses common particle births and proposed collision partners and times. Each law accepts the proposals according to its own differential scattering rate. A fresh control with the original interaction uses this same random sampling procedure. The table reports a representative species, measured in the wall frame at time 7.05, from 32,768 tracks and 8,192 time steps.

| Quantity | Original interaction | Symmetric phase correction | Coupled K-matrix correction |
|---|---:|---:|---:|
| Accepted collisions | 63,382 | 63,678 | 63,525 |
| Directional pressure imbalance $Q$ | 0.45325 | 0.45147 | 0.45308 |
| Largest pressure / energy density | 0.78703 | 0.78535 | 0.78687 |
| Net directional stress removed by collisions, relative to production in all other processes | 32.61% | 32.90% | 32.65% |
| Distance from a thermal gas fitted to energy and momentum, using 20 cells | 0.36310 | 0.35831 | 0.36338 |

The original resonance alone, which omits vector exchange, gave $Q=0.61899$ on the preceding finest run. In the current study, seven distinct collision seeds at a fixed coarser birth sample give a paired mean change in $Q$ relative to the common control of $+0.00006\pm0.00124$ for the phase correction and $-0.00121\pm0.00102$ for the K-matrix correction. Errors here are standard errors over collision seeds. The differences change sign between realizations. These runs resolve the large surviving anisotropy and leave the relative ranking of the two corrections uncertain. Additional particle and time-step refinements are included in the comparison. [Paired comparisons and seeds](live/COMPARISON.json) · [Full time histories](live/EVOLUTION.json)

## How a change in individual collisions reaches the gas

The corrections can matter appreciably at a particular pair energy. At 30 times the mediator rest energy, the two corrections increase the opposite-charge angular transport cross section by 5.40% and 5.65%. At 60 times that energy unit the increases reach 13.74% and 14.09%, even though the total scattering cross sections change by less than 0.4%. The angular transport quantity weights encounters by their change of direction in the pair’s rest frame. The directional pressure in the shell frame also depends on which particles meet, their energies and the electric field that accelerates them between collisions. [Finite-mass matrix elements and cross sections](kernel/)

On the finest original history, reweighting each recorded collision by its new differential rate gives a 0.46% or 0.51% increase in the magnitude of the total signed collision impulse, holding that history fixed. Opposite-charge pairs above five mediator rest energies account for nearly all of that change. The pulse simulations in the table allow the trajectories, currents and fields to respond. When three equal copies of their final populations are placed along perpendicular axes, the independently measured particle directions also retain a signal. Among the hardest tenth, the angular count differs from every single moving classical thermal gas by at least **41.66 percentage points** for the phase correction and **41.08 points** for the K-matrix correction in the finest sample. [Event weights and angular diagnostics](analysis/WEIGHTS.json) · [Direction-counting test](../HDBLAST_AXIAL_CURRENT_20261121/triad/)

## What the probability check covers

Each prescription gives an exactly unitary, finite-mass opposite-charge $J=1$ elastic scattering matrix in its continuous formula. The Monte Carlo calculation interpolates five complex amplitudes, retains their interference with the other angular waves, and samples the resulting positive spin-averaged rate. The other partial waves and the same-charge interaction use the earlier perturbative expressions. Neither construction uniquely determines a microscopic interaction. Number-changing reactions, spatial inhomogeneity, a dynamical source for the particles and feedback on the shell radius are further physical questions. An observational prediction connecting such a pulse to the Big Bang remains open. [Analytic prescriptions](../HDBLAST_VECTOR_PULSE_20261129/repair/) · [Primary literature](../HDBLAST_VECTOR_PULSE_20261129/SOURCES.md)

## Numerical checks and replay

An independently implemented angular projection checks the continuous cross sections at 123 energies. The production implementation reproduced the total and angular transport cross sections within 3.27 parts per million on that grid. A separate probability bound covers the rejection sampler throughout its interpolation domain. The code checks the energy of all possible pairs during each collision step and after each scattering. The conservative ceiling stayed below 101 mediator rest energies in the finest runs, within the table’s upper limit of 256. Doubling the table resolution in two paired seeds for each correction reproduced the reported endpoint pressure, 20-cell distance and accepted event counts with the same proposal clock. [Independent validation](validation/) · [Table-refinement runs](live/REFINEMENT.json)

Different CPU math libraries can change the last digits of near-threshold spinor and quadrature comparisons. The replay checks the physical cross sections and trajectory quantities, tests the small diagnostic residuals against their numerical accuracy, and reports file hashes so exact matches are visible.

The replay uses Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and a C++17 compiler. Run the following from the study directory with its pinned predecessor files available. Choose a new or empty output directory. Matplotlib is optional for the figure.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -I -B study.py --verify --jobs 2 --output-dir /tmp/hdblast-dressed-vector-results
python -I -B figure.py --output dressed-vector-pulse.png
~~~
