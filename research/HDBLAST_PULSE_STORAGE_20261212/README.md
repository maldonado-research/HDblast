# Can a pulse load the field that reverses contraction?

**In one explicit model, yes.** A finite pulse creates particles on an initially empty shell. Their mass falls as they transfer energy to a scalar field. The field keeps climbing after the incoming pulse ends, passes over a narrow barrier, and rolls slowly down the far side. Its temporary negative pressure lets the shell turn outward. As the field moves, friction and particle decay feed a radiation fluid. The equations predict how the energy divides between particles, motion, potential energy and radiation once the couplings and pulse are specified. [Model equations and parameters](field/README.md) · [Versioned study archive](https://doi.org/10.5281/zenodo.25109597)

![Material energy fractions at the end of the pulse, barrier crossing, minimum radius, radiation equality and late time. The radius first decreases from 4.7 to 4.598 and then increases.](storage.png)

This is a homogeneous, spherical calculation in the five-dimensional HDblast model. It assumes an outward-moving source, complete absorption, a particle production rule, a strongly varying particle mass and a chosen asymmetric potential. The numerical choices were explored to find successful histories. Whether nature supplies these interactions and initial conditions is an open question.

## What changed since the earlier study?

The previous calculation put 98% of the captured power into a reservoir with vacuum-like pressure and assigned a constant fractional release rate. Here a particle population can drive the field even after the pulse ends. The potential height, coupling and friction are inputs. The stored fraction and the subsequent transfer rate follow from the equations. This permits a direct comparison against the earlier loading-time obstruction for a fixed harmonic field. [Previous fluid model](../HDBLAST_SOURCE_MOTION_TURNAROUND_20261210/continuous/README.md) · [Earlier single-field exclusion](../HDBLAST_SOURCE_MOTION_TURNAROUND_20261210/scalar/README.md)

The test uses the earlier radius-4.7 geometry and two oscillator preparations. All quantities use project units. The clock in the table starts at the end of the pulse on the receiving shell. The energy fractions refer to local material above the shell tension.

| Center preparation | Time | Field potential share | Radiation share |
| --- | ---: | ---: | ---: |
| Last arriving ray | 0 | 71.82% | 0.79% |
| Field crosses the crest | 0.010808 | 97.74% | 0.94% |
| Shell turns outward at radius 4.59789 | 3.71677 | 95.04% | 4.68% |
| Radiation equals the remaining material | 2107.16 | 49.88% | 50.00% |
| Later numerical cut | 5000 | 0.00293% | 99.99706% |

**The delay is essential.** The pulse lasts 0.00843 on the receiver. A bound from the available energy and the shape of the barrier requires more than 0.01410 to reach the crest on a contracting path followed by a turnaround. The actual time from first light to the crest is 0.01924. At the end of the pulse the field already has 26.11% of the material energy in motion. The field reaches its peak potential later. [Time bounds](bounds/README.md) · [Earlier transition potential and physical precedents](literature.md)

**The outcome is sensitive to the channel that absorbs the pulse.** With all else fixed the field still crosses when 1% of the power goes straight into radiation. At 1.5% it falls back on the first attempt. An isotropic distribution of particle momenta can also produce a turnaround. Increasing its width from 0.008 to 0.010 in the specified momentum units prevents the first passage. These comparisons sample particular models. [Bypass, momentum, coupling and damping tests](scan/README.md) · [Full momentum distribution and numerical quadrature](spectrum/README.md)

**The subsequent radiation interval is conditional.** At time 5,000 a comparison bound permits at least another 67.67 e-folds of growth in radius with the square of the fractional expansion rate within 1% of the linear radiation term. Under the same decay laws the closed model eventually recollapses. This is a later radiation-dominated interval. The earlier accelerated expansion, roughly 75.67 e-folds in the center solution, needs its own tests against spatial disturbances and primordial fluctuation data. The model gives radiation an equation of state and supplies energy to it. A microscopic derivation of the particle spectrum, equilibrium temperature and cosmological observables remains open. [Late-time proof and limits](late/README.md)

## Reproduce the calculation

The second implementation evolves both surfaces on shared outgoing rays, tracks the particle count and separately integrates the expansion dynamics. It recovers the turnaround in both archived oscillator preparations and checks the late expansion against the gravitational constraint. These are numerical checks within one research project. [Second formulation](independent/README.md)

From this directory in the repository or in the complete study ZIP, choose a new or empty output directory. The verifier first authenticates the seven earlier inputs, then runs the six calculations and their physical cross-checks in isolation. The reference installation uses Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8 for the figure. [Input digests](inputs.sha256) · [Verification program](verify.py) · [Plotting code](figure.py)

```sh
python -I -B verify.py --output-dir /tmp/hdblast-storage-replay
python -I -B figure.py --records /tmp/hdblast-storage-replay --output /tmp/hdblast-storage.png
```
