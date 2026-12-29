# Reproduction and scope

Run in this directory with assertions enabled. Keep the preceding [activation study](../HDBLAST_ACTIVATION_20261228/README.md) beside this one. Its four phase files contain the squeezed inputs. The clocks and spectra describe synthetic histories, without observational calibration.

## Verify the stored results

~~~sh
sha256sum -c SHA256SUMS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -IB audit.py
python3 -IB vacuum_check.py
python3 -IB triplets.py
python3 -IB register_check.py
python3 -IB rates.py
python3 -IB fock.py
python3 -IB sectors.py
python3 -IB block.py
python3 -IB switching.py
python3 -IB rotation.py
python3 -IB battery.py
python3 -IB battery_check.py
~~~

The first four use the Python standard library and run in continuous integration. The remaining checks use NumPy and SciPy. Tested on Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0. To regenerate numeric tables pass the option --write to rates.py, sectors.py, block.py, switching.py, rotation.py, triplets.py and battery.py in that order, in a separate working copy. For the report use Matplotlib 3.10.8 and python3 -IB brief.py.

* [Direct sums](audit.py) check the clocks against endpoint bounds, the temperature matches, an explicit ordered resonant sum and numerical inequalities. [Cartesian oscillators](fock.md) check the angular weights, phases and variances independently. The [singlet](block.md) and [sector](projector.md) checks include matrix elements and count-conditioned generating functions.
* [Switching](switching.py) enumerates triples and Fourier signs. [Rotation](rotation.py) independently uses time quadrature and character sums for the full response and total vacuum excitation. Its time orders are the integer part of $40+1.4ML$ and 17 higher. The imaginary residue before normalizing the real vacuum integral was checked relative to the integral, which can be large. [Vacuum tests](vacuum_check.py) check the spectral multiplicities and extremum, including direct Fourier sums, polynomial integration at high precision and 456 comparisons against the finite grids.
* Grid labels are radial cells, frequency cutoff and time-step refinement. Reference 320_512_1 is compared with 640_512_1, 320_256_1 and 320_512_2. Inside each run the smaller cutoffs in [switching.csv](switching.csv) **trim the same state**. The 256-level history also changes the preceding gravitational simulation. Use the full cutoff per history in [rotation.csv](rotation.csv) and [triplets.csv](triplets.csv). Small numerical residuals do not measure truncation error or physical uncertainty. The work can be more sensitive to the cutoff than the parity ratio.
* The earlier [number experiment](../HDBLAST_ACTIVATION_20261228/single_mode.md) used the same diagnostic tolerance. A homogeneous mode is a global observable. It is possible for local subsystems to equilibrate while a global test fails. The benchmark is a free Planck law at matched mean energy, with no chemical potential. Quartic resonance preserves count as well as energy. A fixed-count equilibrium would be a different target.

* [Energy register](battery.md). Two independent constructions check the response. [Direct sums and positive pivots](register_check.py) test 64 supplied states and the exclusions for smaller registers. The [occupation calculation](battery_check.md) checks conservation and inverse evolution in small complete energy sectors.

## Regenerate the release intervals

Use the [coupled solver environment](../HDBLAST_ACTIVATION_20261228/checks.md), including the source, surface and induced expansion folders and JAX and jaxlib 0.7.2. Reproduce the four input spectra as described in that study if needed. In a working copy run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JAX_PLATFORMS=cpu
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false --xla_force_host_platform_device_count=1'
python3 -IB clock.py clock.csv
~~~

This reruns all 32 trajectories with the original feedback, before any post-release scattering. Numerical comparisons use tolerances. Phase controls keep the background fixed when changing a state. The local pulse is an external perturbation. Its work does not feed back into the previous shell equations in this study.

## Primary literature and comparisons

* [Bizoń and collaborators](https://arxiv.org/abs/1608.07227) study the resonant conformal flow on the three-sphere. [Ficek and Maliborski](https://arxiv.org/abs/2610.32600) construct periodic solutions in spherical symmetry. These classical settings motivate checking recurrences. The quantum calculation here retains all angular states within complete levels.
* [Evnin and Piensuk](https://arxiv.org/abs/1808.09173) analyze finite blocks in quantum resonant systems. [Liendo](https://arxiv.org/abs/1701.04830) develops the two-site projector structure for the scalar dilatation operator. The pair calculation here fixes the vertex normalization and includes the clipped eigenvalues. The speed argument uses the geometry of [Anandan and Aharonov](https://doi.org/10.1103/PhysRevLett.65.1697).
* [Das, Galante and Myers](https://arxiv.org/abs/1411.7710) and [Dymarsky and Smolkin](https://arxiv.org/abs/1709.08654) discuss rapid, spatially uniform changes of couplings. The present four-dimensional quartic is classically marginal. The finite sphere sum and switching constraints are derived explicitly above the level of a scaling estimate. [Allen and collaborators](https://arxiv.org/abs/2612.35601) explore quench spectroscopy in other conformal systems. The phase test here uses a specified free basis.
* [Podolsky and collaborators](https://arxiv.org/abs/hep-ph/0507096) distinguish changes of equation of state from thermalization after preheating. Our shell histories have different dynamics. No reheating temperature follows from a pressure ratio.
* Related methodological comparisons include [HDblast's fixed-target history](https://doi.org/10.5281/zenodo.25395571), [finite-pulse discrimination](https://github.com/maldonado-research/black-holes-hrf/tree/main/research/causal) and [energy budgeting](https://github.com/maldonado-research/AntiMatter). These supply questions to test, without importing a coupling or a cosmological interpretation.

These sources provide context. Recent arXiv results are treated as preprints. The comparisons establish neither priority nor a detection.
