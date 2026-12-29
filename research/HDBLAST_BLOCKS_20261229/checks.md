# Reproducing the scattering and equilibrium tests

[Overview](README.md) · [Finite evolution](method.md) · [Projection](project.py) · [Previous preparation](../HDBLAST_PROBE_20261229/checks.md)

From this directory with the surrounding research tree retained, run the following read-only checks. Use Python 3.12 and keep assertions enabled. The commands through cartesian_blocks.py use the standard library. The final evolution uses NumPy 2.3.5 and SciPy 1.17.0 in the recorded run.

~~~sh
sha256sum -c SHA256SUMS
python3 -IB audit.py
python3 -IB obstruction.py
python3 -IB local.py
python3 -IB extension.py
python3 -IB higher.py
python3 -IB phase_check.py
python3 -IB dark.py
python3 -IB intervals.py
python3 -IB cartesian_blocks.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -IB cartesian_blocks.py --rotated
python3 -IB flow.py
~~~

To regenerate from the launch, add CPU JAX and jaxlib 0.7.2. The PDF uses Matplotlib 3.10.8. These two steps are separate from the standard and extended arithmetic replays.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false --xla_force_host_platform_device_count=1'
python3 -B project.py
python3 -IB brief.py
~~~

[project.py](project.py) imports the previous launch and release routines and calls the independently checked physical-frequency overlaps from [finite.py](../HDBLAST_PROBE_20261229/finite.py). It includes the repeated ground preparation once per grid. To check just one grid use e.g. **python3 -B project.py adapt**. It tests individual population and overlap entries at absolute tolerance $10^{-7}$ and moment entries at $2\times10^{-7}\max(1,|v|)$. These portability thresholds are not bounds on accumulated errors. The close phase cancellations require more than checking individual entries. Rebuild derived quantities after changing inputs.

On a copy, regenerate tables with **--write** on project.py (all grids), cartesian_blocks.py, obstruction.py, local.py, higher.py, dark.py, flow.py and intervals.py in that order. Keep previous studies in their sibling directories. The local test also uses the previous [unrestricted moments](../HDBLAST_PROBE_20261229/correlations.csv). Re-run all checks including the integer phase calculation and rebuild the report. The manifest describes the original distribution. Last digits can vary with numerical libraries.

## What the checks cover

* [Projection](weights.csv) contains 5,456 unnormalized probabilities per preparation through $N=60$. [Low](cross.csv) and [high](high.csv) overlap tables give the upper triangle between distinct initial products in the same block for $N\le30$ and $30<N\le60$. Each entry is the inner product of pump vectors, conjugating **left**.
* [Parity checks](phase_check.py) use directed integer arithmetic, including square roots and a Taylor bound, on the recorded decimal projections. [Protected weights](dark.csv) and [omitted-block tests](intervals.py) use floating-point evaluation. [Obstructions](obstruction.py) check singlet multiplicities separately by characters and use rational probabilities. See [higher modes](higher.md) for the unrestricted moment comparison.
* [Cartesian validation](cartesian_blocks.py) uses direct ladder operations. The [invariant evolution](flow.py) checks this reference, the three-state solution, symmetry, positivity, completeness and a doubled-area identity. The 4,968 per-count [contributions](counts.csv) and 216 [intervals](paths.csv) are re-evaluated at absolute tolerances $10^{-11}$ and $10^{-12}$. The finite-area and high-moment studies use different cutoffs.
* [Local](local.py) and [additional channels](extension.py) check normalized matrix elements, commensurability and competing processes. The arithmetic of a small-area expansion does not control its remainder at the finite example area.

## Related primary work

* [Bizoń and colleagues](https://arxiv.org/abs/1608.07227) study the classical conformal cubic wave equation on the Einstein cylinder. [Craps, Evnin and Luyten](https://arxiv.org/abs/1707.08501) analyze a special rotating sector after weakly nonlinear time averaging. Their results motivate testing the validity of averaging in the available time.
* [Evnin and Piensuk](https://arxiv.org/abs/1808.09173) give the finite Fock-block organization of quantum resonant systems. Here we retain harmonic degeneracy, exploit the angular invariant ring and use projected pump overlaps. No priority claim is made for the block method.
* [Fittipaldi de Castro and Benalcazar](https://arxiv.org/abs/2607.03535) study the role of irreducible subspace dimensions in thermalization in spin systems. We use a direct population witness for a scalar field. [Rosenhaus and Schubring](https://arxiv.org/abs/2610.19130) derive kinetic descriptions for large-component systems. The few-level field here has no demonstrated large-component limit.
* [Yamada](https://arxiv.org/abs/2612.02563) follows the scalar spectrum and thermal bath after runaway bubble collisions with expansion and suppressed splittings. This suggests testing source duration and the competition of scattering and splitting. The blast model has yet to derive a bath, collision kernels or a gravitational-wave spectrum.

These are targeted literature comparisons, including recent preprints. None supplies an observed HDblast event or a coupling for this shell.
