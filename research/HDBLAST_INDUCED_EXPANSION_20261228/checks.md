# Reproducing the fluctuation calculation

Use this directory with [the surface field](../HDBLAST_SURFACE_FIELD_20261228/README.md) and [the prepared source](../HDBLAST_AUTONOMOUS_SOURCE_20261228/README.md) beside it. Everything here uses simulated data. Run with assertions enabled. The first four Python commands use only the standard library.

```sh
sha256sum -c SHA256SUMS
python3 -IB response.py
python3 -IB audit.py
python3 -IB contrast.py
python3 -IB certificate.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -IB independent.py
```

[response.py](response.py) checks the vacuum contractions, free energy variance, change of clock and gravitational constraint using rational arithmetic. [audit.py](audit.py) reduces all 26,880 pairs of real derivatives in [gradients.csv](gradients.csv) to the 32 reported contrasts in [pairs.csv](pairs.csv), including the ratio derivative, and checks [defects.csv](defects.csv), finite differences and receiver changes. [contrast.py](contrast.py) solves the joint comparison and checks the frozen readout. [certificate.py](certificate.py) bounds the optimum on the tabulated decimals using fractions. The last command reruns a pair of trajectories in a different radial coordinate. It needs NumPy and SciPy.

## Full calculations

Tested with Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, JAX and jaxlib 0.7.2 on CPU with 64-bit arithmetic, and Matplotlib 3.10.8 for the report. Install the relevant packages in an isolated virtual environment. The full set requires considerably more time and memory than the checks above. Use one command at a time if memory is limited.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export JAX_PLATFORMS=cpu
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false --xla_force_host_platform_device_count=1'
python3 -IB independent.py --full
python3 -IB ratio_uniform.py
python3 -IB holdout.py
python3 -IB rebuild.py
python3 -IB sensitivity.py
python3 -IB threshold.py
python3 -IB matches.py
python3 -IB retune.py
python3 -IB common.py
python3 -IB cutoff.py
python3 -IB readout.py
python3 -IB joint.py
python3 -IB transfer.py
python3 -IB expanded.py
python3 -IB fine.py
python3 -IB active.py
python3 -IB remaining.py
python3 -IB design.py
python3 -IB brief.py
```

[rebuild.py](rebuild.py) uses fresh scratch space and separate solver processes to regenerate the derivative tables and compare with the saved values. The reference run used the equivalent individual [calculate.py](calculate.py) jobs and [tables.py](tables.py) reduction, with some columns evaluated separately. To reproduce a single column from this directory, run `python3 -IB calculate.py B 320 512 1 k`. This writes a mean trajectory sampled at eight radii and the two derivatives of the rate at 3.75 per level in scratch/B_320_512_1. Columns k_0 through k_7 correspond to radii 2.25 through 4 in steps of 0.25. The central k column replaces k_6. Rows with refine = 2 halve the time step. In the gradients file n starts at 1. The last command rebuilds the illustrated PDF.

The fine-grid calculations cover all 15 B settings. The reference comes from the main tables. The two matched settings use retune and joint. Of the other twelve, fine handles 0.91, active handles four settings and remaining handles seven using a batched Jacobian. The seven were run in three groups and combined in increasing threshold order. Run remaining.py once to compare all seven. The design search is approximate. The rational bounds are verified separately without the numerical optimizer.

The sensitivity and threshold programs compare to their namesake CSVs. Run them without `--write` to preserve the reference values. The 38-point scan plus one local minimizer and the root searches depend on earlier data. Root positions can change slightly across platforms. The precision printed in the CSVs serves reproduction. Use the resolution comparisons below when interpreting the digits.

## What the checks establish

[variation.py](variation.py) evolves the two boundaries and the field between them in inverse radius with a fourth-order Runge–Kutta time step. There are cells/40 steps per 0.001 in emitter age, with at least 40 for A from 0.18 onward. The integration runs to age 0.400. We check the oscillator disk, outward branch, material range and monotone radius and use four bracketing states for cubic interpolation. Reverse differentiation includes both axes of that interpolation. The derivative holds the local interpolation stencil fixed. Recomputing intermediate stages in reverse saves memory.

| Radial cells | Harmonic levels | Time step factor | Rate ratio at 3.75 | Two-radius ratio |
|---:|---:|---:|---:|---:|
| 320 | 128 | 1 | 0.418734 | 17.54599 |
| 320 | 256 | 1 | 0.418560 | 17.50061 |
| 320 | 512 | 1 | 0.418486 | 17.48577 |
| 640 | 512 | 1 | 0.419001 | 17.48560 |
| 320 | 512 | 0.5 | 0.418486 | — |

At 320 cells and 512 levels the maximum absolute discrepancy in k from integrating the acceleration to 3.75 is below 7 × 10⁻⁷. Its derivative has RMS below 1.5 × 10⁻⁷. Both fall by more than sevenfold at 640 cells. The corresponding mass balance discrepancies at 320 are below 8 × 10⁻⁵ and 1.4 × 10⁻⁵. The surface energy discrepancies are below 2 × 10⁻¹⁰ and 1.1 × 10⁻⁹. The differentiated algebraic junction residual is below 10⁻¹² in RMS. It primarily checks the bookkeeping, since it uses the constraint that supplies k.

The [uniform-radius code](independent.md) checks three coherent squeeze directions at one radius. At 320 cells and 128 levels the largest relative discrepancy with reverse differentiation over 18 rate, density and mass derivatives is 0.946% or less. The [two-radius calculation](ratio_uniform.md) checks four ratio derivatives within 0.120%. These checks used 40 signed trajectories. They test selected directions and share the same physical assumptions. They cannot verify every entry in the covariance. [holdout.py](holdout.py) uses the previous NumPy inverse-radius implementation as a separate coding check on six histories, including both fitted settings. The third radius was excluded from the threshold fit but had already been inspected in earlier simulations.

## Relevant research

* [Martín and Verdaguer](https://arxiv.org/abs/gr-qc/9710137) describe matter-induced metric fluctuations. [Hu, Roura and Verdaguer](https://arxiv.org/abs/gr-qc/0402029) separate induced from intrinsic fluctuations and discuss the large-species limit. The calculation here retains only the induced term in a restricted geometry.
* [Measurements in stochastic gravity and thermal variance](https://arxiv.org/abs/2506.23193) treats thermal photons on a cosmological background. The shell instead begins with a conformal scalar vacuum. No photon temperature is inferred.
* [Renormalization of the Quantum Stress Tensor Fluctuations and the Limits of Semiclassical Gravity](https://arxiv.org/abs/2512.17789) motivates testing squeezed states with more than their mean stress. Its fixed-background renormalization does not justify our finite Hamiltonian subtraction.
* [Dynamical thin shells in black hole ringdown](https://arxiv.org/abs/2610.03798) treats moving junctions and nonspherical perturbations in a different geometry. [Gravitational Parametric Instability](https://arxiv.org/abs/2612.28316) studies quadrupolar growth in global anti-de Sitter space. Both illustrate dynamics absent from the round projection. Neither supplies evidence for the proposed blast.

No observational likelihood enters this study. The numerical comparisons do not bound the omitted high-frequency tail, the nonlinear remainder or the response of other geometries.
