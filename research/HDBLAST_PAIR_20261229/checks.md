# Verification and research context

[Main results](README.md) · [Hamiltonian and geometry](model.md) · [Grid definitions](launch.py) · [Recorded inputs and outputs](results.csv)

## Reproduce the tests

Run here with assertions enabled. The first five Python scripts use only the standard library. The extended tests require NumPy and SciPy. Tested with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0.

~~~sh
sha256sum -c SHA256SUMS
python3 -IB audit.py
python3 -IB mixing.py
python3 -IB thermal.py
python3 -IB limits.py
python3 -IB loss.py
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -IB limits.py --extended
python3 -IB matrix.py
python3 -IB independent.py
~~~

For the coupled runs use the full research tree including [the bulk inputs](../HDBLAST_SURFACE_FIELD_20261228/surface.py) and [the classical pump](../HDBLAST_PUMP_20261229/engine.py) with their sibling directories. Install CPU JAX and jaxlib 0.7.2. Use separate processes as below because the classical control imports the earlier study's module named launch. Rebuilding the report uses Matplotlib 3.10.8 and writes pair.pdf.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false --xla_force_host_platform_device_count=1'
python3 -B launch.py
python3 -B mean.py
python3 -IB brief.py
~~~

By default the table generators compare against the supplied files. To replace data, work on a copy and append **--write** to launch.py and mean.py, then to mixing.py, thermal.py, limits.py and independent.py in their own calls. Recheck audit.py and rebuild the report. Recomputed decimal inputs can move last digits of inequalities. These checks use the original archived tables. The tests include no survey data or cosmological likelihood.

## Numerical evidence

* [Pass history](passes.csv) records 185 iterations across 40 configurations with two source laws, offsets 0 and 1 and couplings 0, 1, 3, 6 and 10. This is a selected set, including refinement runs. The two sources use the preceding model's spring and seed pairs $(0,3.16\times10^{-9})$ and $(200,10^{-12})$. Source B is the main comparison. The [12 controls](mean.csv) reuse its initial data with a classical pump and the matching field cutoff. Each model evolves its own wave.
* [Quantum histories](pulses.csv) give $R,\eta,F,\langle Y\rangle,\langle Y^2\rangle$ and the excess **H0** without the drive term. In [the endpoints](results.csv), **G** is the joint ground energy, **H** is excitation, **K** is the bare pump expectation with its constant removed, **chi** includes the interaction, and **free** counts field energy after instantaneous release. A trailing 0 marks initial values. **overlap** is the squared return amplitude, **peak** samples the full energy including the drive. **residual** is the ground eigenvector residual norm, below $10^{-9}$, and the maximum absolute normalization drift is below $4.5\times10^{-12}$.
* Maximum absolute discrepancies on the saved shell grids are below $9.1\times10^{-7}$ for the integrated expansion rate **kdef**, $1.28\times10^{-4}$ for the mass **mdef**, $1.51\times10^{-10}$ for the original wall work **workdef**, $2.77\times10^{-6}$ for conformal work **hdef** and $1.12\times10^{-6}$ for proper work **properdef**. The [audit](audit.py) checks both endpoint budgets and separately integrates the two work terms using the sparse quantum samples. Midpoint reconstruction differs by at most 0.000172 in conformal units and 0.000019 for net proper trace exchange in units of $\xi$.
* [Independent field evolution](independent.md) uses the recorded shell histories. It tests quantum propagation and work, with no independent solution for the full gravitational feedback. A [small dense Hamiltonian](matrix.py) tests two levels against the transformed implementation. The discrepancy is below $2\times10^{-13}$ on the test matrix. The same script checks fourth-order convergence for a smooth unforced case and compares 30 linear programs with the [unitary mixture formula](mixing.md).
* [Limits](limits.md), [spectral distances](mixing.md), [Gaussian constraints](independent.md) and [thermal bounds](thermal.md) answer distinct questions. Their analytic arguments hold under the stated assumptions. Numerical values derived from [Schmidt probabilities](schmidt.csv) test the computed states. Rounding enclosures on the stored inputs do not bound solver errors.

## Refinement and cutoff

The main grid has 320 radial cells, 191 interior pump points on $[-7,7]$, 32 radial pair states in level one and 384 quantum steps. The **space** grid has 319 points on $[-8,8]$ and 56 pair states. The **time** grid doubles the quantum steps. The **radial** grid doubles the shell cells and refines its time step. **box** and **pairs** change the pump domain with its grid and the pair basis separately. For B at $g=10,b=1$ these variations shift $H$ by less than 0.000011 and the field fraction by less than 0.000001. For the centered pulse the first three refinements move $H$ by less than 0.000001.

Holding two levels fixed is a different convergence test. The following rows use B, $g=10$. The last column is the [centered mixture distance](mixing.md).

| Grid | Pump points and half-width | Pair states | Steps | Offset $H$ | Offset field share | Centered $H$ | Distance |
|---|---|---|---:|---:|---:|---:|---:|
| two | 127, 6 | 12 × 8 | 256 | 3.54643 | 15.870% | 0.28974 | 0.04710 |
| larger | 191, 7 | 20 × 12 | 384 | 3.57296 | 15.776% | 0.30190 | 0.04801 |
| wide | 255, 8 | 30 × 18 | 384 | 3.57566 | 15.772% | 0.30313 | 0.04807 |

Changing the number of levels changes the predicted fractions much more than these last grid variations. In particular the centered two-level energy still moves by about 0.4% in the last refinement. No rigorous numerical error bars or high-cutoff estimates are assigned.

## Connections and limits

* [Van Dissel and Zahariade](https://arxiv.org/html/2411.19825v2) compare mean-field and stochastic treatments to a fully quantum oscillator model. Their comparison motivates checking a quantized pump directly. Our random-unitary test assumes the same initial reduced state on each draw and does not exclude general correlated classical sampling.
* [Anderson, Molina-París and Sanders](https://arxiv.org/abs/1502.01892) study semiclassical validity during preheating. Their setting differs from a moving junction. Here the geometry still uses expectation values. Small conservation residuals cannot establish that stress fluctuations are negligible.
* [Li, Fu and Liu](https://arxiv.org/abs/2612.03284v3) compare pair-number and Bogoliubov calculations on prescribed histories. Equivalence in their Gaussian setting gives a useful control. Here the coupled field can be non-Gaussian even with exact even parity.
* [Horodecki, Oppenheim and Sparaciari](https://arxiv.org/abs/1706.05264) give the majorization framework behind the mixture distance. [Araya Satriani and Barra](https://arxiv.org/abs/2405.15949) consider disconnection and information in work extraction. [Endo and Yokoshi](https://arxiv.org/abs/2612.38075) study entropy differences at fixed heat for optical pulses. The latter two concern other systems. They motivate accounting for the measurement protocol and testing more than the energy.

These sources inform the choice of tests. None supplies observational support for this proposed blast, the chosen coupling or the activation threshold.
