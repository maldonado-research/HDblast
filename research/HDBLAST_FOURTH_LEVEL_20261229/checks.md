# Reproducing the fourth-level experiment

[Study](README.md) · [Angular calculation](four.md) · [Timing](odd.md) · [Clock](clock.md) · [Actuator](filter.md)

Run from this study directory with its sibling research folders. Python 3.12.14 was used on x86-64 Linux. Keep assertions enabled. The five primary checks use the standard library. The two extended checks use NumPy 2.3.5 and SciPy 1.17.0.

~~~sh
sha256sum -c SHA256SUMS
python3 -IB clock.py
python3 -IB odd.py
python3 -IB filter.py
python3 -IB pair.py
python3 -IB audit.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -IB verify.py
python3 -IB four.py
~~~

* [Clock and distance](clock.py) checks 1,080 combinations by contraction of free moments. [Odd counts](odd.py) calls [the duration comparison](odd_timing.py) and checks six tables against 840 Gram entries. [Filter](filter.py) checks return, recoil and the high-frequency energy sum. These calculations are independent of the finite-area propagation.
* [Delay envelopes](pair.py) compares 432 rows against 5,472 complex coefficients. [Audit](audit.py) checks cross-table identities and the conclusions, including the [block-uniform comparison](uniform.md) from [uniform.py](uniform.py). It also replaces the largest eigenvalue by one in the detector error, leaving both weak finite areas above the free thermal ceiling at cutoff 26.
* [Angular checks](verify.py) compare the three-level restriction at energy 20 against the earlier invariant polynomial method, including spectra and odd powers of the vertex through nine between radial states. A coordinate-moment check resolves zero through four outgoing fourth-level particles at one insertion for radial inputs of energy at most four. The vacuum response agrees with the independent time calculation.
* The exact point test explicitly constructs four zonal oscillator ladders through energy 26 and uses the ordinary polynomial $\phi^4-30\phi^2+75$. It checks the **whole matrix** of the omitted norm for 94 incoming states through energy ten, with and without even output selection. This test caught missing cross terms in a preliminary estimate. At energy cutoffs 10, 12 and 14 the upper estimate also dominates the explicit singlet transitions through 20 as a quadratic form.
* [Propagation](four.py) rebuilds 36 evolutions and 3,504 complex radial projections. At cutoff 20 an independent forward DOP853 calculation checks the reversed detector. A value of −1 in **forward_check** marks an omitted comparison. Keep a single BLAS thread for speed. The diagnostics allow truncation and integration errors as detailed in [the method](four.md). Roundoff, launch systematics and the physics of omitted harmonic levels remain separate.

## Rebuild from the earlier launch

Use CPU JAX and jaxlib 0.7.2 for the first step. Matplotlib 3.10.8 is needed only for the last step. A fresh cache is a directory of twelve arrays. To divide the launch into parts, append one or more grid names to its command, choosing from three, adapt, large and full.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false --xla_force_host_platform_device_count=1'
python3 -B ../HDBLAST_UNMEASURED_20261229/launch.py cache
python3 -IB odd_source.py cache
python3 -IB fold.py cache
python3 -IB brief.py
~~~

[Gram construction](odd_source.py) works in the reference quadratures. [Detector folding](fold.py) uses the earlier [radial transformation](../HDBLAST_UNMEASURED_20261229/receive.py). The preparation is the same for both. For the inherited moments and population tables see the [preceding reproduction notes](../HDBLAST_UNMEASURED_20261229/checks.md). To regenerate this study on a copy, append **--write** in dependency order to four.py, odd_source.py with its cache argument, fold.py with its cache argument, clock.py, odd.py, filter.py and pair.py. Rebuild the report last. Changes invalidate the original manifest.

## Primary work and competing explanations

* [Takamizu and Maeda](https://arxiv.org/abs/hep-th/0406235) calculated particle production on colliding walls in five-dimensional Minkowski spacetime. This is a concrete competing source of quanta. Its coupling and collision history differ from the launch and release here.
* [Tan et al.](https://arxiv.org/abs/2203.00277) evolved scalar Kaluza–Klein resonances on a thick brane with dissipative boundaries. A resolved wall could store energy in resonances and leak it into the bulk. The present angular levels are harmonics along the shell. They do not resolve the transverse direction.
* [He, December 2026 preprint](https://arxiv.org/abs/2612.37773) ties spatial smearing to an energy cutoff for a scalar on a two-sphere. This suggests varying angular resolution and occupation cutoff together once a wall response has been specified. Our three-sphere and real-time forcing require independent checks. The power law and conformal results of that paper are not inputs here.
* [Menet, December 2026 preprint](https://arxiv.org/abs/2612.07967) finds boundary-condition dependence for a coupled wall and scalar in an asymptotically AdS model. This motivates varying boundary conditions in a future autonomous launch. Its spacetime and potential differ from this shell.
* [Caleca, Mezzacapo and Roscilde](https://arxiv.org/abs/2610.15530) study obstructions to thermalization in a long-range spin system. A useful methodological comparison is to specify both the measured subsystem and the proposed equilibrium state. Their obstruction does not imply the scalar inequalities here.

The literature motivates checks and alternatives. No measurement, fitted coupling or cosmological likelihood was imported.
