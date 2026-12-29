# Reproducing the unmeasured field experiment

[Study](README.md) · [Finite propagation](smooth.md) · [Clock bound](clock.md) · [Input construction](../HDBLAST_PROBE_20261229/checks.md)

Run these checks from the study directory with the surrounding research folders. Python 3.12.14 was used. Keep assertions enabled. The first six scripts use the standard library. The final two use NumPy 2.3.5 and SciPy 1.17.0. Use a platform with extended precision for NumPy long double, as on x86-64 Linux.

~~~sh
sha256sum -c SHA256SUMS
python3 -IB speed.py
python3 -IB kick.py
python3 -IB uv.py
python3 -IB funding.py
python3 -IB paths.py
python3 -IB audit.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -IB radial.py
python3 -IB backward.py
~~~

[Audit](audit.py) checks the comparison signs, all gate and grid combinations, the trace distance bound and the clock margins. [Backward propagation](backward.py) rebuilds 18 detector evolutions with free energy cutoffs 24, 32 and 40 and compares 3,984 radial amplitudes. Its independent DOP853 runs at 24 agree in vector norm to within $5\times10^{-13}$ in the recorded run. A value of −1 in dopdiff denotes an omitted comparison. The [radial test](radial.py) independently reconstructs first and second vertex matrices on 102, 204 and 358 inputs. No test asserts convergence in angular level.

## Reconstruct the initial states

For the slower launch reproduction use a fresh directory and CPU JAX and jaxlib 0.7.2 in addition to NumPy and SciPy. Matplotlib 3.10.8 is needed only to rebuild the illustrated report. The JAX step can be run separately for three, adapt, large and full by adding the grid name after the cache path. The script uses the previous [pump integration](../HDBLAST_PROBE_20261229/emit.py) and [switch](../HDBLAST_PROBE_20261229/switch.py).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false --xla_force_host_platform_device_count=1'
python3 -B launch.py cache
python3 -IB kick_source.py cache
python3 -IB receive.py cache
python3 -IB brief.py
~~~

The launch produces 12 arrays. [Quadrature moments](kick_source.py) reconstruct 6,312 Fourier entries, including the two-vertex moments for work. [Detector projection](receive.py) compares the free radial probabilities with the [earlier table](../HDBLAST_BLOCKS_20261229/weights.csv), computes energy moments and builds 3,672 complex frequency entries for delay dependence. Its overlap recurrence is checked against generalized Laguerre quadrature. The launch states regenerated here agreed with the preceding saved arrays on this machine. This tests consistency between implementations using the same launch model. It gives no statistical uncertainty for the model.

Checks read the committed tables. To regenerate them on a working copy, pass --write in dependency order to backward.py, kick_source.py with its cache, receive.py with its cache, speed.py, kick.py, uv.py, funding.py and paths.py. Rebuild the report after these steps. Changing files invalidates the original manifest.

## Literature and alternatives

* [Das, Galante and Myers](https://arxiv.org/abs/1505.05224) compare smooth and instantaneous mass quenches in a free scalar theory. Their distinction motivates testing both switches. The local quartic spectrum and the work estimates here use a different perturbation.
* [An interacting field quench](https://arxiv.org/abs/2110.01636) and [real-time scattering via Hamiltonian truncation](https://arxiv.org/abs/2505.03878) use energy-basis truncations in one spatial dimension. Here the free-energy projection is on a three-sphere and the omitted part of the detector evolution is estimated directly.
* [Williamson](https://doi.org/10.2307/2371062) and [Weedbrook et al.](https://arxiv.org/abs/1110.3234) supply the normal form and quantum Gaussian framework used in the [global test](speed.md).
* [Nonthermal fixed points for massless fields](https://arxiv.org/abs/2609.26491) study distinct energy and particle transport at large field multiplicity. A scaling distribution could be a competing explanation for apparent relaxation. Three levels cannot establish such scaling.
* [Particle production and Higgs reheating](https://arxiv.org/abs/2512.21658) considers a time-dependent curvature source. This gives an alternative route to producing quanta. [Thermalization after runaway phase transitions](https://arxiv.org/abs/2612.02563) follows splittings and expansion after bubble collisions. Neither model supplies a measured source or a scattering rate for this shell.

The recent entries are preprints. Their role here is to motivate controls and identify missing physics. All numerical inputs are from the HDblast models.
