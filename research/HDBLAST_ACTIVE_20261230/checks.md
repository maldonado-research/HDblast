# Checking the four-level launch and readout

[Study](README.md) · [Launch](launch.md) · [Timing](timing.md) · [Coherence](high.md) · [Entanglement](pairs.md) · [Clock](budget.md)

Run in this directory with the sibling research folders present. Keep assertions enabled. Python 3.12.14 on x86-64 Linux was used. The first eight checks use the standard library.

~~~sh
sha256sum -c SHA256SUMS
python3 -IB check.py
python3 -IB odd.py
python3 -IB work.py
python3 -IB high.py
python3 -IB budget.py
python3 -IB score.py
python3 -IB distance.py
python3 -IB two_readings.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -IB odd_source.py
python3 -IB work_source.py
python3 -IB verify.py
python3 -IB validate_distance.py
~~~

* [Ledger](check.py) checks 12 coupled launches, 18 releases and the numerical conclusions. It calls the [rational verifier](jitter.py) for every [two-qubit matrix](pairs.csv).
* [Odd](odd.py) reconstructs signed frequencies from [5,148 complex Gram entries](odd_gram.csv) and compares with time quadrature. [Work](work.py) uses [648 entries](work_modes.csv) and checks the [separate contributions](work.csv). These recover earlier empty-fourth-level results. [High](high.py) checks the leading coherence term at two delays and two durations using the 15 phase settings.
* [Budget](budget.py) checks 24 wall and preparation combinations including both control assignments. [Score](score.py) rebuilds the scores, crossings and matched control estimates.
* [Three versus two](readout.md) checks a continuous separation by rational subdivision and verifies ambiguity examples. The extra optimizer checks the four-coordinate distances independently.
* The extra tests use NumPy 2.3.5 and SciPy 1.17.0. They check synthetic states, unconstrained intermediate pair states, independent Laguerre integrals and the numerical search for the critical delay.

## Slower reconstruction

Use CPU JAX and jaxlib 0.7.2 for the launch. Choose a new cache and output directory. Regeneration writes separate tables there. The optional report command uses Matplotlib 3.10.8 and writes active.pdf beside the script. Work in a copy to keep a checked release unchanged.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false --xla_force_host_platform_device_count=1'
mkdir cache generated
python3 -B launch.py cache pilot time mesh middle shift wide
python3 -IB collect.py cache generated
python3 -IB pairs.py cache generated
python3 -IB jitter.py
python3 -IB verify.py cache
cp generated/*.csv .
python3 -IB score.py --write
python3 -IB work.py --write
python3 -IB budget.py --write
python3 -IB check.py
python3 -IB odd.py
python3 -IB high.py cache
python3 -IB brief.py
~~~

[Launch](launch.py) reuses the [wall](../HDBLAST_PAIR_20261229/wall.py), [radial basis](../HDBLAST_PAIR_20261229/state.py), [time evolution](../HDBLAST_PROBE_20261229/tower.py) and [switch](../HDBLAST_PROBE_20261229/switch.py). [Collect](collect.py) reads the 18 raw arrays to generate the compact inputs. [Pairs](pairs.py) writes the projected matrix table. The optional cache argument to [verify](verify.py) tests those arrays against the archived projections and the eighth-order pair moment. Numerical libraries can produce small differences. The compact files allow independent checks of downstream calculations without large state arrays.

| Grid | Bulk cells | Pump sites | Box half-width | Pair basis sizes | Launch steps | Release steps |
|---|---:|---:|---:|---|---:|---:|
| pilot | 320 | 63 | 4.5 | 8, 6, 6, 6 | 120 | 40 |
| time | 320 | 63 | 4.5 | 8, 6, 6, 6 | 240 | 80 |
| mesh | 640 | 63 | 4.5 | 8, 6, 6, 6 | 120 | 40 |
| middle | 320 | 79 | 5 | 10, 7, 8, 8 | 144 | 48 |
| shift | 320 | 79 | 5 | 10, 7, 8, 8 | 144 | 48 |
| wide | 320 | 95 | 5.25 | 12, 9, 9, 10 | 192 | 64 |

Reference frequencies are $f_n=\sqrt{n\sqrt{n^2+9g_0^2}}$ except on shift, which replaces 9 by 2.25. The largest launch uses 923,400 complex amplitudes. A small eigenproblem residual alone cannot certify the index of the ground state. The largest fixed point change on the final pass is below $10^{-8}$. All release work defects are below $7\times10^{-5}$. Doubling time steps or bulk cells separately changes the pilot field energies by less than 0.001. The fourth radial tail reaches about 0.026 on pilot and falls below 0.0007 on wide. Tail weight alone is no bound on high moments.

**Basis error remains material.** With the same dimensions, middle and shift give control field energies 20.55 and 15.65 and different signs for one work slope. On wide the control energy is 20.31. Results that change under that variation cannot yet support precise predictions. The tight matrix brackets apply after the numerical launch has supplied the state.

## Research context

* [Domain wall collisions in five dimensions](https://arxiv.org/abs/hep-th/0406235) and [gravitating AdS wall collisions](https://arxiv.org/abs/hep-th/0603076) provide distinct collision models. [Particle production with subluminal bubble walls](https://arxiv.org/abs/2610.30106) motivates preserving actual wall motion. None supplies the release assumed here.
* [Quantum Boltzmann equations for preheating](https://arxiv.org/abs/1807.11726) distinguish pair correlations and collisions. [A cold-atom analogue experiment](https://arxiv.org/abs/2506.22024) reports entanglement after parametric excitation, and [a superconducting-circuit proposal](https://arxiv.org/abs/2612.04815) suggests controlled cosmological analogues. The physical oscillators and state preparations differ from this shell. [Multiple-quantum phase sensing](https://arxiv.org/abs/2612.36472) is relevant to phase control. These sources do not demonstrate the assumed rotations on our system.
* The two-qubit separability criterion is established by [Peres](https://arxiv.org/abs/quant-ph/9604005) and [Horodecki, Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9605038). The support-width certificates here apply that criterion to these specific matrices.
* The related [tidal response study](https://doi.org/10.5281/zenodo.25701682) motivates checking alternatives that mimic an observed response. Its cloud physics is separate. We import no fitted parameters. The timing benchmark comes from [the prior HDblast edition](https://doi.org/10.5281/zenodo.25743776).
