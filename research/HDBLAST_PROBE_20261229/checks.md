# Reproduction, numerical sensitivity and related work

[Overview](README.md) · [Quantum and gravitational equations](../HDBLAST_PAIR_20261229/model.md) · [Launch](emit.py) · [Propagation](tower.py) · [Release](switch.py)

## Run the checks

Work here with assertions enabled. The first six scripts use only the standard library. The last two commands use NumPy and SciPy. Tested with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0.

~~~sh
sha256sum -c SHA256SUMS
python3 -IB audit.py
python3 -IB clock.py
python3 -IB reversal.py
python3 -IB detector.py
python3 -IB witness.py
python3 -IB scattering.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -IB detector.py --extended
python3 -IB alternate.py
~~~

For a fresh coupled evolution, retain the surrounding research tree including [the quantum source](../HDBLAST_PAIR_20261229/state.py), [wall](../HDBLAST_PAIR_20261229/wall.py) and their sibling dependencies. Use JAX and jaxlib 0.7.2 on CPU with the packages above. The report uses Matplotlib 3.10.8. The script accepts selected run names. With no run names it recomputes all 26 launches, both preparations at every listed duration, and the selected exchange calculations. This is the expensive computation, separate from the file checks and independent propagation.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false --xla_force_host_platform_device_count=1'
python3 -B reproduce.py B10b0_three B10b1_three B10b0_adapt B10b1_adapt
python3 -B reproduce.py
python3 -IB brief.py
~~~

The default solver compares against the saved tables with absolute tolerance $10^{-7}$ and relative tolerance $10^{-5}$ for portability. For reconstruction work on a copy. Append **--write** to the full [reproduce.py](reproduce.py) run, then to clock.py, reversal.py, detector.py, witness.py and alternate.py individually. The Cartesian check during evolution uses the original moments as cross-checks. Keep those files available. Run the read-only checks again and rebuild the report. Last digits in the derived bounds can depend on numerical libraries. The archive checksums describe the supplied bytes.

## What is recorded

* [results.csv](results.csv) and [passes.csv](passes.csv) give the converged summaries and all 119 iterations. At radius 2 start from a joint ground with energy $G$ in $K+h(g)$. Use $h(g)=\frac12\sum_{n,i}(\pi_{ni}^2+\omega_n^2 q_{ni}^2-\omega_n)$, $\omega_n=\sqrt{n^2+g^2Y^2}$ and homogeneous quantum pump $K=(P_Y^2+Y^2-1)/2$. The common surface trace drives $R^2 F(Y-Rb)^2/2$ with $F=[|\Phi|^2/0.0055^2-1]_+^3$. Classical wall and bulk evolution include the added mean pressure, energy and trace force. Iterate until changes in the pump mean, second moment and undriven excitation are below $10^{-8}$ and the conformal arrival time changes by less than $10^{-10}$.
* [pulses.csv](pulses.csv) stores 6,362 samples in conformal time. **H0** omits the drive and subtracts $G$. The two endpoint drives vanish. **H** in results is the final excitation. **chi0** and **chi** are the initial and final expectations of $h$. The audit checks both work laws, the radius-4 junction, density and mass inputs to the clock, and a separate integration using sparse midpoints. The largest absolute midpoint errors in trace work, radius work and signed proper trace work were 0.000242, 0.000332 and 0.000059 or less. The maximum recorded launch norm error was below $2.1\times10^{-12}$. The largest absolute residuals for the expansion constraint, bulk mass and total excitation work were below $8.7\times10^{-7}$, $1.20\times10^{-4}$ and $1.17\times10^{-5}$. [schmidt.csv](schmidt.csv) holds the nonnegative reduced eigenvalues computed before release.
* [release.csv](release.csv) covers 65 paired trials. For each, **ground** and **pulse** refer to the state just before switching. A suffix of 150 means duration $T=0.15$ after radius 4. Set $g(t)=g_0\cos^2(\pi t/(2T))$ until zero. Use a symmetric fourth-order splitting and integrate explicit switch work at the potential kicks. Use 500 steps per conformal unit, doubled on **time**. At $T=0$ evaluate the sudden change with the state held fixed. **W** equals **raw** plus $G$ to account for the endpoint ground convention. The largest absolute defect in $K_{\rm final}+E_{\rm free}-H-W$ was below $2.45\times10^{-5}$ across all 130 rows. [alternate.py](alternate.py) independently propagates the baseline states using conditional matrices and a different splitting. It shares the supplied shell histories. See [its checks](alternate.md).
* [moments.csv](moments.csv) reports the three second moments of a representative oscillator at each level. The projected quadratic operators include the full Fock-space matrix elements. The test reconstructs total free energy and checks the uncertainty inequality. The detector uses the free canonical evolution after release. [correlations.csv](correlations.csv) records additional joint moments for the [scattering test](scattering.md), independently evaluated in radial and Cartesian coordinates for four grids. Its 16 rows include the repeated matched control.
* [sectors.csv](sectors.csv) stores 108 projections on a family of invariant subspaces, omitting duplicate controls. [finite.py](finite.py) uses two oscillator overlap calculations and tests the analytic propagator against matrix exponentials. [scattering.py](scattering.py) checks the resulting [finite-area lower bounds](finite.md) without external libraries.

## Distinguishing the physical cutoff from the numerical basis

Harmonic levels $n=1,\ldots,M$ have $n^2$ real oscillators. Before exchange, separate rotation symmetry allows one radial pair index $j_n=0,\ldots,m_n-1$ per level. Retaining just this singlet sector keeps correlations with the pump and between levels. The pump has $N$ interior sine-grid points in $(-L_Y,L_Y)$. The original reference frequencies are $f_n=\sqrt{n^2+0.21g^2}$. The adapted choice $f_n=\sqrt{n\sqrt{n^2+9g^2}}$ is the geometric mean of the free frequency and the frequency at $|Y|=3$. Only the representation changes at infinite pair depth. At finite depth changing $f_n$ changes the projected operator.

| Grids | $N,L_Y$ | Radial sizes | Launch steps | Basis |
|---|---|---|---:|---|
| one, five | 191, 7 | (32), (20,12) | 384 | original |
| thin, three, thick, deep, long | 95, 5.25 | (12,9,m), m = 6,9,12,18,24 | 192 | original |
| refine | 127, 6 | (16,12,10) | 256 | original |
| mesh, time | 95, 5.25 | (12,9,9) | 192, 384 | original |
| adapt | 95, 5.25 | (12,9,9) | 192 | adapted |
| large, full | 127, 6 | (16,12,12), (18,14,16) | 256 | adapted |

All use 320 bulk cells except **mesh** with 640. At $g=10$ the centered launch excitation at third-level sizes 6, 9, 12, 18, 24 is 0.22874, 0.29265, 0.31913, 0.32727, 0.32752. The apparent plateau misses the adapted full result 0.34245. The corresponding **adapt**, **large**, **full** sequence is 0.34142, 0.34238, 0.34245. At offset one it is 3.52807, 3.53009, 3.53025. Doubling just the bulk cells or the launch steps on the offset **three** grid changes the excitation by less than 0.000010. These comparisons do not bound errors in higher moments. In particular the near cancellation in [scattering](scattering.md) is substantially more sensitive. At $g=0$ the pump is excited while the field remains empty. The $g=3$ case provides an intermediate control.

Increasing $M$ changes the interacting ground, the subtracted potential and the effective theory. A continuum stress tensor and a calculation of the omitted interacting modes remain open. No continuum extrapolation, detector efficiency or plasma temperature follows from the trend.

## Related primary literature

* [Hsiang and Hu](https://arxiv.org/abs/2107.04862) study memory in a detector coupled to a squeezed field in an expanding universe. [Conroy and Taylor](https://arxiv.org/abs/2404.05592) use detector response to study bouncing cosmologies. Other histories can also produce time-dependent signals.
* [Fewster, Juárez-Aubry and Louko](https://arxiv.org/abs/1511.00701) examine the time required to test thermal detailed balance. Our short-window tests compare specified covariance models. They cannot establish the full equilibrium condition.
* [Di Stefano and collaborators](https://arxiv.org/abs/1711.10698) treat detection in strongly coupled light and matter. The separation of bare occupations, release work and actual detector response is also important here.
* [Surace, Bseiso and Preskill](https://arxiv.org/abs/2607.26142) address state preparation and readout in quantum scattering simulations. [Anarboev and collaborators](https://arxiv.org/abs/2610.15411) analyze finite-time detector response outside a compact star with a surface boundary condition. Both are methodological comparisons. Neither supplies a shell action or an observation supporting HDblast.
* [Bizoń and collaborators](https://arxiv.org/abs/1608.07227) and [Craps, Evnin and Luyten](https://arxiv.org/abs/1707.08501) study weakly nonlinear dynamics and special resonant sectors on spheres. [Evnin and Piensuk](https://arxiv.org/abs/1808.09173) explore the quantum block structure of resonant systems. These precedents motivate testing exact returns. Weak-field time averaging over many cycles cannot be presumed valid in the short shell interval.
