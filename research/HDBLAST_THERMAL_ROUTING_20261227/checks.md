# Reproduction, numerical comparisons and literature

[Study](README.md) · [Derivation](beam.md) · [Report](routing.pdf)

## Checks with Python 3.12

From this study directory, enable assertions. The first group uses the standard library. It checks rational inequalities and runs a discrete complex-field simulation. These checks support the derivations without formally verifying them.

    sha256sum -c SHA256SUMS
    python3 -IB coherence/check.py
    python3 -IB cascade/check.py
    python3 -IB budget.py
    python3 -IB coherence/uncut.py
    python3 -IB reverse.py
    python3 -IB stress.py
    python3 -IB entropy/check.py

Earlier studies supply the [initial pressure interval](../HDBLAST_RETURN_PATHS_20261227/selective/check.py), [pressure derivative](../HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.md) and [reference angular moment](../HDBLAST_THERMAL_RESONANCE_20261227/force.md). The current scripts check thermal sums, response functions, the finite and infinite degree estimates, the reversal contradiction, [pressure sensitivity](stress.md) and the entropy and work inequalities.

Use NumPy and SciPy for the numerical comparisons. The report generator also uses Matplotlib.

    OPENBLAS_NUM_THREADS=1 python3 -IB coherence/sample.py
    OPENBLAS_NUM_THREADS=1 python3 -IB witness.py --discrete
    python3 -IB brief/build.py

## What was checked independently

1. [Open scattering amplitudes](coherence/sample.py) sum the thermal input at two directions and five temperatures with upper scaled frequency 36 and 48. At $q=10^{-8}$ the fast minus slow efficiency is about $-0.0001042$ at 680000 and $+0.0002098$ at 1350000. This sign change tests the original pair over a wider range of temperatures. It does not imply a sign change during the full-power interval.
2. [Direct midpoint evolution](cascade/check.py) starts both orderings from zero with the same random sequence. It checks passive balance and equality of the final arm signals without assuming the stationary field sum. The drive tests a linear identity. Its spectrum is arbitrary.
3. [Frequency integration](witness.py) differentiates the actual polynomial matrix in both orientations and compares the resulting delays to the pole sum. It integrates using $y=(q/Q)^{1/3}$ and $x=\sqrt{n^2-1}/(My)$. A root solve matches angular deficit inside a second solve for stored energy. Gauss rules of orders 12 and 24 per piece approximate the degree sum by integration from 1.5 through $N+0.5$. The all-degree illustration extends the integration to $2\times10^8$. Only the proof keeps the entire infinite sum.
4. With **--discrete**, the two capped fits at 0.10001 are reevaluated by summing every index $n=2,\ldots,1300000$ at the fitted settings with order-12 angular quadrature. The largest absolute change among the printed quantities was below $3\times10^{-15}$ on the test machine. This comparison shares the transfer formulas and checks degree integration at one age. The executable tolerances allow platform variation. The final digits carry no physical significance.

| Age | Design | $Q/f$ | $\beta$ | $10^6 B/J$ | % past old edge | % past $2f$ |
|---:|---|---:|---:|---:|---:|---:|
| 0.10001 | Capped two-port | 1.18254 | 0.81690 | 8.91 | 7.380 | 0.343 |
| 0.10001 | Capped crossed | 1.18252 | 0.82967 | 82.30 | 7.380 | 0.343 |
| 0.10001 | All-degree two-port | 1.18144 | 0.81706 | 118.55 | 7.379 | 0.347 |
| 0.30 | Capped two-port | 1.18363 | 0.81736 | 8.58 | 7.383 | 0.341 |
| 0.30 | Capped crossed | 1.18360 | 0.82948 | 75.32 | 7.382 | 0.341 |
| 0.30 | All-degree two-port | 1.18122 | 0.81738 | 88.80 | 7.374 | 0.347 |
| 0.52 | Capped two-port | 1.18541 | 0.81809 | 8.85 | 7.393 | 0.338 |
| 0.52 | Capped crossed | 1.18536 | 0.82956 | 73.48 | 7.392 | 0.338 |
| 0.52 | All-degree two-port | 1.18108 | 0.81782 | 65.95 | 7.371 | 0.346 |

At the **same input and settings** as the all-degree forward fit, reversing the ports gives about 3277, 2426 and 1765 in the inventory column at the three ages. These are diagnostic demands before updating the material temperature. The [reversal proof](reverse.py) separately excludes self-consistent retuning within the stated family. Zero in the script's reversed column for crossed feedback marks an inapplicable calculation.

## Primary sources and their role

* [Xu, Mandal and Raman](https://arxiv.org/abs/2004.06240) report broadband control of thermal emission. [Herz, Messina and Ben-Abdallah](https://arxiv.org/abs/2502.16900) investigate directional emission using nonuniform temperatures. These offer other ways to obtain directionality in optical systems.
* [Christiansen, Cui and Raman](https://arxiv.org/abs/2610.33935) explore magneto-optic steering of thermal emission in an October 2026 preprint. Their nonreciprocal mechanism differs from reversing a reciprocal device. The latter preserves transmission.
* [Durand and colleagues](https://arxiv.org/abs/1906.09775) study a scattering operator for dwell time and [Patel and Michielssen](https://arxiv.org/abs/2003.06985) relate scattering delays to field energies in electromagnetics. Here an explicit lossless state energy and fixed reference planes justify the column derivative. This avoids treating the delay of one outgoing amplitude as the total stored energy.
* [Pilozzi, Danieli and Conti](https://arxiv.org/abs/2612.33589) analyze a delayed beam splitter with coherent memory. That problem motivates keeping the correlations of multiple passages of the same wave.
* [Buddhiraju, Santhanam and Fan](https://arxiv.org/abs/1710.02617) study work limits for outgoing thermal radiation. [Gupta](https://arxiv.org/abs/2612.17417), revised in December 2026, analyzes selective absorption under linear allocation. Here the work allowance comes from the joint state of the local returns after a passive split.
* The [black-hole surface study](https://github.com/maldonado-research/black-holes-hrf/tree/main/research/causal) motivates asking what phase information an outgoing signal loses. The present comparison uses a different system and imports no detector fits or physical parameters.

These sources guide the questions. The numerical values are consequences of the HDblast assumptions. No measurement or priority claim is inferred from these comparisons.
