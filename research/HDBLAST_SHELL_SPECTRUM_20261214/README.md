# Does the bounce last long enough?

Ricardo Maldonado · HDblast · 14 December 2026

[Two-page brief](brief.pdf) · [Interactive spectrum](https://maldonado-research.github.io/HDblast/shell-spectrum/) · [Zenodo archive](https://doi.org/10.5281/zenodo.25199545) · [Reproduction workflow](../../.github/workflows/shell-spectrum.yml)

**The two bounces in this test end in recollapse.** In the more favorable case the radius grows by less than 0.213%. Identifying the whole shell with our Universe and requiring an ordinary 10 MeV radiation epoch with conserved comoving entropy afterward would require growth by at least a factor of five billion at our illustrative curvature. The first expansion fails this test. Following the unchanged equations longer cannot rescue these eight histories.

**A change to the model can pass the size test.** Keeping the same pulse and reflecting channel but making the scalar potential shallower gives about 42.5 e-folds of growth. An additional transfer of scalar energy to a radiation fluid gives about 44.2 e-folds followed by radiation domination. The simplest cold vacuum estimate of primordial fluctuations falls many orders of magnitude short. [Read the modified dynamics and the comparison with the observed amplitude](dynamic.md).

This is a conditional result about a reduced model of a higher-dimensional pulse acting on a closed three-dimensional shell. It leaves open other sources, different geometries and changes to the dynamics. No observation of the origin of the Big Bang or of extra dimensions follows.

## 1. Follow the shell past the first turn

We continue the two archived contact histories at reflection amplitudes $R=-0.300,-0.125,+0.125,+0.300$ with mass parameter $m=.08$. A minimum of the radius requires $H$ to pass from negative to positive. A maximum reverses that crossing. We enclose both events, the peak expansion speed and the integral of the positive Hubble rate. An independent numerical integration provides point estimates.

| Input | Reflection | First minimum | Next maximum | Upper bound on radius gain |
|---|---:|---:|---:|---:|
| 0-16384 | −0.300 | 6.83463–6.96204 | 8.79903–9.04838 | 0.0286% |
| 1-16384 | −0.300 | 6.23985–6.29418 | 10.57060–10.80740 | 0.213% |
| Both | Other three values | None | None | 0% |

Times are model proper time since contact. The intervals concern the specified numerical inputs. They are not statistical confidence intervals. By a later checkpoint each shell is contracting with bulk mass $M>a^2$ and no further incident drive. The constraint

$$
 H^2=e(2+e)+\frac{M-a^2}{a^4}
$$

keeps $H$ away from zero as long as energy stays nonnegative, $M$ cannot decrease and the same regular equations apply. [Read the enclosure and continuation argument](afterturn.md).

## 2. Quantify the missing expansion

On the first expanding branch let $y=(a/a_b)^2$, with $a_b$ the radius at the minimum and $\mu=M_b/a_b^2$. The shell equations with nonnegative outgoing power, nonnegative mass and $e+p\ge0$ after incident cutoff give

$$
 1+(aH)^2 \le (1-\mu)y+\mu/y \le y .
$$

For a specified bath on that branch, its thermal density and the radius inferred from entropy give a lower bound on the left side. The unknown bulk length drops out of the weakest growth requirement. At $H_0=70$ km/s/Mpc and $|\Omega_{K0}|=.01$ this gives at least **22.33 e-folds** by 10 MeV. The larger of the two simulated expansions has fewer than **0.00212 e-folds**. Smaller curvature magnitudes make the discrepancy larger. [Derivation, benchmarks and observational context](cosmology.md).

**A test for a proposed remedy.** Constant vacuum energy without losses saturates the mass-dependent inequality. In a deliberately modified example, replacing the shell stress at the minimum, choosing a 1 μm bulk length and tuning the conversion time yields a 4.76 TeV bath after 36.095 e-folds. The calculation assumes this conversion. A candidate mechanism must generate and sustain the stress from the incident energy, then release it into radiation while respecting the junction conditions. It must also reproduce a viable later expansion and perturbations.

The [scalar calculation](dynamic.md) tests a dynamical alternative to this idealized switch. It keeps the return signal and adds a radiation component that takes energy from the moving scalar. The calculation still requires a microscopic explanation of the added coupling, a test of thermalization and a perturbation model.

## 3. Test the wave prediction separately

The [previous detector study](https://doi.org/10.5281/zenodo.25180533) asked what a localized detector records. Here we sum tensor power on the entire sphere. This distinction also matters in [angular wave propagation near black holes](https://github.com/maldonado-research/black-holes-hrf/blob/main/research/causal/ANGULAR.md). The systems have different dynamics.

* **Spatial scale.** Two solvers cover every index from 3 through 3,072. For the first launch at clock .096 they agree on the indices containing 99% of the computed power, 1,716 for the gradual source and 1,227 for the sharper one. This is a statistic of the computed band. [Numerics and convergence](modes.md) · [Bounds on omitted modes](tails.md).
* **Conditional frequency.** If a replacement expansion preserves the spatial labels, index 1,716 corresponds to about $6.20\times10^{-17}$ Hz at the same curvature benchmark. One nanohertz requires an index above 27 billion. The historical 3.74 nHz comparison scale would require an index above 103 billion. Neither scale is a fitted signal. The [energy estimate](cosmology.md) further assumes free four-dimensional propagation after matching, a bound on contraction and a specified source normalization. A new expansion phase can change the transfer or generate additional waves.
* **Population test.** For one launch time and two independent readout times the sum and difference of opposite-curl covariances obey $-\det D/\det S=\xi^2$, where $\xi$ measures a weighted source imbalance. The transfer cancels under the assumptions in [the derivation](ensemble.md). A four-time version resolves two idealized populations in clean synthetic data. A small additional background can spoil the inference. These spatial covariances have yet to be connected to measurable sky correlations.

## Reproduce all 16 tables

Use the full repository or extract the accompanying Zenodo study ZIP, retaining the sibling research directories. From this directory run the following with assertions enabled. The Linux workflow uses Python 3.12, NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0 and g++ with C++17 support.

    sha256sum -c SHA256SUMS
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B replay.py

[The driver](replay.py) rebuilds the interval solver and compares regenerated values with the stored rows. It requires exact agreement on tabulated interval endpoints and uses explicit floating-point tolerances elsewhere. [The PDF generator](brief.py) additionally requires ReportLab and DejaVu fonts. The PDF and website are presentation materials.

| Calculation | Tables |
|---|---|
| Shell trajectories | [turns](turns.csv) |
| Thermal inventory and example with sustained vacuum energy | [thermal](thermal.csv), [plateau](plateau.csv) |
| Shallower potential, radiation fluid and scalar power estimate | [growth](growth.csv), [heating](heating.csv), [pivot](pivot.csv) |
| Angular scale and transfer | [scales](scales.csv), [thresholds](thresholds.csv), [tails](tails.csv), [transfer](transfer.csv) |
| Tensor modes and solver comparison | [powers](powers.csv), [window](window.csv), [comparison](comparison.csv) |
| Source populations | [identities](identities.csv), [support](support.csv), [mixture](mixture.csv) |

AI-assisted theoretical research. No external peer review or claim of priority. [License](LICENSE) covers text and data under CC BY 4.0 and software under MIT.
