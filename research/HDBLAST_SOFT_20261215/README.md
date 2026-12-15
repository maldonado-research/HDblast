# Can crowded low-momentum modes heat the universe?

Ricardo Maldonado · HDblast · 15 December 2026 · [Zenodo](https://doi.org/10.5281/zenodo.25226079) · [Two-page brief](brief.pdf) · [Explore the spectrum](https://maldonado-research.github.io/HDblast/soft/) · [Previous study](../HDBLAST_PLASMA_20261215/README.md)

HDblast asks whether a higher-dimensional event could initiate a hot Big Bang. One candidate sequence produces heavy fermions that decay into a lepton and a Higgs particle. The earlier [finite-duration test](../HDBLAST_PLASMA_20261215/duration.md) left open the very lowest momenta. Could particles there become numerous enough to heat the initially empty visible sector?

**Directly they carry very little energy in this calculation.** At any positive observation time in the model examples, sufficiently low momentum states have more than one scalar per state on average. Yet the entire band below the earlier kinematic edge, **even counting the energy of each lepton partner**, carries less than $7.38\times10^{-18}$ of the initial nonhidden energy through the four time limits studied. A large occupation alone cannot tell us when a plasma forms. Its influence on later stimulated reactions remains open.

A separate check uncovers a problem with the energy assigned to pairs across **all** momenta. At the shortest time, every real switching profile in the class below with finite totals gives the pairs **at least 25.3% more mean energy** than the corresponding freely propagating parents would have at readout. An externally timed interaction can do work. A physical heating model must identify who supplies it.

## Two energy comparisons

| Width / mass | Readout $\ln a$ | Soft pairs / initial budget, upper bound | All pairs / corresponding parents, lower bound |
|---:|---:|---:|---:|
| $10^{-10}$ | 0.31486 | $7.38\times10^{-18}$ | 0.999624 |
| $10^{-8}$ | 0.0258997 | $1.63\times10^{-19}$ | 1.001887 |
| $10^{-6}$ | 0.00253203 | $1.42\times10^{-20}$ | 1.024730 |
| $10^{-4}$ | 0.000252628 | $1.40\times10^{-21}$ | 1.253106 |

Bounds are rounded outwards. Energies are comoving. The third column selects pairs by scalar momentum and compares their free energy to the whole initial budget outside the hidden sector. The fourth uses the energy each parent would carry at readout weighted by its transition probability. That denominator can be tiny. The two columns have different assumptions and cannot be subtracted. The four times come from [earlier on-shell calculations](../HDBLAST_PLASMA_20261215/duration.csv). At fixed readout and background the width cancels from the final ratio.

## How the conclusions follow

1. **Count states carefully.** In the [low-momentum calculation](spectrum.md), $k f_H(k)=A+Bk+O(k^2)$ with $A>0$ for three ways of turning on the interaction. The count below $K$ then falls as $K^2$ and the scalar energy as $K^3$. We bound the slope of $k f_H$ to prove a unique unit crossing in momentum for each example. As long as the continuum extends to zero, there is no first positive readout with such a mode. Separate readouts can correspond to different switching experiments.
2. **Include both particles.** The [uniform bounds](bounds.md) cover any common direction-independent amplitude of magnitude at most one, parent filling up to one and the stated range of expansion histories. The soft band ends at $k=(1-\sqrt{1-4\mu^2})/4$ for mass ratio $\mu=0.01$, in comoving field-mass units. In the three faster examples, unit occupation requires a reduced wavelength longer than the Hubble length. This comparison supplies no physical momentum cutoff.
3. **Check the far end of the spectrum.** A [one-dimensional pair spectrum](window.md) shows why an abrupt switch gives divergent bare energy even for one parent. A smooth switch compressed into each parent's remaining conformal lifetime $L$ can cost energy proportional to $1/L$. With births continuing at a nonzero rate to the readout, summing over them gives a logarithmic divergence.
4. **Try a finite prescription.** Give the smooth sine-squared amplitude a factor $\min(1,L/L_*)$. The [integrated energy](moments.md) is finite for positive $L_*$. At the shortest readout the pair-to-parent ratio rises from 1.545 to 2.866 to 7.868 as $L_*$ falls from the oldest age to one hundredth and then one hundred millionth of it. This dependence on an imposed time scale prevents a unique heating prediction.
5. **Vary the whole time profile.** The [energy inequality](cost.md) applies to nonzero real profiles shared by helicities and directions, vanishing at the endpoints with square-integrable derivative. Positive-frequency projection and the interval Poincaré inequality give the last column. At the shortest time a 32-sine trial for the oldest parent attains 1.324 numerically. The analytic bound need not be sharp. At the longest time even a single sine gives 0.999976, so a universal excess at all times would be false.

## Where the model stops

These are first-order spontaneous transition weights for independent, unpolarized parents with leading adiabatic spinors, a massless chiral lepton and a massless conformally coupled scalar. The examples fill all parent states on each shell, prescribe expansion and start with empty daughter states. Even the [number of independent decaying parents](../HDBLAST_PORTAL_20261215/flavor.md) needs a separate physical justification. The calculation omits quantum dressing, stimulated emission, Pauli blocking of the daughters, inverse reactions, scattering and backreaction. Large occupations flag where the approximations may fail.

There is no inference of a condensate, a temperature, creation of energy or a higher-dimensional origin from these weights. An ordinary four-dimensional source with the same preparation gives the same tests. This is AI-assisted theoretical work without external peer review.

**Next physical test.** Give production and observation finite durations set by a physical source and a measurement protocol. Keep their time scales fixed as the readout changes. Track the energy of the source, parents, interaction and products including expansion work. Test the inferred transfer against changes in high-frequency cutoff and state preparation after renormalization. Only a stable transfer should be used as input for mixing and collision calculations.

## Related research

* [Boyanovsky](https://arxiv.org/abs/1810.01301) separates transient dressing from longer decay times. [Boyanovsky and Herring](https://arxiv.org/abs/1904.12343) treat a cosmological Yukawa decay with a scalar parent. [Boyanovsky, Rai and Chen](https://arxiv.org/abs/2110.15488) study infrared dressing in a regime with wavelengths well below the Hubble radius. These distinctions matter for counting bare quanta here.
* [Ishikawa and Oda](https://arxiv.org/abs/1809.04285) separate finite-time boundary contributions in wave-packet decay. [Satz](https://arxiv.org/abs/gr-qc/0611067) and [Louko and Satz](https://arxiv.org/abs/0710.5671) analyze switching in particle detectors. These detectors differ from the decay model. [Lai and Ota](https://arxiv.org/abs/2606.16296) develop unequal-time adiabatic regularization for a gravitational-wave response, a methodological lead for the next test.
* [Yin](https://arxiv.org/abs/2301.08735) discusses stimulated production of very soft bosons. [Dutta, Ghosh and Khan](https://arxiv.org/abs/2610.21817) follow thermalization in a secluded scalar sector and [Mukaida and Tsuji](https://arxiv.org/abs/2609.01480) consider delayed thermalization and gravitational waves. The species, interactions and observables differ. None of these works establishes the HDblast initial condition.

## Reproduction

Use Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0 on Linux. Keep the repository or cumulative archive layout. The [workflow](../../.github/workflows/soft.yml) reads two earlier tables, [late.csv](../HDBLAST_SEQUENCE_20261215/late.csv) and [duration.csv](../HDBLAST_PLASMA_20261215/duration.csv). From this directory run

~~~sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B replay.py
~~~

[Replay](replay.py) checks 1,660 rows in [spectrum](spectrum.csv), [soft](soft.csv), [bounds](bounds.csv), [window](window.csv), [moments](moments.csv) and [cost](cost.csv) and all 1,612 rows embedded in the [offline chart](../../site/soft/index.html). An [independent angular integration](audit.md) checks 72 spectrum points. A Fourier sum checks the time-domain energy integrals. The technical notes specify the conventions and tolerances. Add **--write** to rebuild tables in a working copy. The [PDF generator](brief.py) uses ReportLab and DejaVu fonts separately. See [LICENSE](LICENSE).
