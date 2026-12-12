# HDblast Cloud 9 | How much energy do the particles give back after the electric field reverses?

**Ricardo Maldonado · 12 December 2026**

[Illustrated brief](brief.pdf) · [Results](results.md) · [Equations](model.md) · [Proof of return](return_bound.md) · [Sources](context.md) · [Zenodo edition](https://doi.org/10.5281/zenodo.25138060)

**In two simulations, the particles give back as much as 84.66% and 84.91% of the energy they held when the electric field reached zero after its first surge.** They later regain some of it. By the next electric zero the net amounts returned are **77.92% and 78.30%**. Almost all of the net return has gone back to the rolling scalar field that powered the wave.

This matters for the proposed link between a higher-dimensional event and a hot universe. A transfer into charged particles can be largely reversible. The remaining particles still exert far more pressure along the field than across it. Treating the first transfer as a permanent supply of heat would overcount what stays in the particles.

The [previous study](https://doi.org/10.5281/zenodo.25137494) stopped at the first reversal. Here we recover the momenta of those same particles and continue through the negative pulse. The model uses one wave in a locally uniform patch on a contracting shell, a prescribed incident signal, one electron-like species, a local pair creation rule with averaged quantum phases and no collisions. A new wavelength test shows why the single-wave assumption needs scrutiny.

## Which conclusions survive changes to the calculation?

| Question | Finding |
|---|---|
| Could less pair creation prevent the return? | [Continuous inequalities](return_bound.md) require a peak net return above 83.7% for both inputs even allowing any suppression from full production to zero. This is conditional on the specified incoming populations and collisionless equations. |
| Can all the particle energy return? | A [weighted median bound](pressure.md) limits the net return to less than 88.3434% and 88.5040% during contraction while retaining the old populations. A separate [integral calculation](legacy.md) nearly reaches the ceilings when new births are disabled. |
| Does the phase average suffice? | [Two-passage spinors](recross.md) show large interference at single momenta. A conditional averaging bound works in two narrow intervals. The total coherent current remains open. |
| Could collisions or collective fields act sooner? | The [binary collision estimate](transport.md) is small at the first zero under specified screening. The [collective rates](filament.md) and [time-dependent short-wave test](short.md) show why a local rate at one instant cannot establish the outcome. |
| Is one wave enough? | A [second undamped harmonic](spectrum.md) at $n=12$ with a magnetic seed of only one thousandth the original seed density is inconsistent with both prescribed scalar speed envelopes and the available energy, if it couples equally and has no current. This tests a specific extension. The physical seed spectrum and damping are unknown. |

The main proof checks the continuous equations starting at the supplied numerical data. It does not validate the earlier formation of those data or an actual cosmological history. The spectral tests use additional assumptions and separate equations. The study does not establish reheating, a bounce, observational agreement or the origin of the Big Bang. Computations and internal checks were AI-assisted. They have not undergone independent external peer review.

## Reproduce the calculations

From a clean copy of this directory or the study ZIP, use Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0 and g++ with C++17. The [runner](verify.py) checks [file hashes](SHA256SUMS) and unpacks the unchanged [Cloud 8 study](previous/HDBLAST_FIRST_SCREENING_20261212.zip) into base. No external data download is needed. To run all nine groups use

~~~sh
python -I -B verify.py
~~~

Append one or more group names for a subset. Each group can run against the stored comparison files.

| Group | What runs |
|---|---|
| inputs | Recompile the prior solver with additional output, check both old distributions, regenerate the launch speed envelopes and test the extra harmonic |
| bounds | Check the continuous return proof, pressure limits, instantaneous binary rates, collective dispersion relation and short-wave growth |
| control | Independently integrate the no-birth dynamics and compare methods and refinements |
| baseline | Recompute three creation rules for each incoming pulse |
| step | Change the return step and weight cutoff |
| nodes | Change transverse order and incoming launch resolution |
| joint | Halve both the positive and negative pulse steps |
| traces | Reconstruct the histories on both grids spanning the two passages |
| spin | Propagate spinors and check the interference calculations on those histories |

[Design note](scope.md) records the local plan before the continuation runs. The spectral tests, detailed inequality thresholds and phase comparisons are exploratory. The optional [figure script](brief.py) requires Matplotlib. Run verification first because regenerating the PDF can change its binary hash.

## Next decisive test

Give harmonics 3 and 12 a common energy supply. Specify their initial state and which charges respond to each, then evolve the rolling scalar, the wave amplitudes and their currents together. Track signed work, pressure relaxation and changes under a wider spectrum. The second mode could redirect the scalar work before the first electric reversal. That possibility needs resolution before extrapolating a single pulse to a hot universe.

[License](LICENSE) · Documentation and data under CC BY 4.0, code under MIT.
