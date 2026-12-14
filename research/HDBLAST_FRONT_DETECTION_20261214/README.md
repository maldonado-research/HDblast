# Can a detector miss an overtake?

Ricardo Maldonado · HDblast · 14 December 2026

[Two-page brief](brief.pdf) · [Interactive detector](https://maldonado-research.github.io/HDblast/front-detection/) · [Zenodo](https://doi.org/10.5281/zenodo.25180533) · [Previous study](../HDBLAST_COMPACT_PULSE_20261214/)

**Yes. In all 144 numerical comparisons the detector missed the predicted reversal.** The earlier study found that in a particular five-dimensional geometry an earlier wavefront can pass one launched farther ahead. The first possible signal at the boundary of a pulse can be extraordinarily small. The location where a detector sees a chosen amplitude depends on the shape of the pulse as it propagates.

Consider the gradual source and a point detector at level $10^{-5}$ in the [interactive example](https://maldonado-research.github.io/HDblast/front-detection/). Positive gaps put the earlier launch ahead. The ray and wave calculations use different scales.

| Earlier position minus later position | First clock | Second clock |
|---|---:|---:|
| Geometric prediction, nanoradians | −1.701 | +3.589 |
| Measured threshold, microradians | −472.788 | −132.969 |

**The opposite mistake is also possible.** In an [exact local control](threshold.md) the true gap stays at −2.14 nanoradians. A small change in relative gain makes the lowest threshold report −1.70 and then +3.60 nanoradians. Three thresholds can agree on the wrong order change. A calibrated response law can correct this example. Knowing only the leading power of a wave is insufficient.

## What was established

1. [Source design](design.md) changes the conditional onset power from 16.5 to 6.5 while retaining a continuously differentiable applied tensor stress and matching the two leading polarizations. The latter exponent is minimal in the specified matched integer family at this regularity. An exact angular norm lets us compare different profiles at equal integrated squared stress.
2. [A finite-width energy estimate](energy.md) bounds the full retarded tensor response, including any tails, under the stated background and regularity assumptions. At unit squared stress the magnitude in the first nanoradian is at most $6.2844\times10^{-102}$ for the gradual source and $9.3870\times10^{-37}$ for the sharper one at all four travel times. These upper limits in model units give no absolute astrophysical strain.
3. [Wave simulations and detector tests](methods.md) use separate first-arrival geometry and field calculations. Four primary backgrounds, two pulse shapes, three meshes, two detector sizes and three thresholds yield 144 paired tests. The numerical grid resolves variation within the pulse. It cannot locate the physical front to nanoradian precision.
4. [A test with displaced profiles](methods.md#4-removing-specific-numerical-errors) uses the geometric gaps as **inputs**. A filter constructed from changes with mesh size correctly labels both templates in 48 of 48 development comparisons and 16 of 16 additional comparisons within one solver. Applied to a second solver it succeeds in just 15 of 48 comparisons, all at the later clock. No tested approach reliably recovers the overtake across methods.

These are model checks with repeated use of the same input histories. None of the counts is an observational success rate. The test uses prescribed, distinguishable weak probes. A spherical background by itself supplies no such linear tensor signal. The hypothesis that a higher-dimensional event initiated the hot Big Bang still needs a physical source of perturbations, a consistent transition to the hot phase and distinctive predictions for cosmological observations.

## Reproduction

Keep the adjacent research directories in place. Use Linux, Python 3.12, NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0 and g++ with C++17 support. From this directory run

~~~sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B replay.py
~~~

The [workflow](../../.github/workflows/front-detection.yml) specifies the exact inputs and numerical packages. The replay builds temporary libraries and checks all eleven tables, including categorical decisions. Use the optional `--write` flag only to replace them. The [brief generator](brief.py) additionally uses ReportLab and DejaVu fonts.

| Files | Contents |
|---|---|
| [design](design.csv) · [calibration](calibration.csv) | Five reference source designs and moving-shell gains for the primary runs |
| [envelope](envelope.csv) · [invisible](invisible.csv) | Pointwise ceilings and guaranteed depth below each level |
| [threshold](threshold.csv) | Analytic local controls in nanoradians |
| [detector](detector.csv) · [snapshots](snapshots.csv) | Threshold crossings and sample magnitudes for the interactive example |
| [shift](shift.csv) | Distances between profiles and ideal noise requirements |
| [filter scores](filter_scores.csv) · [additional tests](additional.csv) · [spectral tests](spectral.csv) | All mesh comparisons, including failures |

## Relation to other work

[Ichiki and Nakamura](https://arxiv.org/abs/hep-th/0310282) study causal boundaries and gravitational waves on a brane. [Benakli's 2026 preprint](https://arxiv.org/abs/2606.09969) analyzes a signal between branes in a different compact geometry. These models illustrate why one must specify both the propagation channel and its excitation. [Ivanovici and Sanchez Sanz](https://arxiv.org/abs/2609.40114) study dispersive estimates with a Neumann boundary in convex domains. Our finite-width estimate uses a local energy argument on a different, time-dependent background.

[Fairhurst](https://arxiv.org/abs/0908.2356) discusses timing accuracy in gravitational-wave networks. [Cutler and Vallisneri](https://arxiv.org/abs/0707.2982) analyze waveform systematics. [Alsing and Wandelt](https://arxiv.org/abs/1903.01473) develop compression insensitive to nuisance parameters. The filter here applies elementary orthogonal projection to simulated numerical errors. [Chernoyarov, Dachian and Kutoyants](https://arxiv.org/abs/2211.10200) discuss model mismatch for cusp estimation in a Poisson setting. Our counterexample uses deterministic aperture averages.

The [related angular-response project](https://github.com/maldonado-research/black-holes-hrf/blob/main/research/causal/ANGULAR.md) and the [reservoir comparison](https://doi.org/10.5281/zenodo.25165992) motivate separating overall signal strength from information about propagation. The immediate priority is a common detector prediction with a controlled error smaller than the decision margin in independently discretized calculations. Then compare alternative propagation laws with independently constrained source placement.

AI-assisted theoretical research with internal checks. No external peer review, observational detection or claim of literature priority.
