# Can a single burst heat enough visible matter?

Ricardo Maldonado · HDblast · 15 December 2026

[Two-page brief](brief.pdf) · [Interactive chart](https://maldonado-research.github.io/HDblast/crossing/) · [Zenodo edition](https://doi.org/10.5281/zenodo.25219223) · [Previous analysis](../HDBLAST_BRANCHING_20261215/README.md)

**The first turn is too early.** In HDblast a proposed higher-dimensional pulse sets a field in motion. In one four-dimensional model the field loses energy to a hidden fluid during accelerated expansion. Can it then heat visible matter when it first passes through its minimum? In the 40 histories with the strongest earlier drag, even converting everything outside the hidden fluid into light at the first turning point would leave more than **0.471 extra neutrino units**. The illustrative target is 0.10. This result follows from conservation and a bound on the expansion, independent of how efficient the burst is.

**The same interaction that produces particles can also change the force moving the field.** For up to 160 Dirac species we allowed unequal couplings and refitted two coefficients of the potential. If the static one-loop force correction must stay within 1% over the upper half of the descent, a single Gaussian burst can leave **less than 12.63 parts per million** of the nonhidden energy in particles and visible light combined at that turn. The [proof](cap.md) allows arbitrary decay times within the model. The 1% tolerance is a consistency test we chose.

These are two different obstacles. The first concerns how much expansion can occur. The second concerns how much energy one particular particle mechanism can transfer. Neither establishes the higher-dimensional origin of the hot Big Bang. There is no fit to cosmological data here.

## How the tests fit together

1. **Follow the field to zero.** The [previous study](../HDBLAST_BRANCHING_20261215/yukawa.md) tested a local decay prescription on prescribed trajectories. A rapidly changing mass can also create particles nonperturbatively. We restart at the same [45 ends of acceleration](../HDBLAST_DISCHARGE_20261215/delayed.md), switch off interaction with hidden radiation and let the field roll freely with cosmological damping until its first zero. The hidden charge and comoving radiation energy stay fixed.
2. **Check the initial burst.** The [Dirac equation](mode.md) gives a number integral within 5.12 parts per million of a Gaussian reference in six expanding free probes at the longest sampled interval. The particles would then cost about 40% of the freely evolved scalar energy. We therefore debit the field for their creation and include the force they exert as they gain mass in the [kinetic model](kinetic.md).
3. **Check the large-coupling examples.** At a fixed vacuum width ratio of 0.01 the [chart](https://maldonado-research.github.io/HDblast/crossing/) can show substantial heating. At 160 species and rest width divided by instantaneous mass 0.0001, the visible share is 34.04–34.40% in the 40 strong-drag histories. This choice narrowly passes a [mass comparison](scales.md) at exit and fails the [vacuum force test](radiative.md) by a large margin. The single-species example with 77.6% visible exceeds the trial mass scale as well.
4. **Reduce the coupling.** Requiring a 1% static fit all the way to zero lowers the [conditional upper bound](cap.md) to 6.34 parts per million. Across 320 weak-coupling checks just below that limit on the coupling, the largest visible share was 2.373 parts per million rounded up. Static vacuum calculations near a zero have limitations. All trajectories retain the exact quadratic force apart from the produced gas and expansion.
5. **Test dilution.** The [first-turn proof](bound.md) uses the sign of the force from a restoring interaction. The 960 strong-drag turns at the original coupling give 0.5054–0.6394 extra neutrino units under hypothetical complete conversion. Two weaker-drag histories can fall below 0.10 under that prescription. The earlier calculation with [delayed decay](../HDBLAST_DISCHARGE_20261215/delayed.md) allowed much more expansion.

## What happens if production repeats?

Early light redshifts as rapidly as the hidden radiation. The energy that remains in an oscillating field can dilute hidden radiation later. A [time inequality](later.md) quantifies how much must remain available and for how long.

For the formal one-species case with 77.6% visible, the required time after the turn is at least 682.53–823.71 in inverse scalar mass units depending on the history. This corresponds to roughly 109–131 periods of a free undamped oscillator. It is a lower bound on elapsed time, independent of the actual number of cycles. If **every** later simple crossing commits at least 0.5160% of incoming kinetic energy to new freely redshifting momentum, the [repeated-crossing argument](bound.md) gives too little remaining energy to meet the target at any later time.

At the [second crossing](return.md), even adverse phases leave a guaranteed net transfer above 0.4991% in the Gaussian map. This clears the largest case-specific threshold of 0.4928% for a hypothetical uniform loss. One return cannot establish such a loss at every crossing. Pre-existing particles and coherent phases matter. A useful next calculation is a sequence of crossings that tracks occupations and phase information with an explicit decay channel and a potential stable under its quantum corrections.

## Prior work and scope

* [Felder, Kofman and Linde](https://arxiv.org/abs/hep-ph/9812289) explain instant preheating. [Greene and Kofman](https://arxiv.org/abs/hep-ph/0003018) develop the fermion crossing map. [Kofman et al.](https://arxiv.org/abs/hep-th/0403001) analyze forces from production near points where particles become light. These mechanisms predate this study.
* The [earlier HDblast shell calculation](https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_CHECKPOINT_20260927/preheating) motivates checking both particle masses and backreaction. It used a different background and scalar intermediates. We have not solved the coupled higher-dimensional junctions here.
* [Logan, Stolarski and Yasin](https://arxiv.org/abs/2604.07326) find distinct resonance and occupation regimes for a quartic background. [Chávez et al.](https://arxiv.org/abs/2612.12005) study Pauli suppression and a loop-induced bosonic channel with right-handed neutrinos in another quartic model. Those results motivate following phases and additional channels. Their numerical rates do not carry over to this quadratic problem.
* [Ellis et al.](https://arxiv.org/abs/2510.15137) examine vacuum corrections for Starobinsky inflation. Here we use a static flat-space fermion logarithm as a diagnostic with a different target potential. A symmetry, a new particle sector or a time-dependent interaction could change the outcome.

## Reproduction

Keep the repository structure. Run the following commands here with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0.

~~~sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B replay.py
~~~

[replay.py](replay.py) compares 2,986 rows in 11 tables and checks all 1,080 chart inputs. These rows include repeated backgrounds, derived quantities and numerical checks. Add `--write` to regenerate the tables. The [workflow](../../.github/workflows/crossing.yml) lists the dependencies, earlier input files and checksums of numerical wheels. The optional [brief builder](brief.py) uses ReportLab and DejaVu fonts.

| Table | Rows | Purpose |
|---|---:|---|
| [Crossings](crossings.csv) | 45 | Free descent |
| [Modes](mode.csv) | 52 | Spinor propagation and controls |
| [Turns](turns.csv) | 720 | 1 and 30 species |
| [Additional turns](species.csv) | 360 | 160 species |
| [Matching](matching.csv) | 144 | Delayed particle insertion |
| [Bounds](bound.csv) | 45 | Time and dilution |
| [Later evolution](later.csv) | 1,080 | Required time, expansion and mass checks |
| [Returns](return.csv) | 40 | Second passage and interference |
| [Force](radiative.csv) | 45 | Uniform fits |
| [Heating limits](cap.csv) | 135 | Three force intervals |
| [Small couplings](weak.csv) | 320 | Near the full-range force ceiling |

The [independent numerical implementation](independent.py) checks 45 crossings and angular bounds, timing for all 1,080 original turns, 36 turn integrations, 108 delayed starts and two returns. It uses different integration and quadrature methods. This is AI-assisted theoretical work with internal checks and no external peer review. See the [license](LICENSE).
