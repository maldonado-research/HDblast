# How much energy can go to hidden radiation?

Ricardo Maldonado · HDblast · 15 December 2026

[Two-page brief](brief.pdf) · [Interactive experiments](https://maldonado-research.github.io/HDblast/branching/) · [Zenodo edition](https://doi.org/10.5281/zenodo.25218502) · [Previous analysis](../HDBLAST_DISCHARGE_20261215/README.md)

**The hidden fluid can gain charge and still end up faint.** In a model of reheating after the HDblast pulse, we let the interaction with the charged fluid fade while a decay into visible particles turns on. If the transition takes 5% of the field's starting distance to its minimum and 0.10% of subsequent decay energy goes to hidden particles, all 40 strong-drag histories give 0.08814–0.09729 extra neutrino units. Comoving hidden charge increases by 4.62–4.77% during the transition.

**The visible decay remains unexplained.** A simple local model of decay into fermions delivers too little energy when evaluated on the original trajectories. The assumed expansion history and the proposed particle explanation need to work together. We have yet to demonstrate that.

## What the calculation tests

In HDblast a higher-dimensional pulse can set a scalar field in motion on an expanding shell. The subsequent calculations use a four-dimensional approximation. The field loses energy to a charged fluid during sustained acceleration. The [prior calculation](../HDBLAST_DISCHARGE_20261215/delayed.md) stopped that interaction abruptly. Oscillations of the remaining field followed by exclusively visible decay could then dilute the hidden radiation. We examine what happens when some energy returns to that fluid.

The main examples use a quadratic scalar, a late decay rate of 0.01 times its mass in natural units and two relativistic gases. The visible gas thermalizes promptly. We use an illustrative ceiling of 0.10 extra neutrino units. These 40 examples are variations of five expansion histories with earlier drag 0.30. Passing the test establishes neither a probability nor agreement with observations.

| Question | Result in this model |
|---|---|
| [What if a constant fraction of decays goes hidden?](branching.md) | At 0.30% all 40 reach the target. At 0.50% only 16 do. At 1% none do. A persistent fraction leaves a nonzero floor even in the slow-decay limit. |
| [Can energy and charge transfer turn off together?](handoff.md) | Yes for the prescribed smooth change. With no later hidden heating, all 40 reach the target at 7.5% field distance, 38 at 10% and none at 20%. The microscopic cause of the switch is open. |
| [Can a simple Yukawa decay deliver the required heat?](yukawa.md) | On the earlier visible-only trajectories, the tested threshold factor with up to 30 Dirac species retains at most 0.554% of the required transfer using the numerical denominator. A fully analytic estimate gives 2.81%. This does not bound all fermion production. |
| [What if the decay fraction varies in space?](perturbations.md) | With a separate source of fluctuations and fixed total width, the initial redistribution leaves total radiation unchanged. Later visible heating converts part of it to curvature. Purely adiabatic initial conditions with uniform couplings have no such source. |

The thresholds use different denominators. The field distance describes how long the interaction takes to fade. A late hidden share measures where the released energy goes. The Yukawa bound measures how much of an imposed source a particular mechanism could supply.

## Physical interpretation and the next test

The [neutral-parent calculation](https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_NEUTRAL_PARENT_DECAY_20261120) tracks production of oppositely charged particles. The [AntiMatter transport analysis](https://github.com/maldonado-research/AntiMatter/blob/main/research/rounds/2026-10-01_transport_gate/README.md) separates conserved charges from response. We use this distinction here. Heating a fluid with neutral pairs need not increase its net charge. A residual charged interaction can increase both. Neither earlier model supplies the needed visible decay.

Several published mechanisms suggest specific checks.

* [Ahmed, Grzadkowski and Socha](https://arxiv.org/abs/2111.06065) show how a field-dependent Higgs mass can change decay rates. [Ireland and Koren](https://arxiv.org/abs/2211.13212) give an example of reheating asymmetry tied to a thermal phase. [Cosme, Rosa and Sequeira](https://arxiv.org/abs/2610.36161) relate unequal partial widths to kinematic thresholds in a supersymmetric example. None predicts our chosen transition distance.
* [Adshead et al.](https://arxiv.org/abs/1906.02755) study transfer between sectors during asymmetric reheating. Even small scattering after decay could consume the narrow remaining radiation allowance. The [thermal relations](../HDBLAST_THERMAL_BATH_20261215/bath.md) from [Sundrum and Xu](https://arxiv.org/abs/2612.08191v1) require a response-time check during a fast switch.
* [Chávez et al.](https://arxiv.org/abs/2612.12005) examine Pauli blocking and an induced bosonic channel for a quartic potential. Their rates do not carry over to this quadratic field. Their analysis motivates testing additional channels before identifying a vacuum decay rate with a macroscopic friction coefficient.

**Next decisive calculation.** Solve particle mode evolution through the field zeros, including occupation, scattering and the reaction on the field. Subtract the transferred energy from the scalar while evolving both gases, then recompute the expansion and the reference scale. Test the actual hidden energy, charge, entropy and visible temperature together. The fixed-trajectory bound gives a concrete reason to do this before fitting a primordial spectrum. A complete five-dimensional origin, fluctuation spectrum and observational likelihood remain unresolved.

## Reproduce the study

Keep the repository or cumulative archive layout. Run from this directory on Linux with Python 3.12 and g++ supporting C++17. The main replay needs only the Python standard library. The independent check used NumPy 2.3.5 and SciPy 1.17.0.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B replay.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B cartesian.py
~~~

[replay.py](replay.py) builds [evolve.cpp](evolve.cpp) in a temporary directory, checks two step sizes, stress and thermodynamic identities, all six tables and both sets of chart inputs. Add `--write` to regenerate the CSVs. The optional [brief builder](brief.py) uses ReportLab and DejaVu fonts. The [workflow](../../.github/workflows/branching.yml) pins the independent solver dependencies.

[cartesian.py](cartesian.py) reconstructs starting energies from the earlier curvature and length mapping. It solves directly for the field, velocity and expansion with DOP853. In the charged test it evolves the comoving charge and inverts the equation of state. It checks 45 fixed-rate histories, 12 matched-force tests and eight charged transitions. Relative differences in the charged excess are below $1.4\times10^{-9}$ in this run. Quantities derived from the small remaining radiation budget use a looser tolerance of $2\times10^{-7}$.

| File | Rows |
|---|---:|
| [Constant shares](constant.csv) | 135 |
| [Time weights at fixed width](weights.csv) | 45 |
| [Matched initial force with neutral heating](switches.csv) | 450 |
| [Continuous charged interaction](charged.csv) | 270 |
| [Relative perturbation responses](perturbations.csv) | 270 |
| [Particle threshold estimates](yukawa.csv) | 45 |

These 1,215 rows include derived quantities and repeated histories. The Zenodo edition also includes the preceding study of heating order and delayed decay. AI-assisted theoretical research. The numerical checks are internal and no external peer review is implied. See [license](LICENSE).
