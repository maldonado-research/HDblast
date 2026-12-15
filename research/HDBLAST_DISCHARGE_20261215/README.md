# How much work must the field do to heat visible matter?

Ricardo Maldonado · HDblast · 15 December 2026

[Explore the examples](https://maldonado-research.github.io/HDblast/discharge/) · [Heating order and work](timing.md) · [Charge conservation](charge.md) · [Earlier calculation and data on Zenodo](https://doi.org/10.5281/zenodo.25216780)

**How long reheating takes changes the answer.** With a fixed energy budget, the timing and the amount of charge removed constrain how much energy can become visible. When a massive scalar oscillates before it decays, the hidden radiation can dilute faster than the scalar. In [135 delayed-decay tests](delayed.md), all 40 strongest-drag histories at the slowest sampled decay rate give 0.0803–0.0888 extra neutrino units while keeping all their charge. The assumed switch to visible decay still needs a microscopic explanation.

[Delayed decay and its analytic bounds](delayed.md) · [Full numerical table](delayed.csv)

## What happens in a fast exit?

**Heating ordinary particles directly can use up the energy needed to move heat out of the hidden sector.** The previous analysis asked whether an energy split could accommodate the initial entropy. Here we track when that entropy is produced. We also test whether the hidden charge can stay in the fluid.

At fixed radiation-scaled energy, in the 40 strongest-drag histories from the earlier study, even an optimally scheduled, independently heated visible gas leaves at least 0.2445 extra neutrino units in the hidden fluid. Under that restriction, the earlier, lower figures require the coherent field to power a coordinated transfer. We construct a thermodynamic path for it and calculate what a physical interaction would need to accomplish.

## Two tests of a proposed interaction

The model assumes a fast exit, two equilibrated radiation sectors with the same equations of state throughout, no other energy or entropy reservoir and negligible initial scalar entropy. We distinguish ordinary decay heat from energy delivered as work to move heat from a colder sector to a hotter one. We assume charge can decrease without an additional cost. The constraints become tests of any model adopting those assumptions.

* [Heating order](timing.md) gives a continuous bound. If the hidden fluid holds at least 19.5% of the energy at the exit and its thermal normalization is at least 1,000, independent heating leaves at least 0.1368 extra neutrino units even in the most favorable formal charge limit.
* [Charge removal](charge.md) gives a second continuous bound under the same budget and thermal assumptions. Reaching 0.20 extra units requires losing over 53.4% of the initial comoving hidden charge. Reaching 0.10 requires losing over 72.7%. These inequalities allow the entire field to power the transfer. The [rational arithmetic check](certificate.cjs) verifies the signs used in the proof.

The 19.5% premise is a lower envelope of the 40 strongest-drag histories. Other histories can have smaller hidden shares. For example, the two weak-drag examples already meet 0.10 when the old fluid simply decouples. The targets 0.10 and 0.20 illustrate the dependence on the exit. Neither is a statistical exclusion threshold.

## What changes at the strongest drag?

Each range spans five histories. The initial charge parameter at the shell match and the coupling vary together as in the [earlier scan](../HDBLAST_THERMAL_BATH_20261215/exit.md). We use the evolved charge and energy fraction at the end of acceleration. All columns below give lower bounds on extra radiation in neutrino units, under different assumptions.

| Initial charge | Field supplies coordinated work | Independent heating, any order | All field energy heats visible gas first | Keep all charge, free energy split |
|---:|---:|---:|---:|---:|
| 1/3 | .2206–.2248 | .5056–.5110 | .5386–.5443 | .4800–.4868 |
| .375 | .1903–.1942 | .4587–.4634 | .4933–.4985 | .5070–.5138 |
| .550 | .0795–.0817 | .2851–.2878 | .3212–.3244 | .6333–.6407† |
| .600 | .0549–.0567 | .2445–.2469 | .2801–.2828 | .6498–.6574† |

† These last two entries use the formal zero-temperature limit. The high-temperature approximation loses control there. Even the charge-independent bound of .31915 under strict conservation rules out both trial targets for this energy range within the model.

**Keeping the charge reverses the trend in the table.** A charged fluid stores energy even at very low temperature. Raising the initial charge helps the optimistic calculation only if the fluid can subsequently discharge.

## A quantitative requirement for the field

For the 0.10 target, the most favorable allowed cases in the 40 histories require substantial work. In the last column we prescribe that only 90% of each visible entropy increment after first contact and before the independent decay is offset by a hidden entropy decrease. The rest is newly produced. This is a trial loss law.

| Initial charge | Minimum charge removed | Minimum scalar energy used as work | Scalar work with this loss law |
|---:|---:|---:|---:|
| .550 | 81.1–82.2% | 85.0–86.6% | Insufficient energy in all five |
| .600 | 74.5–75.0% | 66.3–67.6% | 79.3–80.9% |

The charge and work minima are separate necessary tests. The limiting work trajectory allows full discharge. The calculation does not give a particle interaction that can attain the minima together. In particular, the amount of scalar energy that is physically accessible as work remains unknown.

## Connection to other research

* The [leading charged equation of state](https://arxiv.org/abs/2612.08191v1) supplies the equilibrium input. Its use near the exit is a hypothesis.
* [Reheating in two-sector cosmology](https://arxiv.org/abs/1906.02755) follows transfer and scattering with Boltzmann equations. [Asymmetric Reheating of a Dark Sector](https://arxiv.org/abs/2610.36161) relates temperature differences to partial decay widths in a different microscopic theory. Both motivate separating direct deposition from transfer.
* [Warm inflation with environmental backreaction](https://arxiv.org/abs/2611.35959) includes charge-changing reactions and chemical potentials. A rate law would have to supply both the energy and charge currents tested here.
* The earlier [HDblast neutral-parent calculation](../HDBLAST_NEUTRAL_PARENT_DECAY_20261120/README.md) heats particles by creating opposite charges in pairs. That alone cannot remove net charge. The [AntiMatter transport study](https://github.com/maldonado-research/AntiMatter/blob/main/research/rounds/2026-10-01_transport_gate/README.md) identifies the role of a conserved current and its boundary flux.

## Reproduction and scope

Run **node replay.cjs** here with Node.js 22 or later. No packages or network access are needed. Keep the [previous thermal study](../HDBLAST_THERMAL_BATH_20261215/), [scalar study](../HDBLAST_SCALAR_POWER_20261214/) and [comparison page](../../site/discharge/index.html) in their repository locations. The [workflow](../../.github/workflows/discharge.yml) checks four input hashes, recomputes [45 comparisons](floors.csv) and [90 target rows](targets.csv), solves [135 longer exits](delayed.csv), tests the explicit paths and verifies the continuous charge inequalities. The delayed comparison also reconstructs the charged expansion from the shell match.

In the fast-exit tables **case** and **stretch** identify the incoming pulse, **drag** labels the earlier history, **q0** is charge at the shell match, **beta** the hidden share just before decay and **t** the squared charge parameter then. In the first, **vc** and **entropy_cost** record first thermal contact. **pooled** reproduces the earlier endpoint calculation. **coupled**, **passive**, **scalar_first**, **charge_held** and **isolated** compare the new limits and the decoupled result. In the second, **possible** tests the ideal work-assisted limit. Empty entries indicate infeasibility for the specified test. **charge_loss** is the relaxed endpoint requirement. **work_fraction** and **work_at_90** are fractions of scalar energy, and **lambda_min** applies only to the constructed family of paths. For states meeting the target without transfer we set the required loss, work and minimum lambda to zero.

AI-assisted theoretical research without external peer review. This study tests the thermal history after the proposed launch. It provides no detection of an extra dimension, prediction of the scalar fluctuation spectrum or observational fit. [License](LICENSE) covers text and data under CC BY 4.0 and code under MIT.
