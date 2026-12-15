# How long can quantum mixing delay visible energy?

Ricardo Maldonado · HDblast · 15 December 2026 · [Two-page brief](brief.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/overlap/) · [Zenodo archive](https://zenodo.org/records/25231629)

In one HDblast model an oscillating field feeds 160 heavy fermion species, which in turn feed visible radiation. The visible and heavy sectors start empty. Only three combinations of the heavy particles couple directly in the coherent limit. Can the decay products carry enough information about their parents to undo the resulting delay?

**Some delay survives even when every combination has a nonzero decay rate.** The total rate at which the other 157 combinations can empty matters. We bound it for a class of local rate equations. We also analyze an instantaneous chiral interaction separately. Scattering among the visible products does not change which combinations commute with that interaction.

## GitHub supplement · From the empty start to a finite energy bound

**The bath temperature can now be computed from the energy it receives and returns.** In one specified thermal rate model, a fractional mass spread and isolated width parameter both equal to 0.0001 exclude 99% visibility through an expansion factor of **113**. This [nine-grid proof](cooling.md) no longer requires a prescribed history of the bath or an assumed constant resolution cap. It assumes the radiation equation of state and immediate internal equilibration. It says nothing about how fast scattering actually establishes that equilibrium.

1. [Existence and energy conservation](solution.md) for the prescribed thermal evolution, including convergence as the upper momentum cutoff increases. [When the energy first appears](first.md). In the local model visible energy starts quadratically in the logarithm of expansion. The first difference between shared and independent channels is cubic. The [first 0.01 e-fold](initial_bound.md) supplies enough energy to bound all later inverse losses during a putative drop below a specified comoving temperature.
2. [Why the empty boundary is delicate](stress.md). Positive particle decay rates can still send energy the wrong way for some states when the kinetic energies differ. A [thermal generator](cold.md), its [full fermionic construction](fock.md) and [positive power bound](warm.md) supply a consistent example. An [interactive two-state comparison](https://maldonado-research.github.io/HDblast/overlap/#supplement) isolates sensitivity to heating in a static box.
3. [A different expansion test](split.md) permits arbitrary incoming pair phases, uses the individual masses in both production and free stress, and requires a bound on projected transfer. It gives 113 for a rate parameter of one at spread 0.0001. The thermal calculation above separately verifies the required transfer estimate for its own jump without incoming pairing.

**What if the bath takes time to form?** A [delayed conversion test](delay.md) splits the visible energy into active and inactive parts. The 113-fold exclusion still holds in an example with more than 87.6% of the visible energy inactive through the first 0.01 e-fold. Five assumed conversion rates test sensitivity to this delay. This is an energy model without a microscopic scattering law.

These additions are subsequent to [the Zenodo edition](https://zenodo.org/records/25231629). Its [original sources](https://github.com/maldonado-research/HDblast/tree/fb1ebe6f9883d84a81450861e3b39f102a226d4f/research/HDBLAST_OVERLAP_20261215) and PDF use a common mass for the energy accounting described below.

## Original study · How far must the universe expand?

The scale factor starts at one. Each number below rules out 99% of nonhidden energy in visible radiation **through** the listed scale factor. The spread is the full width of the mass grid divided by the reference mass. The new local examples use a centered rectangular time window of length $T$ with $GT\le1$ throughout, where $G$ sums all lab widths in a block, including a common enhancement if present.

| Mass spread | Earlier coherent bound | Partial resolution, no incoming pair coherence | Partial resolution, arbitrary incoming pair phases |
|---:|---:|---:|---:|
| $10^{-4}$ | 91 | 117 | 105 |
| $10^{-6}$ | 424 | 460 | 388 |
| $10^{-8}$ | 3,861 | 3,883 | 1,758 |

The new bounds use the minimum energy needed to fit surviving fermions into momentum states and the contribution of those particles to expansion. They improve what can be guaranteed under each set of assumptions. The actual time of heating remains unknown. In particular, the gap between 117 and 105 does not predict a physical shift.

* [Expansion proof](expansion.md) and [45 limits](limits.csv). At resolution cap one, every one of the [nine previous limits](../HDBLAST_MIXING_BOUND_20261215/limits.csv) remains valid under the original production rule.
* [Incoming pair correlations](pairs.md) and [30 limits](pairs.csv). A [counterexample](vertex.md) shows why the original production estimate can fail. The replacement uses the actual change in occupation, allows energy return to the field and bounds the interference for every admissible incoming phase. A second calculation uses a different expansion variable and rounding rule.
* [A sharper result for coherent channels](coherent.md). If the surviving amplitudes at the jump preserve the projected space and the cap is zero, all nine original exclusions hold even with arbitrary incoming pair correlations.
* [Microscopic vertex](vertex.md) and [particle–antiparticle mixing during expansion](connection.md). These give an alternative route to the coherent column, including inverse reactions and arbitrary visible interactions under the stated Hamiltonian. A [many-body calculation](vertex.py) and a [fixed-basis check](connection_check.py) test the operator identities.
* [Rate bounds](leakage.md) and [spectrum](spectrum.md). A separate three-direction estimate per block reaches 121 at spread $10^{-4}$ under different rate and bandwidth conditions. The assumptions matter when comparing the numbers.

## Can the emitted particles identify their parent?

[Yes in an ideal example](unitarity.md). A single channel can emit mutually orthogonal waveforms by storing information in their phases over time. The converse test catches a failure of a simple decay model. With 54 possible parents, a proposed family of independent exponential pulses at 99% emission passes every pairwise test. Together they violate conservation of probability for a coherent input. A consistent common-channel example reaches about 98.9999% mean emission by the same time. Small changes to the mean can hide an important change to the amplitudes.

## What happens on one momentum shell?

A [separate calculation](shell.md) follows an initially full shell with prescribed expansion, vacuum or a changing bath, and inverse reactions. At spread $10^{-3}$ and width parameter $10^{-4}$ the warm occupation at scale factor 100 is about **74.620%** with coherent decays and **74.616%** with a window capped at one tenth of a collective lifetime. The analytic bound on their difference over that history is 0.0516 percentage points. An uncapped window of 1% of the expansion time leaves about 23.43%, but spans over 61 collective lifetimes at its peak. The physical validity of that averaging prescription is doubtful. The [90 rows](shell.csv) measure occupation on one shell, a different quantity from the cosmic energy fraction.

## Relation to published work

A finite time average of free phases is a familiar source of the sinc factor. See [Farina and Giovannetti, Eq. 22](https://arxiv.org/html/1903.07324v1#S3.E22) and [Vaaranta and Cattaneo on numerical partial secular approximations](https://arxiv.org/abs/2508.17970). [Potts, Kalaee and Wacker](https://arxiv.org/abs/2108.07528) address how energy accounting changes with resolution. [Racker](https://arxiv.org/abs/2212.05349) compares density matrices and wave packets for nearly degenerate neutrinos. These works motivate checks on the approximation. They do not fix a window for HDblast or supply evidence for this model. No claim of priority for the underlying methods is intended.

## Reproduce

Keep the [initial data](../HDBLAST_SEQUENCE_20261215/late.csv) and [offline chart](../../site/overlap/index.html) in their relative locations. The [workflow](../../.github/workflows/overlap.yml) pins Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. From this directory run

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B replay.py
~~~

The [runner](replay.py) checks the tabulated inequalities in rational arithmetic, including the first integer beyond each sufficient test, using separate audits for [the original jump](audit.py) and [coherent production](pairs_check.py). It also repeats the matrix calculations, mesh refinements and chart comparisons. The current runner also tests the supplement, including independent split and thermal exclusions, eleven static-box examples and the onset bounds. Floating-point tests are numerical checks. The optional [brief generator](brief.py) requires ReportLab 4.4.9 and DejaVu fonts.

## Limits and next question

This AI-assisted theoretical work has no external peer review. The expansion model assumes a single production crossing per shell, a common kinetic mass in the stress tensor, and specified interactions. It does not derive a self-consistent bath from an empty sector. The supplement includes split free energies. A priority is to derive the production surfaces and interaction stress together and replace instantaneous equilibration with a dynamical model of scattering. None of the calculations establishes thermalization, a plasma temperature or observational evidence for a higher-dimensional origin of the Big Bang.

[License](LICENSE) · [Research program](https://maldonado-research.github.io/HDblast/)
