# What can a local detector learn from a quantum pulse?

Ricardo Maldonado · HDblast · 29 December 2026

[Illustrated report](probe.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#probe14) · [Reproduce](checks.md) · [Previous study](../HDBLAST_PAIR_20261229/README.md)

**A pulse can increase the first detector reading and decrease a later one.** The reference experiment matters. Switching off the interaction between a quantum pump and a field can excite a detector even if the pump and field started in their joint ground. Here the control receives the same switch as the driven state. The sign change appears for a centered drive on every tested grid at release duration 0.15. An offset drive gives a growing positive difference.

This tests a proposed link in HDblast, the transfer of energy from a higher-dimensional pulse to a field on an expanding shell. It is a prediction of a finite model and specified detector. No data from our Universe are fitted. The calculation establishes neither a thermal plasma nor a higher-dimensional cause of the Big Bang.

## What changes when nine more oscillators are included?

Use the [same gravitating launch](../HDBLAST_PAIR_20261229/model.md) from radius 2 to 4, with source B and coupling 10. Replace the five field oscillators by up to fourteen, retaining complete three-sphere levels of multiplicity 1, 4 and 9. After radius 4 turn the coupling smoothly to zero. The switch is a separate operation. The [time and energy calculation](clock.md) gives a necessary time limit from the junction and one conditional continuation that can fund this switch. A physical process making that transition remains unknown.

| Field oscillators | Drive | Launch excitation | Field share at launch end | Switch work | Free field after release | Free field in switch control |
|---:|---|---:|---:|---:|---:|---:|
| 1 | Centered | 0.27391 | 12.35% | 0.64776 | 0.63323 | 0.97959 |
| 5 | Centered | 0.30190 | 29.07% | 2.56963 | 2.47498 | 4.15030 |
| 14 | Centered | 0.34245 | 39.43% | 6.50536 | 6.24938 | 10.57590 |
| 1 | Offset | 3.59116 | 3.20% | 1.58313 | 1.53861 | 0.97959 |
| 5 | Offset | 3.57296 | 15.78% | 6.39734 | 6.25057 | 4.15030 |
| 14 | Offset | 3.53025 | 30.80% | 14.70763 | 13.88331 | 10.57590 |

The table uses **one**, **five**, **full** and release duration 0.15. Energies are conformal. The field share is the increase in the assigned interacting field energy divided by the joint excitation. The pump retains part of the energy after release. In the centered 14-oscillator example, launch plus switch supplies about 6.848 units to both together. Of these, 6.249 are in the free field. The control receives about 11.366 units from switching. This accounts for the lower final field energy after the centered pulse. Even at a fixed release duration, the work depends on the state. [Independent propagation](alternate.md) separates the two opposing work terms.

## Four questions that the energy table cannot answer

1. **When does the contrast reverse?** A [bound for nonnegative detector windows](reversal.md) proves a unique crossing for the recorded centered covariances. With a sine-squared window of length 0.06 and unit conformal gap, the 14-oscillator pulse increases the initial response by 5.62% and lowers it at delay 0.24 by 14.70% relative to the switch control. The crossing time depends on the retained levels. These are relative changes in the leading weak response at this cutoff.
2. **Which modes are oscillating?** Four [local readings](detector.md) exclude a specified explanation confined to hidden levels 4 and 5. Alternatives through level 9 for the centered pulse or 8 for the offset can reproduce those same readings and field energy while the first three levels are stationary at second order. This comparison appends a common vacuum background.
3. **Does losing phase information imply thermalization?** A [two-temperature mixture](witness.md) can reproduce every dephased linear two-point measurement on the refined examples. Matching the first two populations forces a 33.82% odd-count probability at level 1 for the offset example. The pair model gives zero before subsequent scattering. A proposed local parity measurement has an energy obstacle under the stated apparatus assumptions.
4. **Will scattering preserve even counts?** The [resonant channel](scattering.md) $2+2\leftrightarrow1+3$ conserves free energy and total particle number. Its forward and inverse contributions can nearly cancel in the mean and add in the odd-count probability. Replacing the correlated field by the product of its level marginals even reverses the initial direction of transfer in the centered example. This tests the short-time expansion of one proposed interaction.

**A finite test.** The [exact evolution of selected sectors](finite.md) gives a lower bound on odd counts at any exchange area. For the computed states, two of these sectors suffice to rule out an exact return to entirely even counts at any nonzero area in this interaction model. Approximate returns remain possible.

**Next calculation.** Extend the finite exchange calculation beyond these sectors to bound total odd counts and energy transfer over a range of areas. Compare exact level statistics with independent phase averaging and with a kinetic approximation. A prediction in shell time also needs a local action, its other angular channels and a coupling fixed by that action. The present switch, idealized clock and detector are explicit assumptions.
