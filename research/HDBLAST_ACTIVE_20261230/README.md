# Can the switch imitate the pulse?

Ricardo Maldonado · HDblast · 30 December 2026

[Three-page report](active.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#active) · [Reproduction and sources](checks.md) · [Previous study](../HDBLAST_FOURTH_LEVEL_20261229/README.md)

**Yes, for the timing score tested here.** When the fourth field level participates from the beginning, a field prepared without an incoming drive can give the same score as a driven field at the same delay. The control also carries quantum coherence and entanglement. The switch used to release the field supplies substantial energy.

HDblast asks whether a higher-dimensional disturbance could energize a universe on an expanding shell. We simulated a self-gravitating shell driven by classical scalar waves in five dimensions, with a quantum source on the shell. The source couples to four complete scalar levels containing 30 real oscillators. The earlier experiment added the last 16 oscillators in vacuum at release. This change tests how much of the result came from the assumed preparation.

## Who supplied the energy?

The centered drive changes the stiffness of the source. The offset drive also changes the location of its minimum. Both use the same incoming data. The control starts in the coupled ground state and undergoes the same release. Here are the [ledger entries](states.csv) on the largest grid, in dimensionless conformal units.

| Preparation | Excitation at radius 4 | Work supplied by release | Final pump energy | Final field energy |
|---|---:|---:|---:|---:|
| Centered | 0.370 | 12.902 | 0.986 | 12.286 |
| Switch only | 0 | 21.926 | 1.618 | 20.309 |
| Offset | 3.431 | 25.419 | 5.734 | 23.116 |

The two inputs on the left balance the outputs on the right before rounding, up to integration error. The release work exceeds the absorbed excitation by more than a factor of 30 for the centered drive and 6 for the offset drive across all six numerical grids. **The incoming wave cannot be credited with the whole final field energy.** See the [junction and work calculation](launch.md) for the reciprocal force, bulk flux, normal pressure and backreaction. The [clock bounds](budget.md) show that a separate ideal radiation continuation could fund this operation. The conversion of existing wall energy into that clock remains an assumption.

## Three tests with different meanings

1. **Does the old score identify the pulse?** [No.](timing.md) We kept its four weights fixed. On the largest grid the switch control and centered pulse match at delay 0.06699. The centered and offset pulses match at 0.07715. A narrower comparison of offset against a synchronized control survives after matching mean energy. This exploratory comparison requires a reference preparation. **Keeping [three readings separately](readout.md) distinguishes all four classes in the supplied templates.** Each of the six pairs of readings has a counterexample when the grid is unknown. These tests allow different delays for competing explanations, with matching delays across the two durations within each explanation.
2. **Does the fourth level retain phase information?** [A 15-phase protocol](high.md) isolates a particular joint moment. Its magnitude ignores an unknown fixed delay. Erasing fourth-level number coherence kills that signal. Even the control has a signal, and independent squeezed states can have one. See the [odd-count calculation](odd.md) and [work and recoil analysis](work.md).
3. **Are the two selected levels entangled?** [A separate test](pairs.md) keeps only the vacuum and the first singlet pair at each of levels 2 and 4. Before probing, all 18 saved projections are entangled. They remain so for any distribution of delays with support width at most 0.04. A wider, explicitly constructed distribution makes the projection separable in every example while retaining some full-field coherence. This does not decide separability of the entire field.

## What is established?

The delay bounds are proved for the supplied projected matrices with a stated tolerance. The matrices themselves are numerical, depend on the finite model and vary with the oscillator basis. In particular the critical delay width for the offset preparation ranges from roughly 0.049 to 0.110. The spread across grids is substantially larger than the optimization error. There is no continuum extrapolation, observational detection, thermal plasma calculation or identification of a Big Bang mechanism here.

**Next test.** Replace the imposed release with a dynamical coupling supported by an explicit wall reservoir. Require the same incoming data and initial reservoir for drives and control. Measure the work and energy carried away on both sides of the shell. With a fixed budget, repeat the coherence and timing tests while enlarging the radial bases and adding a fifth complete level. A fifth level changes the harmonic selection rules. A plasma claim would additionally need specific species, inverse reactions, mixing, collisions and relaxation compared with expansion.
