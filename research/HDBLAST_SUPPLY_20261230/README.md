# Can the incoming wave pay for release?

Ricardo Maldonado · HDblast · 30 December 2026 · [Four-page report](supply.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#supply) · [Methods and reproduction](checks.md) · [Previous edition](https://doi.org/10.5281/zenodo.25775931)

**A specific model can store enough energy during the pulse to turn off the quantum coupling later.** It needs a mechanism to keep the energy. When that mechanism stays connected throughout a pulse that returns to zero, it returns all the energy it took. Closing the connection while the wave is present changes the result.

The starting shell, two emitters and incident initial data agree across each comparison. A pair of added scalar fields starts at rest and acts as a clock. Its motion controls when energy collection stops and when the quantum coupling falls. The pulse changes as the clock takes energy from it. We recompute that reaction, pressure, gravity and returning radiation. The clock's design and the coupling law are hypotheses. This construction gives a finite example of energy transfer. It establishes neither a thermal plasma nor the origin of the Big Bang.

## Why take the energy early?

In the [previous launch](../HDBLAST_ACTIVE_20261230/README.md) the centered pulse left about 449 units of kinetic energy in the surface field on the finer spatial mesh. Its internal rotation accounts for almost all of that energy. At radius four, a neutral instantaneous transfer can take at most **0.2513** units while respecting the charge and keeping the field continuous. The old switch spent about **14.94**.

Retiming alone also fails in the earlier centered case. For the same Hamiltonian, starting moments and energy convention, even an arbitrary release of duration at most 0.15 requires **more than 0.95** units of peak additional energy. This excludes the above transfer as the sole source even if the desired final state is changed. The statement is conditional on the finite preparations. It leaves open a charged receiver, other interactions and earlier collection. The offset case lacks a corresponding exclusion for arbitrary timing at 0.15.

* [Charge bound and a rotor alternative](charge.md)
* [Speed limit for the earlier states](speed.md) with [integer checks](speed.py) on 240 coupling intervals
* [Action, conservation laws and loading identity](reservoir.md)

## Where the energy goes

These are dimensionless conformal energies on the pilot grid. “Off” disables the direct force on the quantum source. In every case the wave can charge the clock. The energy stored before release splits into work and the reserve left afterward. The initial quantum excitation plus work splits into the free field and the source.

| Direct drive | Stored | Work | Left | Initial quantum excitation | Free field | Source |
|---|---:|---:|---:|---:|---:|---:|
| Off | 37.535 | 28.381 | 9.153 | 0 | 26.937 | 1.444 |
| Centered | 37.176 | 13.716 | 23.460 | 0.804 | 13.342 | 1.177 |
| Offset | 35.225 | 31.412 | 3.813 | 4.909 | 30.686 | 5.634 |

All [15 full-reserve runs](results.csv) completed the stroke before the simulated emitter interval ended. The smallest sampled reserve was 3.813 and the largest absolute combined energy mismatch during release was below 0.000031. Expansion also does signed work during preparation. For example, the pilot offset excitation of 4.909 comes from about −18.424 in trace work plus 23.332 from the explicit radius dependence. The stored and quantum energies are separate accounts. [Local energy and charge integrals](current.md) show net scalar energy returning to the bulk during release. A return to the gap can lead to a later encounter.

**What could distinguish the mechanisms?** Give the releasing clock half the available energy at the same initial speed. The centered case still finishes on all four half-reserve grids. The other two reach the limit of positive clock momentum. An [independent forward integrator](positive.md) places that boundary about 61% and 58% through the pilot strokes. This is a testable difference between these specified model branches. The behavior at zero momentum requires a better kinetic theory. An exact stall remains unproved.

**Can ordinary particles imitate this wave?** At [5,732 sampled events](stress.md) a mixture of massless particles can exactly match the bulk energy density, radial flux and normal pressure. Including pressure along the wall changes the answer. The scalar stress has positive spacetime trace there. Even if every component can change, the smallest possible maximum mismatch ranges from **37.17% to 42.76%** of the scalar energy density in the wall frame. This is a local test of positive on-shell particle distributions. It requires access to bulk stress, for which no observational protocol is established.

**A large output has an alternative explanation.** On all five grids the free field gains more energy with the direct drive off than with the centered drive. Changing the coupling itself makes excitations. Between 68% and 84% of the sampled field energy is removable by ideal oscillator squeezing operations in the full free-mode space. This diagnostic vanishes for an equilibrium Gibbs state. The clock and the coherent field both require independent checks before their radiation-like pressure could be interpreted as heat.

**Numerical limit.** The centered field energy ranges from 8.37 to 13.34 when the numerical basis changes. Mesh and time refinements alone would miss this sensitivity. There is no continuum extrapolation, measured cosmic signal or claim of uniqueness. The next priority is to replace the degenerate start at rest by a dynamical regularization, compare the same incident wave with a populated particle state of matched stress and charge, and test whether interactions erase the measured squeezing within the available expansion time.

[All results](results.csv) · [Wall](wall.csv) · [Release paths](path.csv) · [Mode covariances](moments.csv) · [Half allocation](share.csv) · [Sources and checks](checks.md) · [License](LICENSE)
