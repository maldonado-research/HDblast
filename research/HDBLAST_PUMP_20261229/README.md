# Who powers particle production on an expanding shell?

Ricardo Maldonado · HDblast · 29 December 2026 UTC

[Illustrated report](pump.pdf) · [Interactive experiment](https://maldonado-research.github.io/HDblast/arrival/#pump) · [Reproduce](checks.md) · [Previous edition](https://doi.org/10.5281/zenodo.25734140)

**The wave starts the process. Expansion pays the net cost in the main model.** The new fields give the wave more energy than they receive from it. Change how the coupling depends on the shell radius and the energy flow reverses. Both versions produce excitations. Observing particles alone would miss that distinction.

**The strongest apparent conversion also fails a quantum consistency test.** For coupling 10, the reference simulation puts 99.36% of the new sector's mean energy in the quantum field at radius 4. But at radius 3.05 a single quantized pump with the specified Hamiltonian would already need at least 4.133 conformal units above the interacting ground to support the predicted pure field state. The semiclassical budget is below 2.923. [The energy bound](quantum.md) allows arbitrary pump states. It excludes that exact reading of the calculation. Its constraint on approximate agreement is weak.

## What changed

HDblast asks whether a higher-dimensional event could have contributed to the hot early Universe. In the [previous study](../HDBLAST_RESONANCE_20261229/README.md), switching an interaction for a short time could supply energy even in vacuum. Here a different interaction makes the source dynamical. This experiment models production and return of energy. It does not implement the earlier scattering operator.

Two equal-energy source preparations A and B launch a classical wave in a five-dimensional anti-de Sitter model with gravitating thin shells. The wave on the receiving shell drives a homogeneous classical field, called the pump. Both the pump and the excitation energy of a real quantum scalar start at zero. The pump changes the quantum frequencies. The quantum fluctuations act back on the pump, while pressure, flux and normal stress affect the expanding shell. [Equations and assumptions](action.md) include the first nonzero term in the particle energy at a transverse onset. It scales as the twentieth power of elapsed conformal time at fixed cutoff.

## Where the energy goes

These are proper energies per solid angle divided by the common weight $\xi=10^{-4}$, from launch to radius 4 for B at $g=10$. Positive entries add energy to the combined pump and field.

| Interaction in conformal variables | From the wave | Returned to the wave | Pressure work | Remaining |
|---|---:|---:|---:|---:|
| Depends on the evolving radius | +15.6531 | −19.7168 | +4.7941 | 0.7304 |
| Uses 2.5 in place of the radius | +20.6431 | −17.3764 | −2.3771 | 0.8896 |

Both sign patterns persist for A and B and all tested nonzero couplings. The control fixes the radius **only in the interaction**. Its forces change too. The expanding geometry remains dynamical. Pressure work is part of local energy conservation in that geometry. This is no measurement of a global energy supply outside the model.

The next table uses **conformal** energy, four times the preceding units at radius 4, for the main law and B. The percentages refer to the added sector alone. They do not measure conversion of the original blast.

| Coupling $g$ | Total $H$ | Quantum $E$ | Quantum share |
|---:|---:|---:|---:|
| 0 | 3.16444 | 0 | 0% |
| 1 | 3.16441 | 0.03782 | 1.20% |
| 3 | 3.16172 | 1.46700 | 46.40% |
| 6 | 3.12515 | 3.04371 | 97.39% |
| 10 | 2.92177 | 2.90302 | 99.36% |

A larger share can coexist with a smaller absolute quantum energy. At $g=10$, the integrated positive transfer to the quantum field is 3.07333 and the return is 0.17032. Setting the drive offset to zero keeps the entire sector empty. [All 56 simulations](runs.csv) include both controls and resolution comparisons.

## What could distinguish the histories?

* **Expansion alone loses the energy split.** Once the drive vanishes, the combined stress redshifts as radiation. With the same initial particle count distribution and shell data at radius 3.05, changing only squeeze phases gives [52.66% and 99.36%](forks.md) at radius 4 with identical subsequent expansion. These are allowed alternative states in the mean-field equations. Their preparation by the original pulse is unproven.
* **A weak interaction has a predictable sign over the whole interval.** At $g=1$ a [bound](transfer.md) forces more than threefold growth for any redistribution of the saved starting excitation under the stated conditions. With the spectrum fixed and phases arbitrary, a numerical enclosure gives more than 4.26-fold growth and less than 1.52% of total energy throughout.
* **Temperature fits can violate the budget.** At $g=6$, [seven detector settings](probe.md) on each saved history require over 4.50 units for an initially thermal field if the pump path is held fixed. Less than 3.126 are available. At $g=10$, letting a thermal control drive its own pump reverses the sign of the detector comparison. A measurement protocol must specify what stays fixed.
* **The mean can hide a mostly empty field.** The B reference at $g=10$ assigns 75.64% probability to measuring vacuum at radius 4 despite its high mean share. Every real oscillator retains even parity. A thermal product at positive temperature would permit odd counts.

## Scope and next test

The [independent spectrum calculation](spectrum.md) supports the energy exclusion on three mode cutoffs and two radial meshes. The inequalities apply to the saved finite states, with a specified vacuum subtraction and energy calibration. No continuum limit, observational signal, charged plasma, scattering equilibrium or higher-dimensional origin of our Universe has been established.

The next test is to evolve a **correlated quantum pump and field through the drive**. Start from their interacting ground, compute work with the same subtraction at launch and release, and compare affordable mixed states by their local detector statistics. Only after this step would a conversion efficiency be meaningful for that quantum model. See [research context and limits](checks.md).
