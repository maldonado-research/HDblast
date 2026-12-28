# Can a pulse create radiation without a thermal plasma?

Ricardo Maldonado · HDblast · 28 December 2026

[Illustrated report](surface.pdf) · [Explore the spectra](https://maldonado-research.github.io/HDblast/arrival/#surface-field) · [Reproduce](checks.md) · [Previous study](https://doi.org/10.5281/zenodo.25703720)

**Yes, in this finite model.** A scalar pulse reaches an expanding shell in a five-dimensional gravitational simulation. A quantum field initially in its vacuum on the shell acquires particles. Once their interaction with the pulse ceases, their pressure equals one third of their energy density. They are in a pure squeezed state. Their mean energies are distributed very differently from a thermal spectrum.

The [previous receiver study](../HDBLAST_RECEIVER_DELAY_20261228/README.md) assigned part of the available power to radiation. Here the wave moves a field on the receiving surface. Its value changes the frequency of the quantum oscillators. Their response changes the wave, pressure and gravity in return. The [wall action](action.md) fixes the classical storage, reflection, pressure and internal charge. The [quantum model](feedback.md) specifies the mass dependence, energy subtraction and reaction force. We choose those laws and scales for an exploratory test. The model has no fitted heat fraction.

## What the calculation changes

| Final free field | Input A | Input B |
|---|---:|---:|
| Conformal energy if the shell ignores the new field | 127.78052 | 127.78021 |
| Conformal energy with feedback | 35.62540 | 35.62069 |
| Mean particle count, whole three-sphere | 3.735 | 3.734 |
| Thermal count at the same energy | 8.491 | 8.491 |
| Share of shell matter energy at radius 4 | 4.316% | 5.379% |
| Standard deviation of free energy divided by its mean | 1.086 | 1.086 |

Both sources start with equal energy. Both face the same receiver. The table uses 320 radial cells and 512 complete frequency levels. The fraction excludes tension and refers to the receiving shell alone. The energy comparison uses $E=R^4\rho_q/\xi$, removing the free redshift. See [coupled results](results.csv), [fixed histories](replay.csv), [evolution](histories.csv) and [occupations](spectra.csv).

* **Feedback matters.** Holding the background fixed overestimates the final energy. Coupling the field back reduces it by about 72% relative to that calculation. Energy can flow both ways. For A, the reverse transfer amounts to about 15% of the integrated positive transfer.
* **Scattering needs a number budget.** Matching A's energy to a zero-chemical-potential Planck spectrum would require 4.76 more particles on average. Even unlimited redistribution conserving energy and number leaves at least 32.05% of the mean energy distribution unmatched at this cutoff. The [bound and selection rule](relaxation.md) explain why exactly resonant quartic scattering after release would face this obstruction. The simulation itself contains no such collisions.
* **Different questions require different measurements.** In this model's ideal number measurements, even-odd statistics distinguish a squeezed field from a specified thermal bath. Yet the best classification of A versus B from one full set of counts has an upper bound of about 50.081% success, assuming equal prior odds and the tabulated spectra. That limit excludes phases and other fields. At radius 3.75 the two calculated quantum densities differ by only 0.0132% relative to B, while total matter densities differ by about 23.8%. The small difference lacks a certified numerical error bar.
* **A test can fail.** Using ideal pressure and phase-resolved wave data, [time windows](windows.md) recover the assumed power law and test it on a second source with a changed angular degree. A 0.1% pressure bias increases a later relative residual from about two parts per million to almost 9%. This is a diagnostic for future simulations.

## What remains open

The result depends strongly on the assumed interaction. For A, raising the threshold from 0.0055 to 0.0065 reduces the 256-level energy from 35.62 to 2.41. Some stronger couplings are still active when integration stops. No final free spectrum is assigned to those cases. There is no demonstration that the tuned sources arise naturally, that the finite prescription has a covariant continuum limit, or that a hotter visible sector forms.

**The largest immediate concern is the smooth background.** In the one-field calculation, free energy fluctuations exceed the mean. The next experiment should evolve the time correlation of stress and force during production and propagate the fluctuations into the shell. Test scaling with independent species at fixed total coupling weight. Only then compare number-changing rates to expansion and to the short interaction interval.

These are conditional calculations in a prepared spacetime. No astronomical data enter the analysis. They establish neither the physical origin of a blast nor a higher-dimensional explanation for the Big Bang.
