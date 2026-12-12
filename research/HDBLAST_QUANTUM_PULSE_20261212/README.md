# HDblast Cloud 6 | Quantum pair creation and energy return in a finite electric pulse

**Ricardo Maldonado · 12 December 2026 · [Zenodo 2026.12.12-quantum-pulse](https://doi.org/10.5281/zenodo.25135595)**

[Three-page illustrated summary](brief.pdf) · [Mathematical bound](enclosure.md) · [Feedback](feedback.md) · [Shell histories](window.md) · [Reproduce](REPRODUCE.md)

**A current can give energy back.** In two simulations an electric pulse made charged excitations, the resulting current reversed the field, and some of the energy returned to the field. An account that calls every transfer into charged matter permanent heat would miss that return.

[Cloud 5](https://doi.org/10.5281/zenodo.25134675) asked whether a pulse on a contracting shell could create the first hot gas. It assigned a current and tested one local rule for paying for new particles. Here we solve a quantum problem in which particle creation follows from an initial vacuum and a specified field history. The purpose is to test the energy assumptions before using them in gravity. We have **not** evolved the quantum current on the full shell or shown that a hot gas forms.

## 1. How much work does the prescribed pulse require?

Imagine an outside source holding a uniform electric pulse to the smooth shape $E(t)=E_0\,\mathrm{sech}^2(t/\tau)$. It starts and ends at zero. Choose $E_0$ to match the purely electric equivalent of the earlier test density $10^{-25}$. Use a single trial Dirac species with charge magnitude 0.303 and mass 0.511 MeV. There is no established coupling of ordinary electrons to the proposed shell field.

The table gives energies per volume divided by the maximum energy stored in the electric field at one time. The last column is the energy the largest previously tested resistance would remove on this same pulse, using the smallest reference radius. These are separate calculations. The reference resistance does not act alongside the quantum current.

| Width $T=\tau\sqrt{qE_0}$ | Exact final pair energy | Local approximation, with acceleration | Reference resistance |
|---:|---:|---:|---:|
| 0.25 | 0.004453 | 0.000429 | 0.000126 |
| 1 | 0.005625 | 0.003253 | 0.000503 |
| 3 | 0.027283 | 0.025515 | 0.001508 |
| 8 | 0.179665 | 0.177997 | 0.004021 |
| 19 | 1.002950 | 1.001296 | 0.009549 |
| 24 | 1.598938 | 1.597285 | 0.012062 |

Two results go beyond the sampled widths.

- At **every positive width**, the exact outgoing energy, including acceleration, exceeds **10.5 times** the reference loss. That loss alone cannot account for the final particles on this pulse.
- There is **one** width at which the outgoing energy equals the peak stored field energy. It lies strictly between **18.970 and 18.974**. Numerical integration gives 18.971974, about $6.99\times10^{-21}$ seconds for the width parameter $\tau$ at this field strength. The outside source supplies the work to hold the field. The crossing is an energy comparison. It does not locate the onset of feedback.

See the [spectrum derivation](bound.md), [integral bounds](enclosure.md), [uniqueness argument](unique.md) and [all 24 widths](spectrum.json). Direct [Dirac spinor integration](dirac.md) agreed with the exact occupation to within $2.90\times10^{-11}$ for the eight selected modes. The exact spectrum is a known result. [Sources and scope](sources.md) distinguish the physical input from the energy checks carried out here.

## 2. What changes if the field responds?

Keep the external driving term that would give the original field in vacuum without a current. Let the charged modes change the field. This is a finite calculation with a limited band of momenta, a specified vacuum subtraction and no collisions. The energy calculation includes work from the external drive and both conduction and polarization currents.

| Width | Electric field three widths after the center, relative to peak | Same time if held to the original shape |
|---:|---:|---:|
| 3 | −0.02832 | +0.00987 |
| 8 | −0.23545 | +0.00987 |

In the longer run the charged modes gave back about **20%** of their energy between two and three widths after the center. The external source also added energy during that interval. The two runs with a responding field and the two controls that maintain the original pulse use different amounts of external work. These are local electric reversals. The [feedback study](feedback.md) includes resolution, band and initial-time checks, plus a second solver. It leaves open whether the result survives a renormalized continuum calculation.

## 3. What do the actual shell histories tell us?

We repeated both prior launches at current coefficient 320,000 and two resolutions. A [short-time field check](field/README.md) limits field variation in the dominant regions under the earlier assumptions. An imposed rule for creating pairs remains an assumption even if the field varies slowly.

We used the interpolated electric amplitude from each history to modulate two smooth test pulses. Before modulation they have the same peak and impulse, with different squared-field integrals. Changing the shape moved the occupation of one selected state from **3.9% to 25.6%**. Across five states and two shapes, switching the underlying shell history changed the occupations by less than $1.3\times10^{-8}$ in absolute probability. The entire quantum test fits inside one earlier simulation step. [Details and data](window.md) explain why choosing a pulse shape can dominate the answer. These numbers describe particular quantum states. They give no odds for the cosmological hypothesis.

## What remains open

The final energy does not establish the minimum cost at every earlier instant required by the [Cloud 5 bound](https://github.com/maldonado-research/HDblast/blob/907a75d3844060db95f30540b5227a7184ccfa42/research/HDBLAST_WAVE_CURRENT_20261212/study/budget.md). Some energy can return. An occupation projected during a pulse can also differ from its final value. A calculation of entropy, scattering and visible radiation would require more physics.

The next test should match the field and its derivatives to an actual shell source without introducing a free switching function. It should evolve a consistently renormalized current and energy, monitor any returned work through each time, and compare the resulting stress to the gravity and scalar equations. The [related project review](related.md) records checks that can transfer to that test.
