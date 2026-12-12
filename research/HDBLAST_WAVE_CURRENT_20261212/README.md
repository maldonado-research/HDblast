# HDblast Cloud 5 | Can waves supply the first heat without stopping the climb?

**12 December 2026 · Ricardo Maldonado · [Zenodo edition 2026.12.12-wave-current](https://doi.org/10.5281/zenodo.25134675)**

[Three-page illustrated brief](study/HDblast_Cloud_5.pdf) · [Equations](study/model.md) · [Wave and instantaneous current runs](study/cases.csv) · [Timing tests](study/timing.csv) · [Delayed current](study/response.md) · [Energy bound](study/budget.md) · [Reproduction](REPRODUCE.md)

**Waves can collect the chosen amount of energy and still prevent the field from getting over the barrier.** Both main simulations reversed after about 31% of the required field distance. Letting the waves shed energy into a separate reservoir changed the outcome. In one example, changing when we assumed that reservoir turned into a hot gas changed the outcome from expansion to a failed first climb.

**A particle source has to be paid for.** For one electron-like pair production law, every one of the 30 prescribed currents falls short of even the rest-energy cost at a very early stage. Allowing the current to adjust while paying for particle creation gives a second result. For the specified long waves through harmonic 3, the wave and its products together remain below one part in 125 million of our smaller target during the arrival interval. The result relies on assumptions about the field spectrum, the trajectory and the work required to create pairs. We also tested what happens if the production rate is much smaller.

The experiment starts with excited sources and a tiny classical wave. Neither the first particles nor a spontaneous transition to thermal equilibrium have been derived. Nothing here establishes how the Big Bang began, identifies visible matter, or measures the probability of HDblast.

## What changed from Cloud 4

[PR #237](https://github.com/maldonado-research/HDblast/pull/237) asked what a hot gas could do if one already existed. Here the field, waves, reflected pulse and gravity exchange energy during arrival. We keep the two earlier source vibrations, labeled 0 and 1. The waves vary over the three-dimensional shell. Their energy comes out of the rolling field, and the changed motion affects the returning signal. An energy ledger tracks the cost. The model averages the spatial stresses and uses commuting gauge fields, suppressing the interactions that could lead to heat.

We checked main against commit [6e7a7ef](https://github.com/maldonado-research/HDblast/commit/6e7a7ef9b1f353a964423a36ce903fad0863358b) and used the matching [Zenodo edition](https://doi.org/10.5281/zenodo.25132061). All 50 file hashes and all 14 groups of archived calculations passed. The 41 previous size-test passes among 82 cases belong to Cloud 4. They are separate from the results below.

## 1. The main test failed to give both energy and a first crossing

[Design recorded before the runs](study/plan.md) · [Independent receiver replay](study/recheck.md)

The field has to reach 0.0012. We chose an energy target equal to 0.01% of the field's kinetic energy at the comparison time in each earlier cold run. This is one earlier starting condition. A smaller seed might suffice. The target has no status as a universal threshold for the early universe.

| Growing wave test | Pulse 0 | Pulse 1 |
|---|---:|---:|
| Target density | 8.0001 × 10⁻⁸ | 7.5494 × 10⁻⁸ |
| Time to reach it | 0.00257209 | 0.00255586 |
| Time when the field reversed | 0.00286448 | 0.00284959 |
| Fraction of the field distance covered | 31.03% | 30.92% |
| Wave share of material energy at reversal | 77.53% | 77.63% |

Times are in receiver model units from first contact. Both shells were contracting at the stop. The energy target was met even before reversal, while field speeds still exceeded 0.145. A calculation of the hypothetical hot gas at that speed requires less than 1/40,000 of the target energy for the small-bias condition. That test checks whether the rolling field would perturb a gas weakly enough for the assumed formula. It cannot establish that there is a gas.

All **22** growing-wave cases hit the target and then reversed. All **six** controls crossed without reaching the target. The controls used zero coupling, zero classical seed or opposite wave helicity. These are chosen examples. Stopping at first reversal leaves later attempts open.

| Change from the main run | Distance covered by pulse 0 | Distance covered by pulse 1 |
|---|---:|---:|
| Add harmonic 4 to harmonic 3 | 27.03% | 26.92% |
| Include harmonics 3 through 6 | 22.09% | 22.00% |
| Initial density 10⁻⁷⁰ | 37.19% | 37.08% |
| Initial density 10⁻⁵⁰ | 24.70% | 24.59% |
| Lower the coupling label K from 1,000 to 10 | 85.62% | 85.46% |
| Raise it to 10,000 | 16.77% | 16.67% |

In the four-harmonic runs, the highest retained harmonic contained more than 99.995% of the wave energy at reversal. Adding modes changed the reversal point. **These are finite spectra with no demonstrated convergence to a full spatial gauge field.** A refinement in time cannot fix that limitation.

## 2. Keeping the same current did not pass both tests

[Exploratory design](study/drain_plan.md) · [Selected follow-up checks](study/extra_plan.md)

We introduced a passive current. It removes energy from electric waves and places it in a reservoir that dilutes like radiation. The current strength ν is an assumed dimensionless coefficient. The reservoir has no particle spectrum or assigned temperature. For each of 15 strengths we ran both pulses. The comparison cut is the same donor time label as before, after emission. At that point we required the **reservoir alone** to contain at least the target energy. We also required a first crest crossing under the same dynamics.

| Sampled ν in thousands | Cases | Result with current unchanged |
|---|---:|---|
| 160, 200, 220, 240, 250 | 10 | Reversed before the cut |
| 260, 270, 280, 290 | 8 | Enough stored at the cut, then reversed |
| 300, 310 | 4 | Below target at the cut, then reversed |
| 320, 340 | 4 | Crossed, below target but above the weaker small-bias energy floor |
| 360, 400 | 4 | Crossed, below both energy comparisons |

**Zero of 30 passed both planned conditions.** Four passed the weaker, exploratory energy comparison and crossed. At 320,000 the two reservoir densities were about 4,069 and 5,760 times their small-bias floors. At 340,000 the factors were 29 and 41. These four cases motivate a microscopic test with a smaller seed. We did not evolve these continuous-current cases past their first crest.

## 3. The assumed moment of heating can decide the outcome

[Timing design](study/timing_plan.md) · [Proof for a shared delay](study/split.md)

In a separate branch we replaced the entire wave and reservoir energy at the cut with an equilibrated gas, preserving material energy and speed. The current ceased and the earlier thermal drag law took over. Of 20 cases reaching the cut, 16 had enough total energy to meet the small-bias requirement. Of those 16, two reversed and 14 met the earlier expansion, radiation and size tests at 5,000 model time units after conversion. Those 14 depend on an instantaneous switch that lacks a microscopic mechanism. No visible particles were simulated.

We selected ν = 290,000 because both pulses stored enough energy but reversed under the unchanged current. At the cut the reservoirs held 2.50 and 3.44 times their targets. We kept the current active for different delays before the assumed switch. The same comparison repeated at 8,192 and 16,384 launch steps.

| Delay after the cut | Pulse 0 | Pulse 1 |
|---:|---|---|
| 0.0022500 | Passes endpoint | Passes endpoint |
| 0.0023125 | Passes endpoint | Field reverses |
| 0.0023750 | Field reverses | Field reverses |

At the middle delay, pulse 0 has at least 3.76 × 10⁻⁶ more field energy than the crest requires. The remaining friction can consume at most 2.86 × 10⁻⁶. Pulse 1 already lacks more than 1.62 × 10⁻⁵. These inequalities prove opposite first-climb outcomes **given the starting ranges and post-switch equations**. Expansion in pulse 0 through the endpoint is a numerical result. A first failure in pulse 1 leaves later attempts untested.

The last tested passing and failing delays in the numerical bisections were 0.0023198242 and 0.0023203125 for pulse 0, and 0.0022548828 and 0.0022553711 for pulse 1. They are neighboring samples. No unique transition time was proved. Near them the computed duration of later events was sensitive to resolution. See [numerical checks](REPRODUCE.md).

At the same current strength, increasing the initial wave density from 10⁻⁶⁰ to 10⁻⁵⁰ caused both fields to reverse before the cut. Reducing it to 10⁻⁷⁰ allowed both to cross with too little reservoir energy even for the weaker test. The arbitrary initial spectrum matters.

## 4. Analytical results and their limits

- [Long waves and damping](study/excursion.md). Given the specified energy, speed, time and radius bounds, the primary undamped mode forbids an uninterrupted climb beyond 0.000472. A separate one-oscillator vacuum calculation gives a bound of 0.000508 under its own subtraction convention. With a passive reservoir and constant current, joint success requires **249,000 < ν < 375,000** under the stated envelope. The interval is necessary only. The finite grid does not exclude every value inside it.
- [Short waves](study/short_waves.md). For the specified single harmonic n = 520,135,618, equal classical quadratures and geometry bounds, the uninterrupted climb by time 0.011 stays below 0.000848. Both cold launches had exceeded 0.00105 earlier. This is an inequality, with no high-frequency numerical extrapolation.
- [Uniform control](study/uniform_control.md). The uniform nonlinear configuration with its specified small seed, duration and integrated incident energy stays below 7.32 × 10⁻¹⁹ even allowing feedback. This is over 100 billion times below the selected target. The earlier small-bias comparison uses another threshold. Only the cold histories were used to check the duration and incident-energy assumptions.

## 5. Two different tests of the current

**Response time.** We changed how rapidly an assumed medium reacts. At the same steady conductivity of 320,000, both pulses achieved a crest with the shortest response time. Making the response ten times slower caused both to reverse after the comparison cut. At fifty times slower they reversed before it. In all, two of 12 new cases reached the crest and four supplied enough dissipated energy at the cut. None did both. The [calculation](study/response.md) distinguishes the energy a current can give back from the energy it dissipates. These cases keep the current active. They are separate from the earlier trials that switch to a hot gas.

**Creation of the carriers.** We specified an illustrative mass and charge, applied a constant-field pair-production formula locally, and asked who pays for the particles. At the first crossing of a tiny wave density, the [rest-energy check](study/birth.md) requires a current coefficient above 695,000. The largest of our 15 coefficients was 400,000. This rules out using the prescribed currents as the sole energy supply for that particular unsuppressed source. No coupling to electrons has been established.

## 6. A bound that allows the current to change

A new current could keep the wave from ever reaching the strength used in the first check. The [energy inequality](study/budget.md) allows for that feedback. We require cumulative work to cover the stated cost of the occupied energy levels at creation. We also put limits on the spectrum of the electric field, duration, shell radius and speed. The argument compares the most energy the rolling field can give to long waves with the least the assumed source would cost. In shell density units, both chosen targets exceed 7.5 × 10⁻⁸.

| Highest harmonic allowed | Upper limit on wave plus products | Example with reduced cost |
|---|---:|---:|
| 3 | 6 × 10⁻¹⁶ | 6 × 10⁻⁸ at 1% of the cost |
| 6 | 3 × 10⁻¹⁴ | 2.43 × 10⁻⁸ at 1/30 of the cost |

These bounds also hold under the specified limit on the energy-weighted spectrum. They do not rule out a smaller useful seed, short waves carrying significant electric energy, a different source, blocking of occupied states, or a nonlocal production process. They constrain a proposed mechanism for the first heat during this pulse. They cannot settle the origin of the universe.

## Research context

- [Selected physics papers](study/literature.md) explain the pair-production and thermal assumptions.
- [Related public calculations](study/projects.md) connect the energy account to the driven-shell study and suggest controls for a future particle calculation.
- [Zenodo review](study/series.md) covers public metadata for 149 versions across nine series and selected abstracts before this edition.

## Next research decision

The missing calculation is a physical current and equilibration history. Use the 290,000 and 320,000 comparisons as reference trajectories. Start with a specified initial quantum state and an explicit charged species or a noncommuting gauge sector. Calculate the current, screening and scattering, including their energy cost. Test whether the computed particle distribution actually relaxes before the field stalls, without picking a switch time to obtain expansion. Repeat with an enlarged spectrum and measure anisotropic stress. Keep reservoir energy, a thermal distribution and later ordinary matter as separate outputs. Measure whether the electric spectrum and the cumulative cost of creation stay within the new bound.
