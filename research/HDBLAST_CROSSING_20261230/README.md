# What does the first return tell us about the blast?

Ricardo Maldonado · HDblast · 30 December 2026 UTC · AI-assisted theoretical and numerical study

[Illustrated report](report.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#crosscones) · [Reproduction and sources](checks.md) · [Previous edition](https://doi.org/10.5281/zenodo.25783906)

**Two ways of reflecting the same pulse can agree on the local stress per unit incident intensity and the first possible return time, yet send the emitter in opposite directions.** In a five-dimensional simulation, the amount of energy arriving just behind the leading edge tells these examples apart.

An inner shell emits radial light. An expanding outer shell reflects half of its incident power into two or three directions, each spread uniformly around the normal. The particles travel at light speed. They pass through one another and influence one another through gravity. Light that hits the inner shell pushes it inward and is sent out again. The source program, initial data and shell materials are identical within each comparison.

## Two tests of what can be inferred

First hold fixed the amount reflected, the mean inward speed and the mean reciprocal speed, all weighted by reflected power. That fixes all components of the incident plus newly reflected stress at **a given intensity**. The actual intensity and shell histories remain free to evolve. Next match even the angular contribution to the leading clock difference and the time of the first return. The three-direction laws C and D achieve both extra matches.

| Law | Directions | First possible return | Absorbed energy | Final emitter velocity |
|---|---:|---:|---:|---:|
| A | 2 | 0.222451 | 0.14929508 | −0.00401184 |
| B | 2 | 0.271313 | 0.14915073 | +0.00344329 |
| C | 3 | 0.222451 | 0.14921670 | −0.00110736 |
| D | 3 | 0.222451 | 0.14916607 | +0.00125142 |

The table uses [8,256 steps](extra.csv), the fine source with direct drive off and a deadline of 0.516 in emitter proper time. Negative velocity means inward. Energy is the total deposited per unit solid angle on both faces before expansion work. All quantities use the anti-de Sitter length as the length unit. The first ray starts with zero power.

* **A and B differ before the return.** At emitter age 0.2 the receiver clock rate in A exceeds B by 0.00004827. The [clock calculation](clock.md) derives which angular moment first distinguishes them. Across nine related source tables A and B consistently differ in velocity by about 0.00746. The sign reversal holds with the drive off or centered. The offset drive sends both outward.
* **C and D differ in how much energy comes back early.** They agree in the leading clock term. Their full clocks differ. C sends about 65.2% of the reflected power straight back, D about 49.3%. At age 0.300 the emitter has received 32.35% more in C. The [inverse problem](inverse.md) shows how an ideal measurement of that fraction, combined with three moments, recovers the remaining speeds and shares if at most two directions remain.

## Why the gravitational calculation matters

The [equations](evolution.md) predict a specific positive mass error if the gravitational interaction between directions is dropped while retaining the radial constraints. In the finest diagnostic run the predicted error is 0.000155865 and the measured error is 0.000155855. A total radial momentum check passes in both the correct and deliberately incomplete calculations.

Two further results have separate assumptions. The [first signal](opening.md) relates how fast the returning energy grows to the concentration of particles near the fastest direction. The [recapture bound](recapture.md) shows when repeated encounters with the expanding outer shell cannot erase an earlier energy deficit. The latter is a conditional inequality. The numerical solver stops if it encounters recapture.

## Consequence for HDblast

These examples limit what a proposed blast mechanism can infer from reduced measurements. A match to the pressure and arrival time can miss a reversal of motion. A useful next prediction is the time profile of the energy transferred into the receiving universe under a reflection law derived from microscopic dynamics. The current reflection laws were chosen to test identifiability. No cosmological observation enters, and this calculation does not establish what initiated the Big Bang.

See [assumptions, related work and checks](checks.md) and the [license](LICENSE).
