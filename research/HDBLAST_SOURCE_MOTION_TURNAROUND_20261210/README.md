# Can an outgoing source prepare a radiation-dominated expanding shell?

A light pulse can reach a contracting shell and still fail to reverse it. For a neutral five-dimensional model with an initially empty closed receiver at rest, we find that *every* ordinary dust source launched at rest or inward fails a necessary turnaround test, at every permitted launch radius. Choosing an **outward-moving** source changes the answer. Two explicit finite-pulse examples turn around and subsequently expand with ordinary radiation dominating the model expansion law **if** most of the arriving energy can first be stored with vacuum-like pressure and then converted into radiation. An initially empty harmonic scalar with a fixed mass fails to supply that storage at both tested endpoints. [Statement and proof of the obstruction](rest/README.md) · [Tests of a scalar reservoir](scalar/README.md) · [Working archive](https://doi.org/10.5281/zenodo.25061640)

![Radius before and after the turnaround in the compact and calibrated launches, and the later radiation share of the local material energy](turnaround.png)

Both curves use the same conversion rate within each run from first absorption onward. The left panel divides each receiver’s elapsed time by its time from the pulse tail to the minimum radius. The right uses dimensionless elapsed receiver time. Stored energy can dominate during expansion even while it decays, because expansion dilutes the radiation already present.

## What changed after the deep-source test?

In the earlier radius-2 setup, a stationary source storing 0.978115 units per copy could start no closer than radius 1.27713. First light was late by roughly a factor of 400 compared with the previous simulated triggering times. A stronger, general restriction now uses the remaining mass in each gap. For a tuned receiver initially empty and at rest, with radius $a_0$, the initial gap mass is $\mu_0=a_0^2$. For ordinary positive-energy source matter and nonnegative interior mass, the radiating-source equations impose $2\mu\ge a_0^2$ for any resting or inward-moving dust launch on the regular exterior. After first light the contracting radius $a$ is already below $a_0$. For a receiver satisfying the null energy condition, $\rho+p\ge0$, a turnaround would require $2\mu\le a^2$. The two inequalities cannot hold together. The derivation also gives a minimum outward speed conditional on the energy fraction emitted. The sufficient conditions behind this result matter if one changes the source material or the geometry. [Previous benchmark](../HDBLAST_DEEP_EMITTER_TRANSPORT_20261210/README.md) · [General mass bound and numerical controls](rest/README.md)

## Two permitted launches

The source and receiver start on the same static-time slice, with empty intervening space apart from its gravitational mass. Each source emits radial null radiation into the gap. The receiver absorbs it, initially assigning some to ordinary radiation and the rest to a component with pressure $p=-\rho$. A constant rate then converts that component into ordinary radiation from the moment it forms. The assumed energy transfer conserves the combined fluid energy locally, including pressure work. All numbers below use the model’s AdS and tension units.

| Quantity | Compact pulse | Calibrated source |
| --- | ---: | ---: |
| Initial receiver radius | 2 | 4.7 |
| Rest energy per emitter, per comoving solid angle | 0.272308 | 0.978115 |
| Initial outward speed relative to a static observer in the gap | 0.8324 c | 0.5454 c |
| Fraction of rest energy emitted toward the receiver | 90% | 50% |
| First light, receiver proper time | 0.001051 | 0.001001 |
| Fraction of captured power initially assigned to vacuum-like storage | 80% | 98% |
| Conversion rate on receiver clock | 0.05 | 0.012 |
| Minimum receiver radius with continuous conversion | 1.84762 | 4.60755 |
| Guaranteed further expansion in a radiation-dominated interval | >8.26 e-folds | >15.93 e-folds |

The second launch reuses the archived proper oscillator frequencies, couplings, energy, power history and sending fraction. It changes the receiver radius and the initial donor motion. Light arrives before the numerical time of the old radius-2 trigger. The example uses its own absorbing boundary, and its turnaround occurs much later, around receiver time **3.674**. A signed electromagnetic wave and a material response calculation would be needed to predict activation of the older trigger in this geometry. [Calibrated emission and controls](calibrated/README.md) · [Separate calculation using light-ray time](original_cross/README.md)

In the calibrated example at 1,500 time units after the pulse tail, **99.886%** of the local material energy is ordinary radiation. Writing its density as $r$, the computed $H^2$ is within 0.12% of $2r$, the term that describes low-density radiation expansion in these units. A bound on the remaining stored energy and curvature then ensures **at least another factor of 8.35 million in radius** during which $H^2$ stays within 1% of $2r$. This guarantee assumes the same matter law and zero later external power. Far later the model predicts a maximum radius and recollapse. [Continuous decay, numerical histories and proof](continuous/README.md) · [Independent evolution checks](decay_cross/README.md)

## Which parts could fail?

- **The matter law matters.** With all energy absorbed as ordinary radiation the receiver keeps contracting. With the calibrated launch and storage held fixed after emission, 95% assigned to vacuum-like storage allows a turnaround while 94% fails. In the compact example a prescribed rapid release just after a successful turnaround gives only 2.08% additional expansion once conversion is complete. The autonomous decay tests include faster rates that reverse the expansion early or leave the shell contracting. [Mixture and decay-rate tests](window/README.md) · [Short radiation phase and failed controls](moving/README.md) · [Independent finite-pulse solution](independent/README.md)
- **One simple physical store is excluded.** A single canonical scalar initially at the bottom of a fixed quadratic potential would need to oscillate rapidly enough to absorb the target potential energy during the measured pulse. At the measured compact and calibrated endpoints those same frequencies guarantee that the freely evolving scalar cannot produce a subsequent bounce with the remaining radiation. This result concerns those loading intervals and postpulse states. Time-dependent interactions, preloaded fields and other potentials pose different tests. [Loading-time and free-evolution bounds](scalar/README.md)
- **The initial motion and conversion remain inputs.** A source mechanism must account for the outward motion and for the large temporary negative pressure, then release energy into actual particles. A radiation fluid has a specified pressure and gravitational effect. Establishing a temperature and comparing with cosmological data require a particle model, thermalization and a physical scale. The established closed-brane turning solutions and interacting-vacuum equations provide precedents for the physics used here. The source preparation, obstructions and conditional histories are the HDblast tests. [Primary literature and project precedents](literature.md)

## Reproduce the results

In this study directory, run the commands below with a new or empty output directory. The verifier authenticates the historical input files, stages the calculation in isolation, rebuilds all numerical records and compares the two independent implementations and the positive and failed controls. The reference stack uses Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. The figure uses Matplotlib 3.10.8. [Verifier](verify.py) · [Input digests](inputs.sha256)

```sh
python -I -B verify.py --output-dir /tmp/hdblast-motion-replay
python -I -B figure.py --records /tmp/hdblast-motion-replay --output /tmp/hdblast-motion.png
```
