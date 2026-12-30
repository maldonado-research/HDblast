# Four close matches can conceal different matter

[Study](README.md) · [Radiation runs](runs.csv) · [Four-quantity fit](four.csv) · [Equations](evolution.md) · [Charge and impulse](charge.md)

**Question.** If we read out the expansion, recoil and energy at one instant, would they identify the type of pulse? The following numerical counterexample concerns finite accuracy. The pulse is either a coherent scalar field in the earlier calculation or massless particles in the new one. In both cases the spherical source and receiver respond to gravity in five dimensions. We replay three measured source functions in the particle calculation. These include the emitter's net luminosity, pressure ratio and internal charge rate. We allow a different material at the receiver.

## A controlled change of direction

With half the incident energy returned, the following results use 4,128 time steps, constant angle to the inward normal and receiver material with $p=\rho/3$ above tension. The first return is the leading edge in emitter time. The power at the very front vanishes. $y$ is proper radial velocity.

| Angle | First return | Final $y$ | Net deposit |
|---|---:|---:|---:|
| 0° | 0.222451 | −0.011379 | 0.149329 |
| 18.2° | 0.244730 | −0.003969 | 0.149243 |
| 25.8° | 0.271313 | +0.002891 | 0.149139 |
| 36.9° | 0.340670 | +0.013488 | 0.148953 |
| 45.6° | 0.439832 | +0.018150 | 0.148924 |
| 53.1° | Later or absent | +0.018509 | 0.149045 |
| 60° | Later or absent | +0.018509 | 0.149169 |

Compared with radial reflection, a 25.8° return delays the front by about 22%, changes the sign of the final velocity and reduces net deposition by just 0.127%. The normal pressure depends on direction. The rays also return with different energies and at different times. The two largest angles have not returned by the deadline.

## Two calibrations

Choose the fine scalar run with the direct drive disabled. Use its initial data and the same endpoint at emitter age 0.516. Set the fraction of energy returned to $f$ and vary the normal speed $\mu$ linearly in departure label $v$ over a chosen window, holding the endpoints outside. $v$ labels the outward light cone, so the clock to which the program is tied matters.

| Choice | Three fitted readings | Four fitted readings |
|---|---:|---:|
| $f$ | 0.88995847 | 0.88991623 |
| Initial $\mu$ | 0.82881154 | 0.82881340 |
| Final $\mu$ | 0.95934996 | 0.97808039 |
| Window | 0.060 to 0.140 | 0.050 to 0.095 |
| Surface $w=p/\rho$ | 1/3 fixed | 0.88040792 |

These windows were selected during exploration. An attempted step with the original window for the fourth match exceeded unit speed. That step says nothing about existence of a fit in that window. The four-reading comparison changes timing as well as the pressure law. Neither establishes uniqueness.

The [three-variable fit](run.py) starts at $(0.89,0.83,0.96)$ and the [four-variable fit](four.py) adds initial $w=0.95$. Use three and four Newton updates respectively at 2,064 time steps. Then keep the parameters fixed. The first three rows below were fitted in both experiments, the fourth only in the second. The last three are checks. Energies include both faces, charge one. Units follow the [evolution](evolution.md).

| Reading | Wave | Particles, three fitted | Particles, four fitted |
|---|---:|---:|---:|
| Receiver radius | 5.26660354 | 5.26660352 | 5.26660352 |
| Emitter velocity | 0.00515929 | 0.00515969 | 0.00515969 |
| Energy deposited | 0.03264982 | 0.03264981 | 0.03264981 |
| Energy retained | 0.01035431 | 0.02016521 | 0.01035430 |
| Receiver proper time | 1.877648 | 1.878418 | 1.879435 |
| Exterior mass parameter at receiver | 6.07106 | 5.96562 | 5.94630 |
| Charge retained | 0.00050778 | 0.00100294 | 0.00100332 |

The particle columns use 8,256 steps. The velocity discrepancy in the second fit is about 0.0077% and each of the other three fitted differences is below 0.0002%. At 16,512 steps the absolute differences in table order for these four quantities are $2.67\times10^{-8}$, $3.98\times10^{-7}$, $3.83\times10^{-9}$ and $1.70\times10^{-8}$. The differences need not vanish under refinement because the calibration used a fixed coarser grid. The wave targets themselves change with grid resolution. The quoted digits permit reproduction and do not represent physical precision.

## Why does this work?

The last ray to reach the emitter left at $v\simeq0.04806$, before either angle change. A later change to the reflection law can already affect the receiver while those particles remain in transit. In addition, increasing pressure changes how much deposited energy goes into expansion work. The [work inequality](storage.md) shows why pure radiation with nonnegative inflow cannot close the retained-energy gap just by redirecting the particles.

An independently calibrated clock, the gravitational mass or a known charge-transfer rule can distinguish these two fitted examples. The [charge budget](charge.md) tests an entire class of time-varying absorption programs. The [pressure test](pressure.md) uses a different set of measurements. Without such restrictions four close matches establish only that these summaries can look alike. The calculation does not supply an observed cosmic clock, a primordial power spectrum, or a unique microscopic explanation of a hot Big Bang.
