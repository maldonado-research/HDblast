# Matching the integral or replaying the schedule?

[Study](README.md) · [Pressure cost](cost.py) · [Pressure integration](independent.md) · [Calculation](match.py)

The earlier [receiver rate example](../HDBLAST_LATE_RECEPTION_20261219/exposure.md) specified a limit of two per unit **receiver** time on the fraction of full power. Its mean flux from receiver age 3.671418026706 through 4.671418026706 was about 1.0568242627433 times the uninterrupted value. What pressure capability does a source need to give that reading?

The answer depends on the target. Replaying the old trajectory requires a peak surface pressure rate of approximately 1.57437641625 in emitter proper time. A different schedule reproduces the same mean flux with a peak rate of about **1.22039335213**, a reduction of **22.48%**. The second source follows a pressure constraint alone. It need not obey the old fractional rate bound.

| History | Peak absolute pressure rate | Opening fraction | Mean flux ratio | Closing density ratio |
|---|---:|---:|---:|---:|
| Earlier fraction-limited schedule | 1.57437642 | 0.988497 | 1.05682426 | 0.87540270 |
| Pressure schedule matching the mean | 1.22039335 | 0.989890 | 1.05682426 | 0.87537711 |
| Pressure schedule with the earlier peak rate | 1.57437642 | 0.990948 | 1.06147779 | 0.85996685 |

The same initial data, early emission history and exposure ages are used. Ratios compare with uninterrupted saturated emission. The pressure bound applies after the common cut. Both rates are above the required initial saturated decline of about 0.17837454. In the second row, the source turns upward at emitter age 0.60133178, on the ray reaching the receiver at age 3.08402965. For the last row the corresponding ages are 0.61059317 and 3.19035568. The last schedule increases the mean signal by another 0.46535 percentage points of the uninterrupted reference.

A measurement of the mean alone cannot identify the source demand or its history. The two matching schedules leave slightly different closing densities. The difference is only about 0.00256 percentage points of the reference density. No real instrument precision or physical mechanism for achieving these pressure changes is assumed.

Run **python3 -IB match.py** in this folder with SciPy. The program uses the [independent pressure evolution](independent.py), seeks a stationary switch at each rate and solves for the rate matching the earlier integral. Halving the maximum step changed the displayed quantities by less than $10^{-10}$. The earlier values can be checked in [cost.py](cost.py) and [the prior independent integration](../HDBLAST_LATE_RECEPTION_20261219/exposure_check.py). This comparison constructs a feasible match to numerical precision. By itself it does not prove a minimum required pressure rate or uniqueness of the matching history.
