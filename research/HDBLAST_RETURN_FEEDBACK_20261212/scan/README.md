# Two ways to model a reflected pulse

We compare two versions of the same receiver. Both let all power missed by the field propagate back into the gap and keep unit friction on the wall. In **fixed input**, the receiver sees the same signed waveform in its own proper time as in the earlier calculation with no escaping radiation. The receiver's energy, gravity and outward radiation evolve, but they cannot change the prescribed incoming waveform. In **feedback**, the [outgoing solver](../coupled/) lets the returning energy alter both propagation and the donor's motion. The two donor oscillators still obey the same luminosity law on their own proper clock.

The original angles are $\theta_c$ and $\theta_o$. Use $\theta(f)=\theta_c+f(\theta_o-\theta_c)$ with initial displacement coordinates $(\cos\theta,\sin\theta)$. The initial proper energy, geometry and coupling function are fixed. Positive and negative $f$ specify different mixtures of vibrations. The sign of $f$ is unrelated to the sign of the shell's expansion rate.

## Predictions on the old grid

[The protocol and first version of the transport solver](https://github.com/maldonado-research/HDblast/commit/e7b40a4c137c38184f6901a8e24729fbfbac5575) were published after trying the two design cases and before computing the feedback outcomes for the other 15. The fixed-input outcomes were known throughout. We predicted the same classifications and earlier turn times for successful cases, measuring from the end of each pulse.

* Of the 15 further cases, ten turned and five failed in both calculations. The two original design cases also turned. All 12 turns occurred earlier under feedback, by 0.193% to 2.502% across the grid. This comparison is with the fixed-input **return** calculation. The original complete-retention model has different times.
* The largest change in a feedback turn time on the 17-point grid between 1,024 and 2,048 intervals was below 0.000051. The interval between adjacent grid points was 0.25 in $f$. These tests leave plenty of room between samples for different behavior.

## Looking for failures between grid points

On each side, start with neighboring successes and failures, then evaluate seven successive midpoints for each model. At each step replace the endpoint having the same outcome as the midpoint. The last two endpoints are 0.001953125 apart. This search finds examples on opposite sides of a change. It does not establish a unique critical mixture.

| Side | Fixed input turned | Fixed input fell back | Feedback turned | Feedback fell back |
| --- | ---: | ---: | ---: | ---: |
| Negative | −1.146484375 | −1.1484375 | −1.12109375 | −1.123046875 |
| Positive | 1.845703125 | 1.84765625 | 1.783203125 | 1.78515625 |

On each side choose the midpoint between the fixed-input success and feedback failure in this table. These two **exploratory** comparisons were selected to probe the gap. They are separate from the 17 predictions.

| Quantity | $f=-1.134765625$ | $f=1.8154296875$ |
| --- | ---: | ---: |
| Fixed input, energy received | 1.35054110 | 1.35052319 |
| Feedback, energy received | 1.35015877 | 1.34897518 |
| Relative change in received energy | −0.0283% | −0.1146% |
| Fixed input, time to shell turn after the last ray | 3.17901 | 3.21881 |
| Feedback, time to field reversal after the last ray | 0.018214 | 0.015883 |
| Feedback, displacement still needed to reach 0.0012 | 0.00000889 | 0.00001530 |

The fixed-input row describes a reversal of **shell contraction**. The feedback row describes a reversal of the **field's climb**. A failed climb ends that trial. Whether a later attempt can lead to expansion remains undecided. The energy differences alone cannot identify the cause since the shape and duration of the received pulse also change.

Both feedback examples have excess scalar energy at last light, about $5.79\times10^{-6}$ and $1.71\times10^{-6}$ above the barrier per unit volume. Dissipation during the remaining climb matters. The [separate null calculation](../rays/) checks the same cases using [a bound on the climb](../rays/edge.md).

## Reproduction details

The [program](check.py) reads the [previous mixture angles](../../HDBLAST_RESONANT_CAPTURE_20261212/scan/results.json). Fixed-input runs reconstruct the no-escape waveform in [the earlier solver](../../HDBLAST_RESONANT_CAPTURE_20261212/live/check.py), interpolate it with a cubic spline on 512 and 1,024 intervals for the grid and comparison cases, and use the finer one in the search. The coupled search uses 2,048 intervals. For the two exploratory examples the feedback calculation repeats at 4,096 and 8,192 intervals. The feedback shortfalls change by less than $1.1\times10^{-9}$ from the coarsest to the finest of these runs.

At the last ray we project the mass onto the receiver constraint and evolve the same post-pulse equations in both branches. The shell has to cross the field barrier, clear the shoulder and turn before elapsed time 25. The program records the first field reversal below the crest as failure. It stops with an error for an unresolved history. [All numerical results and search paths](results.json)
