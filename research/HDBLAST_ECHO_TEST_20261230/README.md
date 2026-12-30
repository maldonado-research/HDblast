# Can echoes distinguish a wave from particles?

Ricardo Maldonado · HDblast · 30 December 2026 UTC

[Illustrated report](report.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#echo-test) · [Reproduction and sources](checks.md) · [Previous edition](https://doi.org/10.5281/zenodo.25776799)

A higher-dimensional trigger would have to leave identifiable evidence and supply matter that can approach thermal equilibrium. This study tests those two requirements separately. The measurements are simulated. We use an expanding, round, self-gravitating shell between identical regions of five-dimensional spacetime. The results depend on the assumed gravity and matter models.

## A way to read the pressure along the shell

The [previous wave](../HDBLAST_SUPPLY_20261230/stress.md) has the same energy, radial pressure and flux as an appropriate mixture of particles at each sampled event. Its pressures along the shell differ. Adding all four principal pressures along the chosen spatial axes in the wall frame and subtracting the energy density gives the bulk stress trace $L$. It is positive in the comparison interval. Nonnegative mixtures of free massive or massless particles have $L\le0$.

Light travel times alone leave a precise ambiguity. We can change the metric away from the wall while preserving the wall motion, all null paths and the return times from fixed events. The trace can become zero. **Two freely falling massive probes break that ambiguity in a short-time limit.** Launch both into the gap at the same normal speed. Give one a transverse speed as well. The change of their trajectories relative to a reference calculated from the wall reveals the missing curvature components. The [derivation](witness.md) uses only calibrated initial velocities, the history of the wall and spherical flashes with timed scattering. The model does not yet provide such instruments.

| Finer grid, centered drive | Wave trace | Estimate from echoes | Relative error |
|---|---:|---:|---:|
| Radius 4 | 0.004133 | 0.004118 | 0.36% |
| Radius 4.375 | 0.002520 | 0.002516 | 0.16% |
| Radius 4.75 | 0.001431 | 0.001427 | 0.27% |

**An important failure appeared when we changed the test.** At radius 4.125, errors reached 34% of the wave trace. In one coarse-grid control, a stress tensor compatible locally with massive particles gave a positive estimate of +0.000249 when the input was −0.000727. The method can give the wrong answer at finite resolution. A shorter observation window reduced the bias and raised sensitivity to clock errors. [Numerical study](experiment.md) · [Primary estimates](inference.csv) · [Massive controls](massive.csv) · [Free and held mirrors](primal.md)

## Can the field become thermal?

The [15 released states](../HDBLAST_SUPPLY_20261230/results.csv) in the modeled runs have sufficient stored energy to complete the specified switching process. The simulations include four frequency levels, a total of 30 oscillators and a quantum source called the pump.

* **Global test.** Compare the entire field to the free Gibbs state with the same mean energy. Even if arbitrary interactions are allowed in the initially pure pump and field system, the pump can support at most 63 or 79 independent field states. Getting within 0.10 in trace distance would require at least 190,588 in the easiest of the 15 comparisons. The computed lower bound on trace distance exceeds 0.729 in every case. This depends on the finite pump. [Rank and entropy](thermal.md) · [Table](thermal.csv)
* **One oscillator.** Local equilibrium can occur even when the whole field is far from equilibrium. The lowest oscillator starts with zero probability of an odd count. At unit coupling, an isolated forward and inverse conversion and a full resonant quartic model both fall short of the required odd probability by more than ten percentage points relative to equilibrium, in every run. The bounds allow all remaining expansion time under the specified continuation. They do not cover a general interacting theory. [Collision calculation](collision.md) · [Table](collision.csv)

A positive trace would rule out a particular source class. Other fields, interacting matter or changes to the gravity equations could also explain it. There is no inference here that a bulk event occurred in our Universe. The next priorities are a test with an independently evolved particle distribution, a calibrated error budget through the rapid pressure variation, and a matter sector that lets additional degrees of freedom exchange energy while contributing to the shell stress.

[License](LICENSE) · Theoretical and numerical work developed with AI assistance.
