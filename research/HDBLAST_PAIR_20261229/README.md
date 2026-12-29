# Can a pulse excite a quantum pump without moving its center?

Ricardo Maldonado · HDblast · 29 December 2026

[Four-page report](pair.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#pair) · [Equations](model.md) · [Reproduction and literature](checks.md) · [Previous study](../HDBLAST_PUMP_20261229/README.md)

**Yes, in this finite model.** A wave reaching an expanding shell briefly stiffens the potential of a homogeneous scalar field called the pump. Even if the potential stays centered, a quantum ground state has a spread in position. The wave can do work on that spread. In a coupled example the pump gains energy and becomes *less* entangled with the second field. A randomly driven isolated pump cannot reproduce that change from the same reduced state.

## What changed in the calculation?

The [previous energy bound](../HDBLAST_PUMP_20261229/quantum.md) raised a problem with taking the field produced by a classical pump and assuming the exact same pure state could be made by a quantum pump. Here the pump and the field evolve **together from their interacting ground state**. The five-dimensional wave and the self-gravitating shell evolve classically and respond to the quantum expectation values. The joint ground is pure. Its two parts can already be mixed. The drive itself comes from the incoming wave.

We solved smaller systems to compare the two launch prescriptions at matched cutoffs. One level contains one real field oscillator. Two levels contain five. The earlier high-cutoff bound involved many more levels. These runs do not resolve the limit as the cutoff increases.

## Where did the energy go?

Source B, coupling 10, shell radius 2 to 4. Entries are conformal oscillator energies above the respective starting points. The field contribution includes the interaction and its specified subtraction. The percentage is the change in that contribution divided by the energy added to the pump and field combined.

| Drive | Levels | Pump | Total added | Field change | Field share |
|---|---:|---|---:|---:|---:|
| Centered | 1 or 2 | Classical | 0 | 0 | Undefined |
| Centered | 1 | Quantum | 0.27391 | 0.03383 | 12.35% |
| Centered | 2 | Quantum | 0.30313 | 0.08810 | 29.06% |
| Offset | 1 | Classical | 3.11820 | 3.01238 | 96.61% |
| Offset | 1 | Quantum | 3.59116 | 0.11508 | 3.20% |
| Offset | 2 | Classical | 3.08318 | 2.03633 | 66.05% |
| Offset | 2 | Quantum | 3.57566 | 0.56395 | 15.77% |

[Quantum results](results.csv) use the base and wide grids. [Classical pump controls](mean.csv) use the earlier free field vacuum. Both the initial correlations and the dynamics change. These percentages cannot be interpreted as a fraction of the original blast or as a free particle yield.

* **Most of the centered excitation needs no second field.** At zero coupling the centered quantum pump alone takes up 0.26149. A [spring calculation](limits.md) reproduces it. The excess over that control depends on the coupling and cutoff.
* **Expansion supplies the net work in all 40 quantum runs.** In the centered five-oscillator example, proper expansion work is +0.124716 and net transfer from the wave is −0.048934, leaving +0.075782. Multiply by the gravitational weight $10^{-4}$ per solid angle. The momentary flow into the pair is essential even though the wave gets more back.
* **Turning off the coupling changes the question.** After a hypothetical sudden switch, the free field energy in this same case falls by 1.837 relative to switching the unexcited ground. The positive interacting change and negative free change coexist because the switch cost also changes. See the [work accounting](thermal.md).

## Two ways to test the mechanism

1. **Test the pump.** With five field oscillators and zero offset, pump purity rises from 0.79395 to 0.87401. The [closest random mixture of isolated pump evolutions](mixing.md) misses by 0.04807 in trace distance. The offset case has no such separation at numerical precision. Under the narrower assumption of a linear spring with the same time and integrated strength, [fluctuation bounds](limits.md) also constrain the offset experiment. An environment or information correlated with preparation could change these tests.
2. **Test the field.** In the five-oscillator offset case a [parity bound](independent.md) places the field at least 0.1960 in trace distance from any Gaussian state using the numerical spectrum. Even after allowing any unitary on the whole field, a [separate test](thermal.md) leaves at least 0.1011 from every free Gibbs state. The latter grants arbitrary work and allows the temperature to vary. This is a global constraint. It permits approximate thermal behavior in a subsystem.

A [detector with losses](loss.md) can still distinguish these five oscillators from independent thermal modes in a calibrated example. At 95% efficiency, counting all five modes after the switch in 158 independent preparations suffices for both classification errors below 5%. The design allows 1% true odd outcomes and independent Poisson background up to 0.1 count per trial. It assumes a free energy band covering the three numerical grids. This is a laboratory thought experiment.

## What remains open

This is a controlled example of energy exchange and correlations in a proposed model. There is no observational evidence here for a higher-dimensional origin of our Universe. No charged plasma, kinetic equilibrium, covariant renormalization or observational signature has been demonstrated.

The next priority is **a larger cutoff with a local detector**. Add the nine real modes of the third level. Refine their radial basis separately and require stable work and spectral errors. Compare a weak probe during a smooth release to a ground-only control with the same release. Record the external work. A probe that responds only to switching would defeat a particle-production interpretation. The global parity obstruction by itself cannot decide this local question.
