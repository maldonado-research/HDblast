# Do the two particles come back together?

Ricardo Maldonado · HDblast · 1 January 2027 UTC · AI-assisted theoretical and numerical study

[Illustrated report](report.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#decay) · [Reproduction and related work](checks.md) · [Previous edition](https://doi.org/10.5281/zenodo.25785318)

The HDblast hypothesis asks whether an event in a higher-dimensional space could have started the hot expansion of our universe. Here we test one part of that idea. When a pulse reaches the expanding shell that represents the receiving universe, **what could send some energy back at an angle while leaving some on the shell?**

A spherically symmetric pulse can excite a massive field on the shell. A quantum of that field can decay into two lighter particles that travel through the surrounding space. Their momenta parallel to the shell cancel. Both can head inward, even though one may take a much longer route home. A competing decay can produce radiation confined to the shell. This gives a specific alternative to prescribing the directions by hand.

## A test using the earliest returns

Count a pair as complete if both daughters reach the inner shell by a common deadline. They can arrive at different times. Among pairs with at least one arrival, **at most about 13.1374% are complete in the limit just after the first possible return** in this continuum model. A larger limiting fraction would challenge the model if its assumptions held. The bound applies to a tagged pair channel with no exactly radial component and a continuous range of angles. At later times, or with discrete angular modes on a finite sphere, the fraction can be higher.

One number leaves an ambiguity. Exactly two values of the wall parameter $h$ give a limiting fraction of 13%. They predict different mean energies per arriving daughter, 0.706240 and 0.706699 in units of the parent energy after correcting for the common radial redshift. The [inverse calculation](inference.md) proves that the two ideal measurements together determine any positive $h$ within this family. The small separation makes measurement error important.

## What happens over the pulse?

Here $h$ is the Robin boundary coefficient divided by the mass of the decaying particle. Increasing it suppresses shallow trajectories. At emitter age 0.516, with all pairs prepared over the same pulse, the calculation gives

| $h$ | Both arrive per million pairs | Both after shuffling partners | Complete among pairs with a hit | Decay rate relative to $h=0$ |
|---:|---:|---:|---:|---:|
| 0.1 | 5,700 | 3,789 | 24.41% | 50.99% |
| 1 | 14,848 | 11,405 | 40.22% | 0.564% |

The counts condition on successful production. At fixed coupling the larger parameter cuts the pair decay rate by a factor of about 90 relative to the smaller one. The [return calculation](arrival.md) compares the true joint angular distribution with independent draws at each departure. The particles travel on the same five-dimensional absorbing background. Their own gravity is neglected.

## What the mechanism requires

* [Spherical symmetry](symmetry.md) keeps the coherent radial response radial. A pair can carry opposite angular momenta. A finite sphere also allows a discrete radial channel.
* [The decay probability](decay.md) fixes a continuous distribution of angles in a flat patch. A zero boundary coefficient gives a divergent inverse-speed moment in the steady kinetic description. Every positive coefficient regularizes it.
* [The driven wall](resonance.md) can split a steady resonant input equally between bulk pairs and confined radiation at a specific tuning. For a pulse of finite duration starting with an empty mode, even the optimal envelope needs at least 58.53 energy lifetimes to keep elastic reflection below 1% at that tuning.

These are separate controlled calculations. The return table prescribes the history of pair production. A physical prediction of deposited heat needs the incoming wave's phase and frequency, the shell's response, the gravity of the emitted particles and a process that brings the confined radiation to thermal equilibrium. The next test is to evolve these together and check the radiation density and perturbations against cosmological constraints. These results supply no observational evidence that a blast caused the Big Bang.

[Code and data license](LICENSE)
