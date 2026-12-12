# Can an incoming pulse make the particles that reverse contraction?

The [previous simulation](https://doi.org/10.5281/zenodo.25109597) assumed that the pulse created slow particles on a contracting shell. As their mass fell, they transferred energy into a field. Its potential energy helped reverse the contraction. This study asks whether the incoming quanta can produce the right particles in the first place.

**A source restricted to 23 or fewer fixed energies fails in both test cases.** This holds even if the source can switch among those energies at will. If the field also has to climb its specified energy barrier by the time the shell turns, the exclusion extends to **37 or fewer**. A carefully adjusted, continuously varying energy does produce a turn in the simulation. The source physics that could generate such a pulse remains unknown.

## Why the energy per quantum matters

Two equal quanta hit the shell from opposite sides. In the model they can produce two particles of equal mass. Below threshold there is too little energy to make them. Far above threshold the particles move fast. The energy tied up in that motion cannot all go into the field as the particles lose mass. The changing mass and the motion of the source and shell make the useful range move during the pulse.

The bound uses only the early part of each simulated emission, through donor time 0.0014. It counts energy that must remain in particle motion or radiation. Integrating the shell's acceleration gives a limit on how much of this energy is compatible with stopping the contraction. The field barrier imposes a second limit. All figures below are in model units per unit solid angle, with the lower bounds rounded down.

| Required outcome | Fixed energies allowed in the test | Center minimum cost bound | Offset minimum cost bound | Maximum budget |
| --- | ---: | ---: | ---: | ---: |
| First turn toward expansion | Up to 23 | 0.10665 | 0.09328 | Less than 0.092 |
| Reach the crest by the first turn | Up to 37 | 0.06399 | 0.05312 | 0.05294973 |

The calculation considers all placements of these energies. It leaves open whether any larger finite number works. The [derivation and numerical optimization](obstruction/README.md) allow the shell to respond to the particles. They assume direct equal-energy collisions, no other products, conserved comoving momentum until decay, complete absorption and no loss of radiation from the shell. The result is conditional on the source history, geometry, field laws and numerical enclosures. Colliding quanta of unequal energy, cascades and energy escaping the shell call for new calculations.

## A pulse that passes the test

For comparison, hold the earlier cold trajectories fixed and ask which rays could produce particles below a selected comoving momentum. At a cutoff of 0.010, even the best fixed line covers less than 0.34% of the received energy. A choice between two lines with a four-to-one energy ratio gives the same ceiling to this precision. If the energy can be chosen anywhere within that band separately for each ray, the compatible share can exceed 99.998%. The original [endpoint mismatch](https://github.com/maldonado-research/HDblast/issues/157#issuecomment-7641442118) can therefore affect very little power. This [fixed-trajectory test](bounds/README.md) measures kinematic access. It gives no probability of creating a particle.

Now evolve the shell, particles and field together. Choose the emitted energy to produce a specified comoving momentum whenever that energy falls inside the band. Otherwise put the arriving energy into radiation. At an initial mass to minimum source energy ratio of 4.18 and momentum parameter 0.005, both simulated shells turn near radius 4.601. Two integrations using different clocks agree on all 12 first-ascent outcomes. Six cases turn outward and six fields reverse below the barrier on their first attempt. [Source-clock calculation](live/README.md) · [Null-clock calculation](independent/README.md)

The conversion efficiency is demanding. With one exponential conversion law, a central trial sending 99.1811% of the energy into particles falls short. A nearby trial sending 99.1853% reaches the crest and turns. A second law in which both incident populations are depleted requires a much larger interaction strength. These are [specific trials](rate/README.md), with no measured rate for the hypothesized process.

## A source that follows instructions set before launch

![A programmed pulse and the field response at two small energy offsets](injection.png)

Finally, prescribe the successful energy schedule in advance. Keep the power fixed and vary the calibration of each quantum's energy. A downward shift of 20 parts per million prevents pair formation throughout the programmed interval in both runs. A 70-part-per-million upward shift still lets the field reach the crest. At 80 parts per million it falls back on its first climb. These [sensitivity tests](detune/README.md) follow the particles born at different times, each with its own momentum. They stop at the first crest or reversal. The selected offsets illustrate the sensitivity of this particular schedule.

## What remains open

The oscillator power alone does not predict the energy spectrum, its precision or its conversion efficiency. A useful next test is a specified local interaction driven by an emitted wave packet with finite bandwidth, with the incoming power, unconverted energy, particle momenta and radiation all accounted for. A trapped mode that can transfer energy to matter or escape into the surrounding space offers a competing mechanism. [Primary literature and related calculations](literature.md) · [Fixed coherent line and finite pulse length](bandwidth.md)

These results concern a homogeneous model. They leave the microscopic source, spatial stability, thermalization and comparison with observations unresolved. The calculation provides no observational evidence for a higher-dimensional origin of the Big Bang.

## Repeat the calculation

From this study directory, run the commands below with a new or empty output directory. The [verifier](verify.py) authenticates [eight inputs](inputs.sha256), stages a clean calculation, regenerates six records, compares the clocks and checks the fixed-energy bounds with a reverse optimization. The figure reruns the central source and three programmed trials. The reference stack uses Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8 for the figure.

~~~sh
python -I -B verify.py --output-dir /tmp/hdblast-injection
python -I -B figure.py --output /tmp/hdblast-injection/injection.png
~~~

[Zenodo edition](https://doi.org/10.5281/zenodo.25110042) · [Repository](https://github.com/maldonado-research/HDblast) · [Project page](https://maldonado-research.github.io/HDblast/)
