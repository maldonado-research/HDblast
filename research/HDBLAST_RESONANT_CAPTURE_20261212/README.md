# Can a field on a contracting shell capture a pulse directly?

**In this model, yes, if the interaction weakens quickly enough.** A pulse drives a field on a closed shell representing the universe. A strong interaction lets the field absorb energy at the start. The same interaction drains the field as the pulse fades. In both reference cases a constant interaction strength rules out a turn from contraction to expansion. We derived a minimum change in strength, then tested a displacement-dependent response that works in both cases.

The [previous study](../HDBLAST_PARTICLE_INJECTION_20261212/) found that producing slow particles directly required careful control of the energy per incoming quantum. Here we test a different mechanism. A classical field receives the push directly. This bypasses the particle requirement in that model. The physical cost is a signed, coherent drive and a particular field response. Neither follows from gravity alone.

![The incoming and response amplitudes nearly coincide in the center case. Both design pulses and ten additional mixtures turn the shell outward. Five other mixtures fall back below the field barrier.](capture.png)

## A constraint on possible interactions

Call the incident amplitude $j$, the field speed $u$ and the coupling $b$. The assumed power going into the field from the interaction is

$$
2bju-b^2u^2=j^2-(j-bu)^2 .
$$

The maximum is the incoming power $j^2$. Missed power becomes radiation on the shell. A separate friction term also feeds radiation. Too much early radiation prevents the contraction from stopping, even though the total energy has stayed on the shell. The difference is pressure. Potential energy in the field exerts negative pressure, whereas radiation exerts positive pressure.

For each of the two calibrated launches, any regular first turn in this model requires $|b|>32$ somewhere early and $|b|<6.2$ at a later point **before the pulse ends**. In fact, bounds on weighted averages require a sustained drop. This excludes all constant and nondecreasing magnitudes, including values never tried in a simulation. These are necessary conditions under the stated gravity, matter and energy retention laws. They do not suffice to guarantee a turn.

The [derivation and exact arithmetic check](constant/) use bounds on the clock rates, energy and acceleration, without presuming that the field ever reaches the crest. The numerical inputs for the two donors are treated as exact decimals for the finite inequalities. The check does not certify the full trajectories.

## One response that works

The incoming signal rises linearly from zero. Matching the power perfectly at the start would require $b$ to diverge as $\phi^{-1/5}$ when the field displacement $\phi$ approaches zero from above. We regularized the expression and added a taper,

$$
b(\phi)=\frac{95\,(X^2+0.1^2)^{-1/10}}{1+(X/69)^2},\qquad X=10^6\phi.
$$

The response depends on the field's position. It uses no time schedule for the coupling or for an incident particle energy. The pulse itself comes from two excited donor oscillators with a specified emission interval. The scalar potential and damping come from the [storage model](../HDBLAST_PULSE_STORAGE_20261212/).

Both reference pulses informed the choice. The pilot used the clocks of earlier pair runs, neglected expansion in an ideal scalar energy estimate and explored several tapers. A [retrospective fit with the motion included](design/) recovered 95.31 and 68.57 before rounding. This agreement tests a design procedure. It does not identify a physical law that fixes the parameters.

| Quantity in model units | Center | Offset |
| --- | ---: | ---: |
| Energy received per unit solid angle | 1.350531 | 1.350525 |
| Prompt mismatch as a share of received energy | 0.2925% | 0.4100% |
| Friction over the same period | 0.8592% | 0.8552% |
| Potential share of shell material energy at last light | 84.87% | 84.80% |
| Time from last light to field crest | 0.009126 | 0.009393 |
| Time from last light to change from contraction to expansion | 3.63145 | 3.58337 |
| Minimum shell radius, starting from 4.7 | 4.59986 | 4.60083 |

The shell is still contracting when the field clears the barrier. Expansion starts later. The two reference trajectories continue through an accelerated era. By elapsed time 5,000 the radiation component accounts for about 99.997% of model material energy. Radiation here means a fluid with pressure one third of its density. The calculation supplies no temperature, particle abundances or evidence of thermal equilibrium.

[Equations and source-time integration](live/) · [Separate calculation on shared light rays](independent/)

## How often did the chosen response fail?

We [specified the test](https://github.com/maldonado-research/HDblast/commit/aae3ccc30df901ee14d62112b49e8a9bb80d6cfd) of 15 further source mixtures before running that grid. We expected all three mixtures between the two design angles to pass. **All three did.** Seven more outside that range turned outward and five fell back on the first climb. These trials reuse the same model, with no change to the receiver. They do not represent random samples or observations of the universe.

In 28 additional exploratory tests changing one receiver parameter at a time, 17 turned and 11 fell back. Diverting 0.9% of incoming power directly to radiation still allowed both launches to turn. At 1% the offset field fell back. At 1.2% both fell back. Loss to the surrounding space would be a different calculation.

A separate [energy estimate from the last ray](ascent.md) distinguished all 29 first-climb successes from the 16 failures across these 45 runs. Four failures had more scalar energy than the height of the barrier at the end of illumination. They lost enough energy during the remaining climb to reverse. A failed first climb leaves later attempts unresolved. [All mixtures and controls](scan/)

## What the model still needs

* **A physical wave and a boundary law.** The five-dimensional null flux sets the power. The sign is extra information taken from the donor. A [local example with two wave channels](mechanics.md) accounts for the transfer of power. It needs special directionality. A theory of the gravitating surface would have to derive the interaction and the fate of missed power.
* **Gravity with a realistic source.** A free radial massless scalar cannot give exactly the assumed nonzero null stress. On the prescribed geometry, [the waveform estimate](bulk.md) and [the nonlinear receiver bound](robustness/) show why the corresponding absorbing test field can still clear the barrier, conditional on numerical ranges. The conclusion stops at the end of the shoulder. The next test should evolve the returning wave, source recoil and metric together and measure the power retained on the shell.
* **Independent evidence.** [Related work](literature.md) motivates possible localized modes and the mathematics of pulse absorption. It supplies no measured coupling for HDblast. The calculations do not show how the donors formed, establish stability against spatial disturbances, derive hot matter or predict an observed sky signal. There is no observational significance level for this test.

## Reproduction

From this directory in the repository or in the archive, use Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8 for the figure. Choose a new or empty output directory.

~~~sh
python -I -B verify.py --output-dir /tmp/hdblast-capture
python -I -B figure.py --output /tmp/hdblast-capture/capture.png
~~~

The [verifier](verify.py) checks the [eight earlier inputs](inputs.sha256), stages the solvers, rebuilds all six numerical records, runs the rational check and compares physical quantities and classifications. The figure reads the checked-in tables. These are separate computations within one research project. Independent replication and peer review remain open.

[Archived edition](https://doi.org/10.5281/zenodo.25110959) · [Previous edition](https://doi.org/10.5281/zenodo.25110042)
