# Does a stronger launch put more energy into particles on the shell?

Increasing the amplitude of one incoming model wave by **0.1%** made charged particles appear later, on a larger shell. Once they formed, an average particle gained more energy. At the same age after formation the larger shell contained **about 31 times fewer particles per unit volume**. In the finest run their local kinetic energy density was **13.2%** of the original value. Most of their motion lay along one axis. These results quantify a difficulty for producing a dense, hot gas from this particular pulse. [Preceding study of first formation](../HDBLAST_AXIAL_ENERGY_ORIGIN_20261202/) · [Zenodo archive](https://doi.org/10.5281/zenodo.24754450)

![At equal ages after particle formation the original launch supplies more kinetic energy per unit volume. In the stronger launch, one direction accounts for nearly all of the endpoint particle pressure.](particles-after-formation.png)

## What changed in the two runs?

The incoming pulse is a specified wave emitted at an outer boundary in the model's extra dimension. It can travel through the surrounding space, reach the pre-existing shell and exchange energy with fields there. The shell represents the three-dimensional space of the modeled universe. The code specifies the source waveform in the emitter's own clock. Its astrophysical origin remains open.

For each of the two launch strengths we solved for the expanding shell, its scalar field, its charged fluid and the incoming wave history. We followed individual positive and negative particles from their simulated births, including collisions and their electric current. That current feeds back on the local electromagnetic field. The kinetic calculation uses the radius, births and incoming waves from the corresponding fluid run. The surrounding spacetime does not yet respond to the individual particle distribution. The small transverse sources keep their original timing in the emitter's frame, so one that arrived around the original births was emitted well before the delayed births. This tests the combined consequences of changing the launch. [Six source and shell integrations](parent/) · [Particle solver and controls](particles/)

Both histories run for **0.798375 shell proper-time units** after their respective formation markers. Numerical values use the original model units. The table uses the finest radial grid, 16,384 representative charged tracks, and 4,096 time steps for the particle fields. Each track represents a share of the modeled particle population. Their integration weights, the shell volume and the physical number density all enter the energy comparison.

| Measured quantity | Original launch | 0.1% stronger launch |
|---|---:|---:|
| Shell time of first formation | 6.2499 | 9.9634 |
| Radius at comparison | 12.742 | 39.949 |
| Rest mass per unit physical volume | 6.294 × 10⁻⁷ | 2.007 × 10⁻⁸ |
| Mean particle energy in units of its rest energy | 30,218 | 125,345 |
| Kinetic energy per unit angular volume on the shell | 39.34 | 160.39 |
| Kinetic energy per unit physical volume | 0.019018 | 0.002516 |
| Fraction of tracks that collided at least once | 91.1% | 8.8% |
| Largest principal pressure / energy in the gas energy frame | 78.39% | 99.87% |

For identical rest masses the local kinetic density is $\rho_{\rm rest}(\langle\gamma\rangle-1)$, where $\gamma$ is a particle’s energy divided by its rest energy. Multiplying **0.03189** times **4.148** reproduces the final density ratio. The stronger launch produces only 1.72% less total daughter rest per unit angular volume, but the radius at comparison is 3.14 times larger and volume scales as its cube. On the native, double and quadruple radial grids the stronger/original local kinetic density ratios are 18.9%, 13.8% and 13.2%. Comparing the histories after equal fractional increases in radius also gives less kinetic energy per unit volume in the stronger launch. On the finest grid its density is 5.4%, 9.1% and 12.1% of the original at radius increases of 10%, 15% and 20%. [Particle and resolution results](particles/results.json) · [Matched radius comparisons](frame/results.json)

## Could different collisions make up the shortfall?

On the finest stronger-launch history, the largest local kinetic energy density allowed by the energy budget **anywhere in this interval is at most 0.003346**. The original particles reach **0.019018 at the endpoint**, more than 5.68 times as much. The bound uses the available field and birth energy, the amount of charge available to carry current, the speed limit of the particles, and the energy the shell's field must radiate away. It allows arbitrary elastic redistribution of particle momenta with fixed particle weights. The original endpoint exceeds the bound on each of the three radial grids. The quantitative ceiling is evaluated on the specified interpolated histories in floating point. A different source, more charged matter, an additional energy channel or changes to the shell's motion would require a new bound. [Derivation, resolution table and implementation](budget/)

## How much resembles a single isotropic gas?

A hot gas in equilibrium has the same pressure in all directions in its own rest frame. At the stronger-launch endpoint one principal pressure accounts for **99.87%** of the measured particle energy, while the others each account for less than 0.08%. The positive and negative charges acquire oppositely directed momenta. More than 99.7% of their wall-frame kinetic energy is the minimum required to carry the two measured charge-group mean momenta. This measure of collective motion is frame dependent. [Charge-resolved measurements](particles/)

We also asked a different question. Could one isotropic particle component, traveling at any bulk velocity, account for almost all the energy in the measured stress tensor? A bound using the three principal pressures requires **at least 49.97%** of the stronger-launch particle energy to be carried by a residual component. If the isotropic component must share the total gas energy frame, the minimum rises to **99.83%**. The corresponding original-launch bounds are 42.13% and 67.89%. These are lower bounds for the measured stresses, with particle rest energy included. Any proposed isotropic component still needs its own microscopic distribution and energy supply. The test assigns no temperature to either population. [Proof, equality example and numerical frame checks](frame/)

A November 2026 preprint on an expanding relativistic gas illustrates why a few accurately reproduced pressure moments can coexist with substantial differences in the underlying particle distribution. Plasma kinetic research also distinguishes electric-field work on flows from internal-energy gain and entropy production. Those studies motivate the diagnostics. Their collision rates and geometries differ from this shell model. Maldonado’s DMDE study tests source-on/source-off controls. His AntiMatter study uses energy bounds to identify which processes could supply enough energy. [de Brito and Denicol](https://arxiv.org/abs/2611.27332) · [Pezzi et al.](https://doi.org/10.1063/1.5100125) · [DMDE archive](https://doi.org/10.5281/zenodo.22399940) · [AntiMatter archive](https://doi.org/10.5281/zenodo.22400470)

## Scope and reproduction

These are 30 numerical particle runs on six shell histories. Same-source controls include particle sample, time step, collision seed and collisionless cases. The five nominal collisional controls reproduce the archived pulse-memory results. The model assumes a pre-existing shell, a prescribed source and scalar potential, a particular charged-particle production law, and a particular elastic interaction in the sampled simulations. The lower local density remains a constraint on these histories even when the elastic angular redistribution is left free. This work supplies a theoretical test for a mechanism. An astronomical significance level requires a specific observable and a comparison with data and competing models.

The next physical question is whether feeding the distribution's outgoing waves back through the extra dimension and its stress back into the shell motion changes the timing, density or energy ceiling appreciably. The present measurements specify what that calculation must recover when this feedback is turned off.

From this directory in the HDblast repository, run the following with Python, a C++17 compiler and a new or empty output path. The numerical workflow uses NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0. The optional figure uses Matplotlib. The replay checks the pinned inherited inputs, repeats the six source histories and 30 particle runs, and regenerates four numerical records. [Run script](study.py) · [Input checksums](parent-inputs.sha256) · [Figure script](figure.py)

```sh
python -I -B study.py --verify --jobs 2 --output-dir /tmp/hdblast-postbirth-replay
```
