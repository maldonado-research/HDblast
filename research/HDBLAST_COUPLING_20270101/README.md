# Can a wall absorb a pulse that pushes it?

Ricardo Maldonado · HDblast · 1 January 2027 UTC · AI-assisted theoretical and numerical study

[Illustrated report](report.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/coupling/) · [Literature](sources.md) · [Previous edition](https://doi.org/10.5281/zenodo.25857764)

HDblast asks whether a pulse arriving from an extra dimension could initiate a hot radiation era. The [previous calculation](https://github.com/maldonado-research/HDblast/blob/23c7ddc689e03138950bdf55bbd9e502b4a18e25/research/HDBLAST_PULSE_SOURCE_20270101/source/README.md) assumed that a pulse could push a field on a closed, already expanding shell while depositing all its energy there.

**A fixed, passive, instantaneous reciprocal receiver cannot implement that force with zero bulk return.** Even assigning all 10.05 units of damping to the interaction, the full drive requires at least 98.02% direct return of power, rounded, in a test with the field held still. This bound concerns a specified class of interactions. It gives no measured reflection fraction for the universe.

## What can replace that assumption?

1. [Reciprocal bound](reciprocity.md). The proof includes two faces, interference and a construction attaining the bound. It separates reflection at rest from radiation caused by motion.
2. [Directional coupling](junction.md). A biased three-port junction realizes the force for arbitrary classical drives if the bath input stays quiet. Any wave arriving from the bath returns to the bulk.
3. [Programmed coupling](schedule.md). A receiver with reciprocal coefficients at each instant can match one known trajectory exactly. A [mechanical guide and a clock](guide.md) expose the cost of this design. A clock lag of .01 changes the force by 3.04% in relative RMS while returning only .0622% of the pulse energy in a prescribed-motion test.
4. [Finite response](response.md). Adding a spring to the directional model changes the longest accelerated interval from 63.70 e-folds to 60.56 at response time .01 and 45.47 at .05. The stationary source parameters and field potential are held fixed.
5. [Physical scales](scales.md). All 16 cold calibrations miss one or both illustrative benchmarks. Four histories pass both with a [spectator field](spectator.md) prepared at twice the expansion rate. At response time .00343, about 98.4% of that test variance comes from the assumed initial state. A single-mode squeezing example shows why deriving the state matters.
6. [Quantum uncertainty](../HDBLAST_STATE_TEST_20270101/README.md). All 32 classical finite-momentum cases violate the uncertainty bound if read as canonical quantum covariances. An explicit completely positive Gaussian alternative changes the inferred length and requires new noise sources. The four and seven passes in the classical tests remain sensitivity results.

These results leave the microscopic origin of the incoming wave, the bias or controller, thermalization and the coupled gravitational perturbations unresolved. They provide no observational evidence that a higher-dimensional event caused the Big Bang. A decisive next test is to derive the incoming state and the bath return together and propagate any nonzero return through the bulk with its gravitational effect.

## Reproduction

Run within this directory using Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. No external data are needed. The first three scripts use only the standard library.

    sha256sum -c SHA256SUMS
    python3 -IB reciprocity.py
    python3 -IB junction.py
    python3 -IB guide.py
    python3 -IB schedule.py
    python3 -IB experiment.py
    python3 -IB crosscheck.py
    python3 -IB spectator.py
    python3 -IB seed.py

[Clock tests](timing.csv), [27 trajectories](response.csv) and [48 calibrations](scales.csv) are checked against the programs. To regenerate tables, pass **--write** to schedule.py and experiment.py. The optional [report builder](report.py) uses Matplotlib 3.10.8 and overwrites report.pdf. The numerical checks use tolerances. Rendering can vary with fonts and platform.

[License](LICENSE) · Text and results under CC BY 4.0 · Code under MIT
