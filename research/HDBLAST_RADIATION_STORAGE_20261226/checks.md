# Verification and physical scope

[Overview](README.md) · [Analytic bounds](budget/budget.md) · [Numerical methods](sim/README.md) · [Second solver](retarded/README.md)

Run the checks from this study directory in the repository or the cumulative archive. Keep the earlier steering study in its sibling directory. Both solvers check the original source file hash before compiling temporary variants. Use Python 3.12, assertions enabled, and a C++17 g++ compiler for transport.

    sha256sum -c SHA256SUMS
    python3 -IB budget/budget.py
    python3 -IB spectral.py
    python3 -IB obstruction/witness.py
    python3 -IB obstruction/obstruction.py
    python3 -IB sim/check.py
    python3 -IB retarded/retarded.py --tables
    python3 -IB retarded/scan.py --tables

These commands verify the saved tables, compare solvers, check the original zero-storage values and recompute the source inequalities, angular tracking bounds and minimum removal estimates. To recompile and repeat the simulations, run

    python3 -IB sim/check.py --full
    python3 -IB sim/check.py --refine
    python3 -IB retarded/retarded.py --full
    python3 -IB retarded/scan.py --full

The source-label calculation can take several minutes. The retarded programs run only the coarser mesh when called without arguments. The following two optional commands require NumPy and SciPy for the first, and Matplotlib 3.10.8 for the second. The second rebuilds the four-page report in place. Font versions can affect the PDF bytes.

    python3 -IB budget/near.py
    python3 -IB brief/build.py

## What the calculations leave out

* The initial source is stationary in an otherwise empty annulus, with a prearranged thermal state and an internal reserve. The reservoir exchanges energy and momentum inside that layer. Its tangential stress and its ability to retain the direction of an escaping packet are independent material assumptions. The balance law alone does not build a device with both properties.
* The branches are causal, positive intensity responses at fixed packet frequency. Preparation at the inlet still uses exact instantaneous control of occupation. A sharp frequency partition applied to time-dependent signals would itself require a response model. The theory allows unused thermal power to return locally and omits carrier conversion, energy exchange with switching electronics or mechanical supports, and radiation returning through the exterior.
* The proxy observable is incident energy per area in a specified interval on a perfectly absorbing shell. There is no derived conversion to measured cosmic microwave background or gravitational wave data. A thermal source does not imply that material at the receiver has thermalized.

## Relevant primary literature

[Zhu et al., Applied Physics Letters 102, 103104 (2013)](https://doi.org/10.1063/1.4794981) distinguish internal and external decay of a thermal emitter. [Huang et al., arXiv:2209.03951](https://arxiv.org/html/2209.03951v1) treat coupling between multiple resonances. Independent intensity reservoirs here are a restricted assumption. The present lifetimes are energy decay times. A field amplitude decay constant cannot be substituted directly.

[Coral et al., arXiv:2608.03621v1](https://arxiv.org/html/2608.03621v1) report infrared emissivity experiments and simulations involving conversion of guided modes into radiation. [Sustaeta-Osuna et al., arXiv:2607.22340v1](https://arxiv.org/html/2607.22340v1) develop a dispersive and dissipative theory of temporal modulation. These studies motivate resolving angular conversion, frequency mixing and work in the next source model. Their systems are electromagnetic. They supply no quantitative validation of the five-dimensional scalar model or of the chosen material constants.
