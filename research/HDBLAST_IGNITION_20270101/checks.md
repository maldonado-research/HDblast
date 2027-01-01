# Verification and research context

[Study](README.md) · [Model](model.md) · [License](LICENSE)

## Reproduce the numbers

Use a shell in this directory with Python 3.12 and assertions enabled. The first five scripts use only the standard library. The sixth is an independent check using SciPy 1.17.0 with NumPy 2.3.5.

    sha256sum -c SHA256SUMS
    python3 -IB ceiling.py
    python3 -IB climb.py
    python3 -IB tail.py
    python3 -IB ruler.py
    python3 -IB scan.py
    python3 -IB audit.py

Run without options to check saved data. To regenerate in a separate copy use --write on climb.py, ruler.py and scan.py in that order. Regeneration may change final digits. The manifest refers to the distributed files.

- [ceiling.py](ceiling.py) checks selected identities and limiting histories. The [proof](ceiling.md) supplies the continuous result.
- [climb.py](climb.py) integrates in proper time using classical fourth-order Runge–Kutta, splitting at shutoff. At resolution $s$ it takes $200s$ pulse steps and then steps of $0.002/s$, bisecting events within steps. The largest sampled absolute constraint residual for $s=1,2,4$ was respectively $2.83\times10^{-10}$, $1.89\times10^{-11}$ and $1.22\times10^{-12}$. The corresponding first exit values of $N$ were 64.597837373, 64.597837137 and 64.597837121. The late $H$ is more sensitive to drift. The [separate calculation](audit.md) enforces the constraint throughout.
- [events.csv](events.csv) and [path.csv](path.csv) use $s=4$. Columns give proper time, log radius ratio, expansion rate, field, velocity, radiation, mass per side, surface density, nonconstant expansion budget, acceleration divided by radius, curvature magnitude and $2r/E$. Path samples are sparse after exit. Do not infer oscillation extrema by interpolating this table. [sweep.csv](sweep.csv) uses $s=1$ and stops on first exit, stall or first invalid negative mass sample. A deficit records a rejection, with the negative value illustrating the overspend at a grid point.
- [tail.py](tail.py) checks strict sufficient inequalities at the cut and constants in the [continuation argument](tail.md).
- [ruler.py](ruler.py) uses the trajectory, with a second resolution for interpolation, derivatives and the noise integral. [scan.py](scan.py) repeats integrations at $s=2$ and $s=1$ for the [selected cases](scan.md). The reported scan uses the finer run. Comparisons test sensitivity to resolution and leave model uncertainty open.

## What informed this test

The [earlier evolving scalar](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_SHELL_SPECTRUM_20261214/dynamic.md) obtained roughly 44 accelerating e-folds with radiation after a modified crest and a bounce. The [scalar normalization study](https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_SCALAR_POWER_20261214) highlighted the power deficit at a fixed length. The [pair edition](https://doi.org/10.5281/zenodo.25856282) included a pressure obstruction. The construction here starts from an expanding empty wall with a different potential, tension and current. It cannot be appended unchanged to any of those prior trajectories.

Two other projects suggest checks that transfer. The [antimatter work](https://github.com/maldonado-research/AntiMatter/tree/69c01f5e3fb6567933383cbaca8b1760371c34d8) tests an energy demand against the finite source. Here this rejects an overdriven pulse even if the field history looks promising. The [DMDE controls](https://github.com/maldonado-research/dmde-research/tree/34c6347fab1018f9e4bd707c5270270bbabe5ba6/research) separate equilibrium checks from injected scenarios. A radiation fluid by itself supplies no light-element abundances.

## Selected primary literature

This is a targeted search. The following works give context or specify a missing calculation. None validates this pulse.

- [Langlois, Sorbo and Rodríguez-Martínez](https://arxiv.org/abs/hep-th/0206146) discuss a brane radiating gravitons. [Jennings and collaborators](https://arxiv.org/abs/hep-th/0412281) derive a local mass evolution for transport in both directions. These motivate keeping the evolving bulk mass distinct from surface radiation.
- [Tenkanen and Tomberg](https://arxiv.org/abs/2002.02420) study initial conditions for plateau inflation in a different gravity model. The potential shape and the possibility of climbing a plateau have precedents. The specific question here concerns the cost of reaching it from a finite mass on this closed branch.
- [Hiramatsu and Koyama](https://arxiv.org/abs/hep-th/0607068) solve coupled brane and bulk metric perturbations in a particular inflation model. [Laine, Procacci and Rogelj](https://arxiv.org/abs/2507.12849) treat thermal noise with gauge-invariant coupled perturbations. [Ramos](https://arxiv.org/abs/2612.33964) investigates a microscopic bath with a gravitational dual. A gravity dual need not be the physical bulk used here. Each points to a missing ingredient beyond the cold power diagnostic.
- [Del-Corral](https://arxiv.org/abs/2406.04017) studies self-resonance in attractor potentials. [Shafi and collaborators](https://arxiv.org/abs/2406.00108) simulate localized oscillations with an external coupling. [Gu and collaborators](https://arxiv.org/abs/2602.07972) examine sensitivity to a deformation near a T-model minimum. These motivate testing the stability of the homogeneous trajectory during reheating.
- [ACT DR6](https://arxiv.org/abs/2503.14454), [Ellis and collaborators](https://arxiv.org/abs/2510.18656), [McDonough and Ferreira](https://arxiv.org/abs/2512.05108) and [Cheslog and collaborators](https://arxiv.org/abs/2609.35964) illustrate the dependence of inflation tests on datasets, reheating and the assumed cosmological parameters. Quoting a provisional scalar tilt does not substitute for an observational likelihood.
