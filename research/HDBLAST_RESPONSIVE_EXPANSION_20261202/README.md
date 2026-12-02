# How much does particle production change the shell’s expansion?

When a pulse reaches the shell that represents our three-dimensional space, its fields can accelerate newly formed particles. Their energy and pressure then affect the shell’s motion. In the original launch studied here, letting the shell respond made its radius **0.08135% larger** and its instantaneous fractional expansion rate **0.86009% higher** than in a simulation with the previously prescribed expansion. Most of the radius difference can be traced to the lower pressure exerted by outgoing radiation. These numbers apply at the end of a short interval after particles first formed. [Zenodo edition](https://doi.org/10.5281/zenodo.24761091)

![The expansion rate and radius begin at matched values and then diverge. The original pulse gives the gas a higher local kinetic energy density than the stronger pulse. A dotted line marks a calculated upper limit for the stronger launch.](responsive-expansion.png)

## What was simulated

The incoming pulse starts as an imposed electromagnetic wave at an outer surface in the model’s fifth dimension. An earlier calculation followed it to the expanding shell. This study starts just before charged particles first form and takes the physical incoming wave measured there as input, separately for each launch. We evolved the shell radius, expansion rate, bulk mass at the shell, neutral source, charged particles, electromagnetic fields and current together. The existing population of neutral parents and the pre-formation geometry come from the earlier model. Propagation through the surrounding space after the shell changes position remains an open part of the calculation. [Incoming pulse and previous return calculation](../HDBLAST_POSTBIRTH_RETURN_20261202/) · [Neutral population and decay](matter/) · [Particle and gravity equations](live/)

The comparison uses the same elapsed time since each launch’s first formation, 0.798375 in model units. The stronger pulse started with a 0.1% larger source amplitude. Its particles formed later in its history, when the shell was already much larger. Energy per unit volume therefore answers a different question from energy per particle.

| End of the finest run | Original, prescribed | Original, responsive | Stronger, prescribed | Stronger, responsive |
|---|---:|---:|---:|---:|
| Radius | 12.74168 | 12.75204 | 39.94939 | 39.94932 |
| Fractional expansion rate, H | 0.209710 | 0.211514 | 0.192817 | 0.192815 |
| Local particle kinetic energy density | 0.0190103 | 0.0189451 | 0.00251558 | 0.00251561 |

Each pair starts with matched radius and expansion rate. All quantities are dimensionless. The stronger launch ended with **13.28%** of the original’s particle kinetic energy per unit volume. Across 38 runs we compared radial and time resolution, particle sampling, collision seeds, and the choice of initial bulk mass. At 4,096 and 8,192 steps on the finest radial mesh the original expansion-rate shifts were +0.865% and +0.860%. Holding the initial bulk mass fixed instead gave +0.892% at 4,096 steps. The stronger launch’s much smaller shift changed sign under that choice, so its sign carries little weight. [Run settings and output](live/)

## Why the expansion changes

When we kept the earlier shell trajectory and replaced its charged fluid with individual particles, the gravitational energy constraint missed by about 2.12% of the squared expansion rate in the original launch. In the finest original responsive run, the maximum absolute mismatch was under 1.5 parts in 100 million of the squared rate. We checked the radius a second way by eliminating the bulk mass from the homogeneous gravity equations. With total shell density and mean pressure denoted by e and p, and with N the pressure exerted across the shell in the extra dimension, the squared radius obeys

$$
\frac{d^2(a^2)}{dt^2}=2a^2\left[e-3p-e(e+3p)-2N\right]-2 .
$$

Using the recorded pressures and densities to integrate this equation reproduced the fractional radius change to within one part in 100 million across the responsive runs. In the finest original run outgoing radiation contributed **+0.08337 percentage points** to the radius change relative to the fluid trajectory. The largest offset, **−0.00214 percentage points**, came from the term quadratic in shell matter. The pressure record explains how a small difference accumulates over time. The calculation assumes a homogeneous shell with one radius. A separate endpoint check quantifies the local gravitational stress term omitted by the isotropic approximation. The evolution of shear and the surrounding five-dimensional gravitational field remains open. [Pressure reconstruction](validation/) · [Directional stress check](anisotropy/)

## Could some other expanding history rescue the stronger launch?

We derived a limit using energy conservation, the available neutral matter and the maximum electric current its charged daughters can carry. For the stronger launch’s finest initial data, any shell that keeps expanding over this interval has local particle kinetic energy density **below 0.008055** at every time, even allowing any incident wave with the same or smaller integrated intensity and any elastic collisions in the specified matter model. The earlier original launch reached **0.019018**. Allowing contraction while keeping the same incident energy would require at least **17.8%** equivalent accumulated shrinkage even to permit that target. This percentage describes a necessary condition under the model assumptions. For comparison, the stronger shell in the actual simulation expanded the entire time. [Derivation, assumptions and results on all three meshes](ceiling/)

The next test is to hold the original source fixed at the outer boundary and evolve the wave through the changing exterior while the shell moves. That would determine whether the wave reaching the shell still obeys the energy limit used here. Competing roles of bulk radiation pressure and self-gravity have antecedents in closed-brane cosmology. The figures above belong to this specific HDblast source and shell model. Connecting them to the observed hot early universe still requires a physical energy scale, a thermal history and a prediction that observations can distinguish from competing models. [Gergely and Keresztes](https://arxiv.org/abs/hep-th/0601217) · [Langlois and Sorbo](https://doi.org/10.1103/PhysRevD.68.084006) · [Maartens and Koyama](https://arxiv.org/abs/1004.3962)

## Reproduce

From this directory in the repository or extracted archive, run the commands below using Python 3.12.14 and GNU g++ (tested with 14.2.0). Use an empty or new output directory. The entry point checks the upstream source digests, rebuilds the six parent histories and verifies the five numerical records. The optional last two commands regenerate the figure from the checked-in numerical records.

```sh
python -m pip install numpy==2.3.5 scipy==1.17.0 mpmath==1.3.0
python -I -B study.py --verify --jobs 2 --output-dir /tmp/hdblast-responsive-output
python -m pip install matplotlib==3.10.8
python -B figure.py
```

[Master reproduction script](study.py) · [Pinned parent inputs](parent-inputs.sha256) · [Figure source](figure.py)
