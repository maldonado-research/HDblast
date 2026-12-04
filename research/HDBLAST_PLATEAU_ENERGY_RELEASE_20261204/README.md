# Can the expanding HDblast shell release enough energy to become radiation dominated?

The two expanding histories in the emitter-interference study reached radius 120 with nearly all their energy in a scalar potential. We used their saved states to ask two questions. How much of that energy must be converted to radiation? Could a few local events spread the conversion across the shell? The calculations give necessary conditions for a mechanism that could do this. Connecting them to a blast in the surrounding space requires a source and a specified interaction. [Parent simulations](../HDBLAST_EMITTER_INTERFERENCE_20261203/) · [Version archive](https://doi.org/10.5281/zenodo.24816790)

| Question | Result for the tested shells |
|---|---|
| Can friction on the existing scalar motion supply enough energy? | Even at radius 3 on the finest runs, instant conversion gives less than 0.24% of the potential energy. At radius 120 all the non-potential energy together is less than 0.00000135% of the potential. [Energy accounting](budget/) |
| How much potential must a release consume? | To keep radiation at half or more of the non-tension energy while the radius grows by a factor of $e\simeq2.72$, at least 93.23% of the initial potential must be spent with no outside supply. A single prompt transfer requires at least 98.20%. If the potential is held fixed, a fresh external source must deliver at least 26.44 times the potential energy initially in that comoving volume, assuming nonnegative pressure for the other non-vacuum components. [Bounds for arbitrary release histories](budget/) |
| How far can a prompt release at radius 120 carry radiation? | In the fixed-mass closed-shell extension, radiation can remain the majority for less than 4.382 e-folds of expansion for any prompt release fraction. Complete release in the finest center sample gives 4.035 e-folds before turnaround. [Exact prompt controls](instant/) |
| Can a gradual release yield radiation dominance? | Yes, in an effective transfer model. For the constant-rate law, converting half of the shell energy to new radiation by one e-fold takes $\Gamma/H_0\simeq1.478$. At $\Gamma/H_0=1$, half is reached after 1.723 e-folds. The shell continues expanding for 7.034 e-folds in total before turning around. Complete exponential decay forces eventual turnaround for every constant positive rate in this closed, fixed-mass, source-free exterior model. [Numerical histories and rate thresholds](dynamics/) · [Analytic proof](dynamics/turnaround.md) |
| How much can isolated release fronts cover? | Beginning at radius 120, light-speed fronts need at least **166,346 distinct pointlike sites** to reach half the comoving volume. If fronts start within one initial ball, it must already cover at least **48.42% of the shell**. These bounds assume one common expansion history and travel along the shell. [Coverage proof and simulated bubble histories](survival/) |
| Does radiation domination demonstrate thermal equilibrium? | A simulated distribution of growing bubbles can make radiation the majority. In one example, changing only the internal energy redistribution rate assigns between zero and 99.9984% of that radiation to a bath with the very same expansion. [Calculation and figure](survival/) · [Related research](literature.md) |

## What the simulations represent

“Shell” means the three-dimensional closed space used as a model of our universe in the five-dimensional construction. Radii, densities and times use the parent model's units. The two physical preparations were each simulated on two radial grids, supplying four starting records. The source of the earlier incoming wave was a finite modeled emitter in the surrounding space. At these four endpoints the earlier computation ended. It still had a changing exterior mass and had produced zero charged daughters on the two expanding histories. The release runs begin there with stipulated new energy-transfer laws, a single averaged expansion rate and fixed exterior mass. The limits from energy accounting and from local causal travel also state the weaker assumptions needed for each bound.

A discriminating next test is to specify a metastable field on the shell and calculate how a bulk pulse changes its nucleation rate or initially excited area. The rate, front speed and energy loss of the source could then be inserted into the checks above. Establishing a hot phase also requires computing interactions among the daughter particles. The current study determines which candidate sources would fall short under the stated assumptions. Observational evidence for a higher-dimensional origin of the hot Big Bang remains an open question. [Brane tunneling, reheating and thermalization literature](literature.md)

## Reproduce the study

With Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8 installed, run the following command from this directory. Supply a new or empty output directory.

```sh
python -I -B study.py --verify --output-dir /tmp/hdblast-plateau-replay
```

The runner checks the two parent input digests, rebuilds four JSON results and renders the figure. The numerical tests also use independent time variables, direct volume integration, and exact or bounding solutions. A second software stack (Python 3.13, SciPy 1.15.3) reproduced the numerical results to the recorded comparison tolerances. This checks reproducibility of the calculations within their model assumptions. [Input digests](parent-inputs.sha256) · [Replay](study.py) · [CI configuration](../../.github/workflows/plateau-energy-release.yml)
