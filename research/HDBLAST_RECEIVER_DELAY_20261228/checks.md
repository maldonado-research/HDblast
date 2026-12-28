# Reproduction, unsuccessful tests and related research

[Overview](README.md) · [Equations](model.md) · [Independent radial method](uniform_delay.md)

## Run the checks

Use Python 3.12 with assertions enabled in this directory. Keep the adjacent [source study](../HDBLAST_AUTONOMOUS_SOURCE_20261228/README.md) and its dependencies in the research tree. The first three programs use the standard library. The other calculations use NumPy and SciPy. Rebuilding the PDF adds Matplotlib. No network or private data are required.

    sha256sum -c SHA256SUMS
    python3 -IB reserve.py
    python3 -IB onset.py
    python3 -IB audit.py
    export OPENBLAS_NUM_THREADS=1
    python3 -IB onset_numeric.py
    python3 -IB compare.py
    python3 -IB compare.py --full
    python3 -IB brief.py

The compact comparison recomputes the two preparations for direct and fit at 160 cells. The separate, expensive full command recomputes 31 pairs and checks all three output tables. Use --full --write only in a scratch copy to replace the tables. Floating output can vary by machine. The results here were calculated in batches, followed by a fresh compact run and independent checks of the tables. The fitting data are fixed. The full comparison also regenerates them internally from the direct B control and compares them to [target.csv](target.csv).

## Receiver parameters

The first column gives the row key used in [compare.py](compare.py). Rates use inverse receiver proper time. For a numerical ceiling entry b use the simple law in [the storage calculation](reserve.md). The fitted ceiling is the derivative of the curve in [traces.py](traces.py). All rows use the same two initial preparations.

| Law | Filter rate γ | Stored fraction f | Release rate h | Ceiling |
|---|---:|---:|---:|---|
| direct | 0 | 0 | 0 | none |
| phase | 15 | 0 | 0 | none |
| half | 0 | 0.5 | 8 | none |
| mixed | 15 | 1 | 8 | 0.16 |
| slow | 0 | 1 | 32 | fitted |
| simple | 0 | 1 | 8 | 0.64 |
| leak | 0 | 0.99 | 8 | 0.64 |
| high | 0 | 1 | 8 | 1 |
| fit | 0 | 1 | 64 | fitted |
| both | 15 | 1 | 64 | fitted |

[Summary](summary.csv) lists percentage differences in density normalized at 3, maximum magnitudes for normalized and absolute density comparisons, and percentage differences in expansion rate at 3.75. All relative comparisons take B as denominator. [Profiles](profiles.csv) contains all 101 samples at radius increments of 0.01 from 3 to 4 on the 320-cell inverse grid. Values use cubic interpolation at common radii. Maxima on a grid can miss extrema.

[Balances](balances.csv) gives receiver age, expansion rate, density, both stores, cumulative incident and returned energies, work and the energy discrepancy at radius 4. The error columns give maximum absolute defects at stored times up to source age 0.42. Blank entries denote unavailable checks or inapplicable tests. The loss columns bracket the first sampled failure of a ceiling, including failures after radius 4. A blank first loss for a capped run means no failure was sampled. The sampled rate is the largest ceiling power divided by reserve at stored radii above 2 through 4 for a run with no loss by 4. The last column compares the fitted runs with the prescribed absolute curve on the 101-point grid.

## Numerical evidence

[Inverse radius](delay.py) uses a moving inverse-radius mesh, integrates radial constraints, extrapolates the outer radial derivative for quadrature, enforces the returned characteristic, and evolves source and shell with RK4. Histories are saved every 0.001 source age. There are n/40 steps per saved interval for n radial cells, increased to 40 when smaller for A after age 0.22. The [other solver](uniform_delay.py) evolves rescaled fields on a uniform-radius mesh with a different time grid, iterates the endpoint and uses different energy variables. They share the material table, equations and ceiling function. This checks discretization and implementation, without validating the physical assumptions independently.

| Test at 3.75, percent | Inverse 160 | Inverse 320 | Inverse 640 | Uniform 320 |
|---|---:|---:|---:|---:|
| direct | +0.10641 | +0.10632 | +0.10630 | previous archive |
| phase | −0.04634 | −0.04673 | −0.04687 | −0.04657 |
| fit | −0.0000006 | +0.0000106 | +0.0000057 | +0.0000330 |
| slow | −0.04603 | −0.04612 | — | −0.04607 |

The sign of the tiny fitted residual varies with resolution. The exact equality follows from continuous saturation in the equations. Sampling alone cannot certify that condition between saved times. The largest absolute A/B density discrepancy in the fitted runs on the comparison grid is below 0.00003% relative to B. The larger error relative to the prescribed curve reaches about 0.00049% with inverse-grid interpolation. The sampled required rates on the uniform grid are about 35.05 and 35.78 for A and B. They are estimates on an orbit that met the ceiling, without rigorous error bars. In all 62 histories the absolute energy-budget residual at 4 was below 3 × 10⁻⁹. Over the stored histories the outer mass, rotation charge and expansion defects were below 1.1 × 10⁻⁵, 2.3 × 10⁻⁷ and 7 × 10⁻⁸ respectively. The temporal launch extrapolation is more stable than the algebraic one. See [initial expansion](onset.md).

## Where the match fails

* With the fitted rule at rate 32, both reserves briefly fail to deliver the requested power near radius 2.93. Recovery cannot undo the accumulated shortfall in the rescaled density. At 64, preparation A fails near 4.178 in the extension beyond the training interval. No indefinite match follows.
* Adding wave memory at rate 15 to the fitted rule at 64 also fails, near 2.87. The separate small simple ceiling with memory remains supplied in these tests.
* Raising the simple coefficient to 1 breaks the match near 3.69. Even a 1% immediate bypass of the 0.64 rule restores a small difference without exhausting the reserve.
* Neither pressureless storage nor the fitted radius dependence follows from the scalar theory. This exploratory study uses selected examples and no observational data, likelihoods or prior over response laws.

## Related primary work

* [Langlois, Sorbo and Rodríguez-Martínez](https://arxiv.org/abs/hep-th/0206146) calculate backreaction for a brane emitting gravitons. Their evolving bulk contribution motivates keeping the mass balance here. The matter and boundary conditions differ.
* [Deng and He](https://arxiv.org/abs/2611.04525) study scalar-wave echoes from an ultracompact star. Their early and late responses illustrate the importance of a full waveform. Their stellar spacetime differs from this cosmological shell.
* [Mukaida and Yamada](https://arxiv.org/abs/2402.14054), [Mukaida and Tsuji](https://arxiv.org/abs/2609.01480) and [Yamada](https://arxiv.org/abs/2612.02563) treat nonequilibrium energy transport during reheating or after bubble collisions. They motivate computing the injected spectrum, splittings, scattering and approach to equilibrium separately. None provides a value for h or γ in this model.

A follow-up should derive the complex reflection and deposition law from a specified wall interaction, including charge and pressure. It should evolve the resulting spectrum with production, inverse processes, mixing and collisions against expansion before assigning a plasma temperature. An immediate discriminant to test is simultaneous agreement of radiation, expansion and independently calibrated phase information.
