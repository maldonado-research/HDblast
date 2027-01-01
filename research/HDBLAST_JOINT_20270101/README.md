# Can one receiver accelerate the shell and keep its heat?

**Ricardo Maldonado · HDblast · 1 January 2027 UTC · AI-assisted research note**

[Five-page report](report.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/coupling/#joint) · [All 19 settings](scan.csv) · [Context and sources](sources.md) · [Previous study](../HDBLAST_RETURNS_20270101/README.md)

The HDblast hypothesis asks whether a disturbance in a fifth dimension could initiate the hot phase of an expanding four-dimensional universe. This study addresses one problem inside that idea. A coupling that admits the pulse may also let the heat escape. Can one fixed response satisfy both requirements?

**Yes in a local model, with substantial assumptions.** A passive filter favors the slow coherent signal over most of the much hotter thermal spectrum. Behind it an ideal biased junction directs the field's reflected wave into a bath. Keeping the filter active throughout changes how far the field climbs and how long the shell accelerates. We found seven settings meeting five internal benchmarks. The calculation prescribes illumination, starts with an already expanding shell and gives no evidence that a higher-dimensional event occurred.

## What changed

* **An obstruction for one reciprocal design.** For a [passive field with equal line response times](passivity.md), at most $4\gamma\Gamma/(\gamma+\Gamma)^2$ of a normal pulse can reach the hot line, including its spring. At $(10,.05)$ this is just under 1.98015%. In [two reciprocal histories](drive.md) acceleration exceeds 79 e-folds while wall radiation supplies only about 0.64% of the final expansion constraint. These two percentages measure different quantities.
* **One response for pulse and heat.** The [filter calculation](filter.md) follows a layer and series spring in time and uses their angle-dependent transmission for thermal losses. At $d=.035,\gamma=12$, 97.39% of integrated incident power reaches the receiver. The period of acceleration lasts 62.79 e-folds. Between two later expansion rates the shell retains 99.73% of its comoving radiation.
* **A conditional theorem after acceleration.** Given [bounds on the opening state](bound.md) and regular expansion, both late radiation fractions remain above 99% even if the allowed emission rate doubles and returning rays add heat and normal pressure. A [radius interval](ruler.md) then tests both physical scales without solving the individual returns. A separate [angular calculation](cone.md) tests idealized cones under the preceding study's opening conditions.

## Where the model fails

Keep $\gamma=12$, vary the dimensionless filter time $d$ and hold the length fixed. Require over 60 consecutive accelerated e-folds, over 99% comoving retention $W$, over 99% radiation share $2r/E$ at $H=.01$, curvature magnitude $K<.001$ and initial momentum ratio $\chi<1$. Define opening at the final downward crossing of $H=.12886$ after acceleration. These are illustrative model choices. Classification uses unrounded outputs.

| $d$ | E-folds | $W$ | $2r/E$ | $K$ | $\chi$ | Misses |
|---:|---:|---:|---:|---:|---:|---|
| .0200 | 68.93 | 98.23% | 98.24% | 1.35e−9 | 444.10 | both radiation tests and momentum |
| .0345 | 62.99 | 99.71% | 99.71% | .000197 | 1.165 | momentum |
| .0350 | 62.79 | 99.73% | 99.73% | .000289 | .961 | none |
| .0355 | 62.60 | 99.74% | 99.74% | .000423 | .794 | none |
| .0360 | 62.41 | 99.75% | 99.75% | .000620 | .656 | none |
| .0365 | 62.22 | 99.76% | 99.76% | .000907 | .542 | none |
| .0370 | 62.03 | 99.78% | 99.77% | .001324 | .449 | curvature |
| .0500 | 57.34 | 99.92% | 99.92% | 15.69 | .004 | acceleration and curvature |

Four of twelve filter times pass at $\gamma=12$. Three of seven additional couplings pass at $d=.035$. We selected settings during exploration. Neither a success probability nor a continuous allowed interval follows. More expansion helps curvature but raises the assumed launch momentum. The two length tests constrain the same radius. We reuse one length from an earlier state calculation and assume conservation of visible entropy after the cut. There is no new fluctuation spectrum or comparison to sky data.

## Most important unresolved test

A [stationary force calculation](noise.md) shows how much noise can reach the field even when very little heat escapes. For the .035 filter at temperature 112 in bulk units, a clamped endpoint receives 99.83% of the reference local force variance from the dump and 72.33% for a spatially uniform mode. The reference is a fully reflecting filter and the same hot input. These ratios do not determine how far a moving field fluctuates.

The numerical histories treat heat loss as a local average and omit returns. Even with little leakage, reflected thermal waves can shake the field that controls acceleration. A decisive next test is to propagate thermal fluctuations and coherent reflections together through the biased junction and the curved bulk, conserve stress and energy, and check the opening state again. The theorem covers only the late interval under its stated conditions. Bias, the incident phase, thermalization, stability and a global spacetime producing the pulse remain unestablished.

## Reproduction

From this directory use Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0. No network access is needed once installed.

```sh
sha256sum -c SHA256SUMS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for test in passivity drive cone screen bound scan ruler
do
    python3 -IB "$test.py" || exit 1
done
```

[drive.py](drive.py) checks [drive.csv](drive.csv). [scan.py](scan.py) checks [scan.csv](scan.csv). Use the optional `--write` argument only to regenerate the corresponding table in a working copy. [report.py](report.py) rebuilds the PDF using Matplotlib 3.10.8. Regeneration may change byte hashes. The numerical comparisons have explicit tolerances. [License](LICENSE) covers the text, data and code.
