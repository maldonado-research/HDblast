# Checks, limits and sources

[Overview](README.md) · [Force balance](junction.md) · [Timing](search.md) · [License](LICENSE)

## Quick test

Run in this directory. The force exclusion needs only the Python standard library and the supplied table. Read [the inequalities](junction.md) before interpreting the result. The remaining standard checks exercise the spectral and pressure calculations. The final command compiles C++17 with g++.

~~~sh
set -e
sha256sum -c SHA256SUMS
python3 -IB certificate.py
python3 -IB comparison.py
python3 -IB modes.py
python3 -IB radial.py
python3 -IB dual.py
python3 -IB verify.py
~~~

The certificate checks the 512 price pairs, including the final extension, by monotone estimates, integer upper sums and rational comparisons. The scaled duration must exceed 678.28 against an allowance below 650.59. The least slack in the cell inequalities is about $5.38\times10^{-8}$. This calculation is independent of the numerical solutions for the ideal filters. It does not validate the imported targets as predictions of an oblique spacetime.

## Independent calculations

Keep the sibling [source pressure directory](../HDBLAST_SOURCE_PRESSURE_20261219/README.md) in place. Tested with Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0 and SymPy 1.14.0. Enable assertions. The price solver integrates frequency first. The independent cooling solver integrates angle first. The two change the time variable in different ways.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
for f in independent asymptotic aperture angular_check cone aggregate cooling cooling_check junction_check force_bound
do
  python3 -IB "$f.py"
done
~~~

| Calculation | Cross-check |
|---|---|
| [Surface force](junction_check.py) | Derive the exterior Einstein components from the metric symbolically, then apply the curvature jumps. |
| [Cell calculation](force_bound.py) | Integrate the actual angular deficit directly at two quadrature orders. The largest left side is about $1.28894\times10^{-5}$ against $1.3\times10^{-5}$. |
| [Discrete angular deficit](angular_check.py) | Direct integration in normal momentum agrees with the cumulative-cone integral in [radial.py](radial.py). |
| [Spectral selection](cone.py) and [aggregate cost](aggregate.py) | [dual.py](dual.py) recovers the fractions by integrating in the opposite order. The printed full-power ratio at $C=1.82405$ differs from the integrated budget, which uses the lower mean power $Q/v_F$. |
| [Cooling](cooling.py) | [Independent solution](cooling_check.py) recovers both a time lower estimate and a schedule at 326.11375. Its clock uses the actual initial hemispheric power. The force exclusion uses a different fixed clock factor of 4,484. |
| [Source-time search](joint.cpp) | Receiver-time calculations [independent.py](independent.py) and [aperture.py](aperture.py) find stationary turns and root matches. [verify.py](verify.py) checks the search near those roots and doubles resolution for all 35 cases. |
| [Large-rate coefficient](asymptotic.py) | A perturbation of the free-restart history predicts the first pressure correction. Compare directly to finite-rate solutions. |

The mathematical comparisons apply in their stated domains. The interval bounds for the turn search cover unsampled turns under exact dynamics. Floating-point integration and root finding lack interval enclosures. The three significant figures of an illustrative model comparison carry no observed uncertainties.

## Figures and PDFs

Use XeLaTeX, the fonts and packages listed in the TeX sources, and PyMuPDF 1.26.6. Run in a scratch copy to keep generated files separate. The five-page [brief](joint.pdf) includes an independent replay of the supplied switches in its verification script. The four-page [force study](force.pdf) covers the local constraints. The checks compare numbers, page geometry and links. Rebuilding with different TeX or font versions can alter PDF bytes.

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
python3 -IB brief/build.py
python3 -IB brief/verify.py
cmp joint.pdf brief/joint.pdf
mkdir -p work
export TZ=UTC SOURCE_DATE_EPOCH=1797681600 FORCE_SOURCE_DATE=1
for i in 1 2
do
  xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory=work force.tex
done
cmp force.pdf work/force.pdf
python3 -IB verify_force.py
~~~

## Literature and provenance

Targeted review on 19 December 2026. These works inform assumptions and checks. None provides observational support for this source or the proposed blast.

* [Israel, 1966](https://doi.org/10.1007/BF02710419) gives the thin-shell framework. The [earlier HDblast calculation](../HDBLAST_STATIC_EMITTER_20261218/source.md) fixes the outward normal and the stress normalization. The [previous archive](https://doi.org/10.5281/zenodo.25404906) supplies the benchmark.
* [Nation, Blencowe and Nori](https://arxiv.org/abs/1009.3974), section 3, gives one-way bosonic energy and entropy currents. We use the channel formulas in the emitter frame. The HDblast layer has no assigned Hawking temperature.
* [Li, September 2026 preprint](https://arxiv.org/abs/2609.40061) examines equality in a bosonic entropy power inequality for independent beam-splitter inputs. Our mutual information subtraction is a direct identity for thermal and vacuum inputs. It depends on which output the source can still use.
* [Ding et al., December 2026 preprint](https://arxiv.org/abs/2612.26224) study optimal transmission in nonlinear thermoelectric transport. It motivates checking frequency selection. Electron transport results cannot set a bosonic shell efficiency.
* [Dvali and Gomez](https://arxiv.org/abs/0812.1940) and [Caron-Huot and Li](https://arxiv.org/abs/2408.06440) discuss gravity with many species. [Michinobu, revised October 2026 preprint](https://arxiv.org/abs/2607.04602) analyzes scheme dependence in a compactification example. We use $\epsilon=NG_5T_*^3$ as a dimensionless parameter and specify the weak regime separately. No four-dimensional coefficient is imported.
* [Pappas, Kanti and Pappas](https://arxiv.org/abs/1604.08617) calculate scalar propagation and spectra in higher-dimensional Schwarzschild–de Sitter geometry. Their frequency- and angular-momentum-dependent transmission illustrates why local capacity alone does not determine arrival. The present AdS shell would require its own calculation.
* Cross-project checks used the [preparation notes](https://github.com/maldonado-research/unified-theory-of-everything/blob/main/checkpoint_2026_12_19/compression/PREPARATION.md), [response work](https://doi.org/10.5281/zenodo.22400638) and [dark-sector comparison](https://doi.org/10.5281/zenodo.22399940) for method only. We kept preparation assumptions explicit and tested distinct histories with the same receiver mean. No parameter, likelihood or observational claim was transferred.
