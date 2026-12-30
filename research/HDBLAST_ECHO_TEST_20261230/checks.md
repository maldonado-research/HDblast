# Reproduction and sources

[Study](README.md) · [Numerical design](experiment.md) · [Echo equations](witness.md) · [Gibbs test](thermal.md) · [Collisions](collision.md)

## Quick verification

Use Python 3.12 or later with assertions enabled in this directory. Keep the sibling studies in their original locations. The following tests require only the standard library.

~~~sh
sha256sum -c SHA256SUMS
python3 -IB check_primal.py
python3 -IB test_tracks.py
python3 -IB check_wall.py
python3 -IB thermal.py
python3 -IB collision.py
~~~

The tests read the saved echo times, recompute extrapolations and noise estimates, compare controls and wall pressure, and recalculate thermal probabilities, rank thresholds and collision bounds. The negative result at 4.125 is a regression test. Append **--write** to test_tracks.py, thermal.py or collision.py to rewrite their derived tables in a working copy.

## Rebuild the metric experiment

Use the [preceding wave solver](../HDBLAST_SUPPLY_20261230/checks.md), including CPU JAX 0.7.2, NumPy 2.3.5 and SciPy 1.17.0. The [report](report.pdf) uses Matplotlib 3.10.8. From this directory run the following with fresh working folders. The earlier study describes how to regenerate the quantum release tables separately.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
work=$(mktemp -d)
prior=../HDBLAST_SUPPLY_20261230
python3 -B "$prior/collect_wave.py" "$work/cache" pilot mesh
python3 -B extract.py "$prior" "$work/cache" "$work/gap" --case centered disabled offset
python3 -IB regenerate.py "$work/gap" "$work/repeat"
python3 -IB report.py
~~~

[extract.py](extract.py) checks the prior solver hash before adding diagnostic columns and compares all 39 original time series to the cache. [regenerate.py](regenerate.py) lists the exact option sets for [pressure reconstruction](pressure.py), [massive probes](track.py) and the [separate held/free check](primal.py). It regenerates the input tables and compares every cell. Floating-point details can change across platforms. The derivative estimates are sensitive to small differences. Compare the derived observables as well when porting the code.

## Tables and sampling

* [resolved.csv](resolved.csv) holds the centered example on two grids. The [disabled](disabled.csv) and [offset](offset.csv) files use three other launch radii. Each trajectory pair has six samples in descending receipt time. Variables v, w, w2 are receipt and two emission times relative to launch. T, h and T2, h2 are midpoint and half-delay. Columns h0, h02, th0 give reference distances and the second reference angle. Columns A, C, P and L give the comparison values. AdS length and light speed are one.
* [inference.csv](inference.csv) contains the 54 primary estimates. The **angular** column estimates $A+C$ and **mismatch** subtracts the radial result. **five** omits the largest time. **noise** propagates timestamp errors bounded by $10^{-13}$. [massive.csv](massive.csv) adds 18 subluminal comparisons, one per launch. A launch denotes a particular drive, grid and radius. These are deterministic cases, with shared inputs across controls.
* [fit3](fit3.csv), [repeat](repeat.csv) and [short](short.csv) vary the spline degree, integration subdivisions and observation window in the centered runs. Files with a drive prefix and suffix **fine**, **half**, **early** or **short** study the difficult radius only. **centered_full** adds that radius to the centered test. The additional **massive** files use the original radii for each drive.
* [thermal.csv](thermal.csv) and [collision.csv](collision.csv) use all 15 full allocations from the prior launch. The two collision laws are separate continuations after readout. The energy, expansion and purity inputs are computed model values. No rate was taken from a cosmological measurement.

## Sources and comparisons

* [Israel (1966)](https://doi.org/10.1007/BF02710419) provides the thin-shell junction framework. The numerical conventions are in the [two-boundary derivation](../HDBLAST_AUTONOMOUS_SOURCE_20261228/gravity.md).
* [Stefanov](https://arxiv.org/abs/2212.13213) studies Lorentzian scattering rigidity. [Paternain and Woolgar (2026 preprint)](https://arxiv.org/abs/2606.28689) study conformal boundary rigidity for null travel times in asymptotically AdS spacetimes. Our wall is at finite radius. The conformal counterexample here follows directly from rescaling the metric.
* [Obukhov and Puetzfeld](https://arxiv.org/abs/1811.10474) discuss curvature determination with bodies and clocks. [Rätzel et al.](https://arxiv.org/abs/1711.11320) consider acceleration and curvature in resonators. The passive scattering protocol uses a different set of ideal measurements.
* [Moschidis](https://arxiv.org/abs/1812.04274) treats the characteristic problem for spherical Einstein–massless Vlasov evolution with an AdS boundary. The [related Maldonado study](https://doi.org/10.5281/zenodo.25776343) constructs different velocity distributions with identical gravity in a separate static model. Both motivate distinguishing a moment match at an event from an evolved distribution.
* [Bizoń et al.](https://arxiv.org/abs/1608.07227) study weak resonant wave dynamics on the Einstein cylinder. The finite quantum interaction tested here is specified by the [earlier HDblast pair projector](../HDBLAST_RESONANCE_20261229/projector.md). The classical calculation supplies no guarantee about a short quantum evolution.
* [Shen, Chen and Wang (2026 preprint)](https://arxiv.org/abs/2603.26540) study trace-distance bounds using symmetry blocks. [Ćwikliński (2026 preprint)](https://arxiv.org/abs/2612.03620) considers energy-preserving dynamics with an initially thermal fermionic bath. An initially pure pump is a different preparation. Neither source supplies a relaxation rate for this system.

The identities, test designs and calculations are offered for reproduction. No claim of first discovery, observational detection or general impossibility of heating is made.
