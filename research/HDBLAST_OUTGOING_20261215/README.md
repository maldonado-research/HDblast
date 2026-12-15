# How much probability travels down the internal chain?

Ricardo Maldonado · HDblast · 15 December 2026 · Numerical supplement to the [moving source study](../HDBLAST_SLAB_20261215/README.md)

**About 0.05% to 0.20% of the incident probability current in four examples.** A moving source can stay near the interaction region while a disturbance escapes along an internal coordinate. The [spectral argument](../HDBLAST_SLAB_20261215/source.md) showed that this route exists. Here we estimate how strongly a beam coming from the left excites it. We find small, positive values. The two internal and spatial coordinates represent different degrees of freedom in one model.

These are stationary scattering estimates at $K=E=5$, interaction length 9.7, band center 8, excess energy $1/8$ and two donors. Each row gives percentages of the incoming **probability flux**. It does not measure the fraction of available energy converted to heat.

| Setting | Scattering | Reflected | Transmitted | Internal | Open spatial modes in the internal sum |
|---|---|---:|---:|---:|---:|
| A | off | 1.4672% | 98.3349% | **0.1979%** | 13 |
| A | on | 0.4217% | 99.3876% | **0.1908%** | 14 |
| B | off | 1.2789% | 98.6423% | **0.0788%** | 17 |
| B | on | 0.4829% | 99.4659% | **0.0513%** | 20 |

Rounding is independent. A and B differ only in the relative spin angle. The mode count is the number of localized spatial states energetically able to carry waves down the chain in the numerical representation. Some overlaps can be very small.

### Why test the boundary?

In [a finite reflecting chain](../HDBLAST_SLAB_20261215/numerical.md) the A-off reflected fraction changed from 1.80% to 1.52% on increasing the length. Reflection plus transmission remained one in both runs. An outgoing wave at the far end of the real half-line never comes back from a wall. A check that forces all probability into just the two spatial exits can therefore miss a channel.

We used two different calculations. The [continuum calculation](method.md) keeps the chain infinite and discretizes position inside the interaction interval. It measures the missing spatial flux and separately sums the outgoing internal modes. The [absorbing calculation](absorber.md) keeps continuous position and follows current toward a distant absorber on a finite chain. They agree on the small flux and on the signs of the changes in the table. The internal sum and the spatial deficit share the same computed field in the first method. Their agreement alone would not test that field independently.

### Limits and reproduction

[The replay](verify.py) checks all three fractions with both methods. Their largest difference on the finest grids was below $6\times10^{-8}$ in absolute probability. The continuum estimates varied by less than $3\times10^{-10}$ in absolute probability on the reported refinements. These differences are **convergence checks**, with no rigorous truncation or quadrature error bound. The study concerns a stationary energy. Extending the result to a source with a specified spread in energy requires resolving thresholds and averaging the flux. A balance of asymptotic energy must include the localized source, the residual interaction and the disturbance escaping down the chain. Counting only reflected and transmitted kinetic energy would omit part of the system.

From this directory, with the two sibling studies in place, use Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. The [workflow](../../.github/workflows/finite-band.yml) runs the checks.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B verify.py
~~~

This supplement extends the model in the [archived studies](https://doi.org/10.5281/zenodo.25253009). The numerical examples were chosen after exploration. No cosmological observations or claims of thermalization enter the calculation. AI assisted with analysis, code, writing and checks. See the [license](LICENSE).
