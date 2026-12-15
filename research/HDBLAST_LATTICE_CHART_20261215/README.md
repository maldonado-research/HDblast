# How often does the memory reset?

[Explore the rates](https://maldonado-research.github.io/HDblast/lattice/) · [Download the data](rates.csv) · [Model](../HDBLAST_LATTICE_20261215/README.md) · [Proof](../HDBLAST_LATTICE_20261215/certificate.md)

Ricardo Maldonado · HDblast · 15 December 2026

This interactive companion to the [archived lattice study](https://doi.org/10.5281/zenodo.25251113) fixes the duration at $T=9.7$ in conversion time units. It adds pointwise calculations across the gap between the two certified rate intervals. Each table row contains the local reset rate and two differences in the daughter energy fraction with scattering on minus off. The fractions refer to one cell starting with both donors. See the model for the two phases A and B.

For occupation probability $p$, the plotted centers are $100p g$ in percentage points. At each sampled rate the absolute shift due to hopping is bounded by $800d(9.7J)^2/p$ points, for dimension $d$ and hopping $J$. The chart allows another $10^{-7}$ points for numerical error and rounds displayed endpoints outward. Near a sign change the bound can include both signs. Connecting lines guide the eye between samples. The proof in the archived study establishes continuous intervals under its stated hypotheses. These results apply to the chosen lattice and a prepared initial state.

Run the following commands from this directory with the dependencies of the [lattice workflow](../../.github/workflows/lattice.yml).

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B verify.py
~~~

[verify.py](verify.py) recomputes the 202 printed values with integer arithmetic and checks the decimal error. A separate complex density evolution verifies both cases for all 101 rates and 21 times from 9.60 to 9.80. The script also checks that the table matches the one embedded in the [offline page](../../site/lattice/index.html). The underlying lattice calculations are part of the Zenodo edition. This chart and its extended table are a GitHub supplement. AI assisted with the analysis, code and verification. See [licensing](LICENSE).
