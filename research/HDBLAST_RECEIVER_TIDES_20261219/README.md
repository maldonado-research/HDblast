# Does a reversal in the source tide reach the wall?

Ricardo Maldonado · HDblast · 19 December 2026

[Six-page illustrated brief](receiver.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#receiver) · [Numerical results](cases.csv) · [Methods and checks](checks.md)

**A reversal at the receiver does not identify a reversal at the source.** In this five-dimensional model the expanding wall responds to the entire earlier pulse and to the stress of the matter it receives. Its intrinsic tide can reverse before the ray carrying the source reversal arrives. In a second example the wall tide reverses even though the source tide keeps its sign over the tested interval.

## Follow the same outgoing ray

The [previous study](https://doi.org/10.5281/zenodo.25402287) let a round layer radiate slightly more in some directions. The interior vacuum could respond gravitationally. Here we extend the metric through the gap to a moving wall that absorbs the radiation. We include the first gravitational signal returning from the wall. It has yet to reach the source at the end of the calculation.

Use $u$ for the time an outgoing ray left the source, measured on the spherical background. The three columns track different coefficients of the same angular pattern. $W_{\rm gap}$ and $W_+$ are the outgoing-null curvature projections at the source and receiver in their stated frames. $\mathcal E_4$ is the electric Weyl curvature intrinsic to the wall. Each is trace free. The table gives post-launch sign changes found numerically through receiver radius 6, at unit source response rate and with perfect radiation on the wall.

| Angular degree | Source $W_{\rm gap}$ | Arrival $W_+$ | Intrinsic $\mathcal E_4$ |
|---|---:|---:|---:|
| 2 | 0.332739 | none found | 0.313265 |
| 4 | none found | none found | 0.341035 |

In the first row the wall reverses at radius **4.3956**. The ray emitted at the source reversal arrives at **4.5914**. This ordering respects causality. No information about a future change is needed for the wall to respond to earlier radiation. Even the trace-free timelike Riemann coefficient governing relative acceleration has no detected sign change in the first row. Removing the Ricci part to form the Weyl tensor changes the question.

## What physics at the wall can change

* **A gravitational reply is required.** Perfect absorption of the null dust still leaves a boundary condition on gravity. [The front calculation](reflection.md) gives the common slope of the two null projections and the derivative discontinuity on the first inward ray. A smooth continuation of the earlier solution through that ray, with no change in curvature derivatives, would violate the junction for a nonzero initial drive.
* **Different measurements become sensitive at different times.** For the quadrupole, compare a perfectly isotropic radiation fluid with an [isotropically injected gas](kinetic.md) at finite angular relaxation rate. At equal proper time since first reception, their Weyl tides differ at order $\tau^2$, their spatial scalar curvatures at $\tau^4$ and their deposited densities at $\tau^5$. These are powers of time in a calculation linear in the original angular variation. [Derivation and signed coefficients](gaswall.md).
* **The limiting cases can miss the timing.** At unit source rate the wall Weyl reversal occurs at label 0.310512 for relaxation rate $\Gamma=3$, earlier than both free streaming (0.312237) and immediate perfect-fluid behavior (0.313265). These are illustrative rates in model units. A rate near 0.199735 nearly cancels the final anisotropic stress while leaving the Weyl amplitude about 5.2% above the perfect-fluid value.
* **Even a sign depends on the material law.** At source rate 3.6, chosen after scanning, the timelike tidal coefficient at radius 6 is $+4.51\times10^{-5}$ in free streaming, $-1.16\times10^{-5}$ at $\Gamma=3$ and $-6.05\times10^{-5}$ in the fluid. All three electric Weyl coefficients are positive. These are coefficients of a fixed Hessian with lower angular indices, per unit initial drive. The direction of a physical relative acceleration also depends on the harmonic, separation vector and geodesic-deviation convention.

## Scope and next test

The [fixed-mode extension](evolution.md) uses a stiff emitter of radius 1.8, a single outgoing null stream in each identical gap, unit anti-de Sitter length and a wall tension parameter of 9/8. [The moving-wall calculation](wall.md) enforces the Israel junction and conservation. A [separate calculation](weyl.md) evolves curvature instead of reconstructing the metric. Across 41 gas rates the two schemes agreed on the reversal label to within $2\times10^{-12}$ in the reported runs. That comparison measures numerical consistency only.

This AI-assisted theoretical study assumes the launch, perfect absorption and the form of the deposited matter. It offers no microscopic prediction of a plasma, no nonlinear or all-mode stability theorem, no sky anisotropy prediction and no observational evidence for a higher-dimensional origin of the Big Bang. The model's first reply reaches the source at about $u=0.50491$, later than the cutoff $u=0.43697$. The next test is to match that returning field through the source and calculate the effect on subsequent emission. A physical application would also require predicting the injection directions and collision rate from a specified interaction.

[Research archive](https://doi.org/10.5281/zenodo.17088132) · [Earlier launch problem](../HDBLAST_UNEVEN_LAUNCH_20261219/README.md) · [License](LICENSE)
