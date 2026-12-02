# How the wave and the expanding particle shell evolve together

The shell emits electromagnetic radiation as its charged particles move. Radiation propagates across the surrounding region, and the incident field acts back on the particles. This calculation also lets the shell’s radius and its fractional expansion rate respond to the matter and fields. It compares the original and 0.1% stronger launches at equal ages after charged particles first form, using the same prepared neutral population and three wave components as the preceding study. [Previous responsive shell](../../HDBLAST_RESPONSIVE_EXPANSION_20261202/live/) · [Radial equations and initial data](../bulk/)

On the finest mesh, each run covered 0.798375 units of shell proper time after its own first formation. The stronger launch emitted no new signal at the outer surface during that interval. It still received a small incoming field at the shell.

| Finest responsive geometry | Original launch | 0.1% stronger launch |
|---|---:|---:|
| Incident fluence at the shell | 7.04707 × 10⁻⁷ | 2.27917 × 10⁻⁹ |
| Final local particle kinetic energy density | 0.01894467 | 0.002515608 |
| Final shell radius | 12.7520407 | 39.9493245 |
| Final fractional expansion rate | 0.21151365 | 0.19281484 |

The stronger shell ended with 13.279% of the original local particle kinetic energy density and 4.083 times the total particle kinetic energy over 30.746 times the volume. At the stronger launch's measured incident fluence the local density remains below 0.008055 for any noncontracting history under the stated local model. For that bound even to permit the original endpoint, the total incident fluence would have to exceed 0.0089905 in the same units, at least 3.94 million times the value actually received by the stronger shell. The initial inventory, available decay energy and time interval are held fixed in that comparison.

## What the three comparisons hold fixed

| Calculation | Source of the incident field | Shell radius, charged tracks and local fields |
|---|---|---|
| Recorded incident wave (`open`) | Earlier fluid calculation recorded separately for each launch | Recomputed |
| Prescribed radial geometry (`frozen`) | Propagate the retained waves on the earlier radial metric, using the evolving particles’ electric field at the shell and the outer source on its proper clock | Recomputed |
| Responsive radial geometry (`full`) | Recompute the radial metric from the shell radius, expansion, energy and pressure and all three bulk waves. Advance the original source on its own outer proper clock | Recomputed |

The incident signal for the last two cases includes the field already present at formation, the subsequent outer emission and the field that returns after the shell radiates. Each case starts with the same radius and expansion rate as its own parent launch. The neutral rest abundance, recoil, particle production directions, three Maxwell coefficients, collision integrals and homogeneous gravitational equations use the earlier particle solver. The `open` results must reproduce its published endpoint and collision trajectory before the two propagation calculations run.

The Python driver alternates two causal evolutions over the finite interval. Given an incoming wave, the C++ particle solver advances the particles, fields and shell. Given the resulting electric field and stress history, the radial solver advances the bulk wave and the outer clock. We repeat until both runs give consistent histories. A final propagation from the retained shell trace checks the incoming field actually applied to the particles. Each record gives both the iteration changes and that final residual. This checks numerical self-consistency for the released histories. A general uniqueness theorem for the coupled model remains open.

The runs use deterministic collision seeds. Within a pair of comparisons, even a small change in radius or particle birth time can change the proposal process because its physical encounter rate depends on volume and population. We record whether the proposal stream agrees across the two propagation cases. Final consecutive iterations must agree on the proposal stream and accepted counts as well as the field and endpoint values. In each calculation the positive local energy and current bound from the previous study is reevaluated using the wave actually received. [Conservation argument](../../HDBLAST_RESPONSIVE_EXPANSION_20261202/ceiling/)

Changing just the radial geometry in the propagation calculation raised the finest original launch's received fluence by 0.00007369% and its endpoint particle kinetic density by 0.00000146%. On the stronger launch the corresponding increases were 0.001964% and 0.000000710%. All 14 comparisons between prescribed and responsive radial geometry had the same collision proposal stream within each pair. Across the 28 propagated solutions, a fresh call to the radial solver recovered the field supplied to the particles to within 1.72 × 10⁻¹⁵ in absolute model field units at every saved time. At most four exchanges were needed for numerical closure.

## Energy received and energy stored

The wall-frame incident fluence is twice the integral of the squared incident field over shell proper time, evaluated exactly for the piecewise-linear input at the particle steps. The record gives its three components, the maximum particle kinetic density attained anywhere on the sampled history, and the allowed density under the noncontracting-shell bound. The integrated energy emitted by the tube uses its own physical radius and proper clock. This outer energy is measured per unit solid angle and includes the varying tube area. It has different units from the wall-frame fluence. The stored initial fields and work done during expansion also enter the energy budget.

The `matched_launches` records compare endpoint densities on each particle sample. Since spatial volume scales as the cube of the radius, integrating the local density over the shell gives the total charged-particle kinetic energy on that time slice. The code also solves for the minimum incoming fluence that the stronger launch would need even to permit its paired original launch’s endpoint density, holding the first-formation conditions and matter model fixed. A waveform achieving the target would also have to satisfy the full evolution equations.

The highest-resolution run in each launch uses 8,192 particle time steps, up to 8,192 sampled pairs around the population reached on the parent trajectory, and the finest inherited radial mesh. Runs at three radial resolutions, two particle sample sizes, three time resolutions and three collision seeds on the middle radial mesh show the numerical sensitivity. [Machine-readable results](results.json) · [Reproduction driver](run.py)

## A closed-form check of the required incident fluence

Let the candidate local kinetic density be k, initial field energy density U, birth energy budget B, charge-current budget Z and incident fluence F. The previously derived inequalities require both F ≥ max(0, −C), where C = U + B − k, and √F + √(F + C) ≥ d, where d = (k − B)/√Z. At the energy-only minimum, the left side of the latter inequality equals √|C|. If d is larger, solving for √F gives the stronger minimum

$$
F_{\min}=\left(\frac{d^2-C}{2d}\right)^2.
$$

We apply the test to both kinetic-only and rest-inclusive birth budgets, retain the larger minimum, and compare to direct numerical inversion of the original upper bound. For the finest stronger launch, energy conservation alone requires about 0.008046. The current and radiation constraints raise that requirement to about 0.008991. The quoted multimillion-fold ratio uses the very small incident fluence during the post-formation interval as its denominator. It describes energy arriving at the shell during that interval. Converting this threshold into an amplitude for the early pulse would require calculating the state that a different pulse prepares at first formation.
