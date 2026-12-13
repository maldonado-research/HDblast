# Does the current drain the scalar or feed a longer wave?

The questions have different answers. Within the stated assumptions we can exclude a large drain of the scalar into waves and particles through a specified time. The much smaller transfer between individual waves depends on which fields can respond.

## A limit on energy transfer

In the [earlier experiment](https://doi.org/10.5281/zenodo.25140746) charges sensed only the long wave in one control. The short wave then grew until the scalar stopped climbing at $s=742135$ and $735681$ for pulses 0 and 1. Those launches had the same energy split as here, with 0.1% of a very small magnetic seed in harmonic 12 and 99.9% in harmonic 3. Each rolling scalar amplifies the fields on a contracting shell.

Now let the full electric field produce pairs. In a finite band on the three-sphere, the [transported energy bound](band.md) gives

$$
 \frac{\epsilon}{\alpha^4}\left(D+\sum_n W_n\right)<3.9\times10^{-23}
 \qquad (0\le t\le .002).
$$

Here $D$ and $W_n$ are scaled comoving particle and wave energies. The left side is density in shell units. For $300000\le s\le.002\lambda\simeq905082$ the scalar velocity exceeds .118. Even with the wider band, waves and particles together carry less than $5.6\times10^{-21}$ of the scalar kinetic density during that late interval. This ratio uses the tighter unrounded bound. The scalar reaches between 17.4% and 22.7% of the distance to its potential crest by the deadline. Its subsequent fate is open.

The proof compares the minimum energy of particles produced along a large electric impulse with the maximum work the scalar can supply. Even if the field reverses repeatedly, the impulse has to pass each intervening projected value at least once. At the chosen trial excursion, the particles would require over 246 scaled energy units while the entire sector has fewer than 192 available. This is a contradiction at a hypothetical first crossing. Neither number is a measured energy.

This argument covers the two specified incident signals at two stored resolutions. It allows both curl signs through magnitude 16, gradients through degree 16 and collisionless motion in the retained fields. It requires a lower bound on local production, zero mean signed initial momentum, retention of the particles and consistent global work. The [simpler local result](excursion.md) also examines reduced production and weak coupling. The bound does not cover every possible particle theory. In particular, one electrically invisible direction defeats the central premise.

## How far into the spectrum does that conclusion reach?

A [second proof](motion.md) uses the physical Lorentz force and bounds field variation over each particle’s accessible region. No particle can travel .000427 radians before the deadline. The proof averages over birth sites and uses a growing limit on the electric impulse. **The no-turn conclusion extends through harmonic 1200**, with a weaker density limit of $1.85\times10^{-15}$ in shell units. Even at this cutoff the waves and particles carry less than $2.7\times10^{-13}$ of the scalar kinetic density on the late interval. With a cutoff of 512 the no-turn result holds even at one thousandth of the assumed rate floor. This is a bound on a family of models, independent of the numerical runs with at most seven components.

## What the two waves do

The [coupled simulations](model.md) use two smooth modes, with charged particles accelerated locally. In one geometry the two fields have their largest magnitudes along the same circle. In the other, the two circles are disjoint. $K_3$ measures cumulative work by the long mode on the current. A negative value means that the current has returned energy to that mode. These are wave work units, without the density multiplier $\epsilon/\alpha^4$.

| Pulse | Clock $s$ | Coincident maxima | Disjoint maxima |
|---:|---:|---:|---:|
| 0 | 470400 | −2.384 × 10⁻¹³ | +3.496 × 10⁻¹⁴ |
| 1 | 470400 | −2.894 × 10⁻¹³ | +5.941 × 10⁻¹⁴ |
| 0 | 525600 | −1.507 × 10⁻¹¹ | +1.017 × 10⁻¹¹ |
| 1 | 525600 | −1.234 × 10⁻¹¹ | +1.595 × 10⁻¹¹ |
| 0 | 650936.388 | −1.604 × 10⁻⁸ | +1.899 × 10⁻⁶ |
| 1 | 687314.184 | −4.154 × 10⁻⁷ | +9.845 × 10⁻⁴ |
| 0 | 745008 | +4.957 × 10⁻⁶ | +2.855 × 10⁻³ |
| 1 | 745008 | −1.041 × 10⁻⁵ | +2.093 × 10⁻³ |

The first four comparisons were chosen during analysis. The next two use the times of earlier two-region reversals purely as common clocks. In the coincident cases the cumulative work changes sign again. For instance, in pulse 0 it is still negative at $s=705360$ and positive at the end. The largest sampled density of waves plus particles across these four trajectories is below $3.70\times10^{-27}$. These trajectories end earlier than the analytic bound.

Why can the current supply energy? With coincident maxima, the long electric coefficient passes down through zero near $s=438303$ and $431101$, yet the projected currents are still positive, about $3.60\times10^{-11}$ and $3.65\times10^{-11}$. Earlier particles remember where they were produced. An [independent first variation](response.md) separates that memory from the change of direction of the momenta. The [nonlinear angular argument](imbalance.md) gives a necessary imbalance in births for negative radius-weighted work while the short coefficient keeps one sign.

## What fails when the field space grows

At the first short crest near $s=431700$ and $424466$, **61.87% and 61.90% of the squared spatial current norm** lies outside the two retained modes. This measures a projection error. It cannot be read as a percentage of missing energy. The retained work can balance exactly even in the presence of a large omitted current. The [pure short-wave decomposition](closure.md) and [forced-response test](restart.md) show why harmonic 14 and a longitudinal field are priorities.

In [44 restarts](release.md), holding the scalar and radius histories fixed while recomputing the fields and current, adding those two components makes all four $K_3$ values positive at $s=525600$. With seven components the long wave gains energy in the disjoint geometry and loses it in the coincident geometry. Both signs are reversed relative to the two-wave calculation. **No direction of energy transfer to the long wave can yet be assigned to the full theory.**

## Checks and limitations

* The [54 coupled runs](results.json) include two-region and isolated-wave limits. In the four archived endpoint comparisons the maximum absolute difference is below $3.5\times10^{-13}$. Varying time step, spatial grid, launch resolution, production cutoff and initial transverse momentum across the eight mixed variants changes the first eight work values by less than .0141% relative to the primary values. The independent linear calculation agrees within .0026%. See [compare.py](compare.py).
* The [trajectory integration](local.md) and [transport estimates](paths.md) address particles moving on fixed histories. The estimated direct corrections are below 7.1% of the numerical local magnitudes at four selected late endpoints. This does not control subsequent feedback on the fields.
* A [Dirac calculation](rotation.md) with the same electric magnitude and different turning rates tests a weakness of the source law at selected momenta. It supplies no integrated lower bound on the quantum current. See [related work](context.md).
* An adequate next test needs a conserved current, the electric constraint, transport and a widening band evolved together from contact. The highest retained positive harmonic already matters in the seven-component restart. The scalar energy result also needs a production floor justified in that evolving field. None of these calculations establishes irreversible heating, a successful hot universe or a higher-dimensional origin for it.
