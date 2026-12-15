# What mass scale do the examples require?

[Study guide](README.md) · [Mass and timing table](later.csv) · [Force calculation](radiative.md) · [Heating bound](cap.md)

**At the benchmark coupling it takes at least 155 species to keep all masses below a trial bulk scale across the 40 strong-drag histories.** We chose 160 to see what changes when that test passes. It leaves little separation of scales. This is a diagnostic within HDblast. It cannot establish a physical cutoff or the existence of any of these species.

## Comparing masses

Use the trial scale $M_5=(M^2 m_\phi/0.02)^{1/3}$ from the length identification $M^2=M_5^3 L$ and $m_\phi L=0.02$ in natural units. Here $M$ is the reduced four-dimensional Planck mass. Require $m_{\psi i}=h_i|\Phi|<M_5$ from exit through the first turn. For a fixed $g=\sum_i h_i^2/(8\pi)=0.01$ the exit alone requires

$$
 N>8\pi g\,\Phi_e^2/M_5^2 .
$$

Indeed each squared coupling must be smaller than $M_5^2/\Phi_e^2$. Equal couplings minimize the largest mass and attain the corresponding integer threshold at exit. The field magnitude decreases from exit to zero, then grows up to the turn. [later.py](later.py) checks that every sampled turn has smaller magnitude than at exit. Only the excursion through this turn is tested.

The right side ranges from 146.899 to 154.715 rounded outward over the 40 strong histories. The minimum integer varies between 147 and 155. For the sampled equal-coupling cases, the [mass ratios](later.csv) span the following ranges at prior drag 0.30, rounded to three decimals.

| Species | Exit mass divided by $M_5$ | First-turn mass divided by $M_5$ across eight rates |
|---:|---:|---:|
| 1 | 12.120–12.438 | 1.187–4.621 |
| 30 | 2.213–2.271 | 0.415–0.844 |
| 160 | 0.958–0.983 | 0.227–0.366 |

At the one-species transfer maximum on the grid, the mass at the turn is still 2.235–2.266 times the trial scale. The [return calculation](return.md) for this example is formal. A small turn mass in the 30-species example would miss the larger mass at exit. Passing this comparison for 160 species does not check loop corrections, an earlier phase, a species-dependent cutoff, or the higher-dimensional theory.

The intermediate species are far from equilibrium by assumption. If 160 relativistic Dirac species were in equilibrium at the visible temperature, they would add $160\times4\times7/8=560$ effective degrees of freedom. The entropy conversion using 106.75 would have to be reconsidered.

## The problem that remains at 160 species

For equal couplings at fixed $g$, the [minimax force residual](radiative.md) scales as $1/N$. Even on the interval from 2% to 4% of the exit amplitude, it is roughly 1,896–1,996 times the target force for 160 species at prior drag 0.30. These are the smallest possible **maximum** relative errors after fitting the mass and quartic term on that interval. They do not apply at every point separately. The slow-variation estimate on the prescribed quadratic trajectory increases by $\sqrt{160/30}$ from the 30-species case and stays below 0.056 at this benchmark.

Columns **exit_mass_ratio**, **turn_mass_ratio**, **min_species** and **loop_residual_04** in [later.csv](later.csv) give the individual checks. [Allowing much smaller couplings](cap.md) tests the cost of suppressing the force correction in the same static model. Additional bosons, changing couplings or a different potential would require a new calculation.
