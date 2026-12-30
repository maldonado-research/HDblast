# Which measurements are worth keeping?

[Study](README.md) · [Original score](timing.md) · [Separation check](distance.py) · [Two-reading examples](two_readings.py) · [Numerical cross-check](validate_distance.py)

**Retain the particle-count coefficient at duration 0.15 and the work slopes at both durations.** These three quantities distinguish the four specified classes over the tested grids and delays. Each choice of just two of the four original quantities has a counterexample if the numerical grid is unknown. This result concerns the finite set of calculated responses. An untested state can imitate them.

## The test

For each preparation use the vector

$$
 y(d)=(C_{0.15}(d),L_{0.15}(d),C_{0.20}(d),L_{0.20}(d)).
$$

Here $C$ measures the leading probability of [odd counts at levels 2 and 4](odd.md), and $L$ measures [leading work](work.md). One candidate preparation must use the same delay at both durations. Allow a competing explanation its own delay. For example, a control with a delay of 0.07 may be compared with an offset pulse at 0.08. Both delays range independently over $[0,0.16]$, which includes the physically available interval on the assumed radiation wall.

There are four classes. Free vacuum has a single constant response. Each of centered, control and offset contains six curves, one per numerical grid. For every pair of different classes take **all** pairs of curves, including pairs from different grids. This gives $3(6^2)+3(6)=126$ squares of delays. Apply exactly the same test separately to the original states and to the [mean-energy-8 mixtures](timing.md), with vacuum kept as a separate reference.

For any retained coordinates, measure the maximum absolute difference in their stated numerical units. A lower bound on this distance over every square gives a worst-case measurement allowance.

| Readings retained | Original distance exceeds | Matched distance exceeds |
|---|---:|---:|
| All four | 4.10 | 0.84 |
| Short count, short work, long work | 3.30 | 0.75 |

For example, in the matched comparison a measurement within 0.375 in each of the three coordinates of a supplied curve cannot also be that close to any different class. Compare against each entire class by minimizing over template and delay. Report an unmatched measurement if no candidate fits the tolerance. This rule assumes the same units and ideal leading coefficients. A different error model changes the usable margins. It is an exploratory design selected after the [old score](timing.md) failed. There is no sampling or model error estimate here.

## Why two can fail

[The checker](two_readings.py) gives 67 intersections between the control and offset curves. For the matched mixtures every choice of two coordinates fails even at fixed grid, with six examples per grid. For the original states there are five such pairs per grid. The remaining pair, the two work readings, has an intersection between the pilot control and wide offset. **When the grid is fixed and known**, the two original work readings alone separate the tested classes by more than 0.1. This distinction matters because numerical grids approximate one physical problem.

On wide, at duration 0.15 the original control and offset match both readings near delays 0.05662572 and 0.04994380. At duration 0.20 both match near 0.02984012 and 0.02309255 instead. Thus if delays are allowed to change independently between durations, even all four readings can be mimicked. The ambiguity examples lie within the [clock budget](budget.md).

These are statements about subsets of these four readings, not a lower bound on the number of arbitrary observables. The three-coordinate result also assumes a fixed delay within a preparation. It does not cover averaged responses from arbitrary delay distributions, interpolations between grids, different release schedules or uncertainty in the number of active modes.

## How the calculations work

Both rational checks start with the **same floating-point Fourier coefficients** from [odd.py](odd.py) and [work.py](work.py), including any vacuum mixing, interpreted as exact binary rationals. The guarantees apply to those resulting real functions. Neither the launch nor conversion of moments to Fourier coefficients is certified by this step.

* **Separation.** Set $d=0.16x$. Expand each complex exponential through degree 32. For a coefficient $z$ and frequency $k$, add $(|\Re z|+|\Im z|)|0.16k|^{33}/33!$ to the uniform remainder. Convert the power basis to Bernstein coefficients using the formula in [the entanglement calculation](pairs.md). Round down on a scale of $10^{12}$ and include one unit in the error. On each delay rectangle, disjoint coordinate intervals separated by more than the target distance prove separation. Otherwise halve the interval with larger response range using de Casteljau subdivision. Add 32 units of rounding allowance per subdivision. Every rectangle must be resolved. The final numbers in the table are deliberately conservative.
* **Intersections.** Let $F(x,y)$ be the two differences at the two candidate delays and $J$ the Jacobian of a degree-40 Taylor approximation at the tabulated center. The checker bounds the values, slope errors and second derivatives over a box of radius $10^{-9}$. It verifies the continuous map $h\mapsto h-J^{-1}F(\mathrm{center}+h)$ maps this box in displacement coordinates strictly inside itself. Brouwer's fixed-point theorem guarantees an exact zero inside. The rounded centers by themselves are illustrations.
* **Numerical check.** An independent constrained optimizer and a different Taylor subdivision estimate the closest four-coordinate distances at 4.18122 and 0.84635. These floating-point estimates agree with the rational lower bounds. Both calculations use the same moment tables.

Run the three scripts linked above with Python 3.12 and assertions enabled. Only the optimizer requires NumPy and SciPy.
