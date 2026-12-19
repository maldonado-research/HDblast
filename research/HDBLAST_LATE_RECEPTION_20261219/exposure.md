# How much radiation arrives during a finite exposure?

[Study](README.md) · [Spherical equations](radial.md) · [Instantaneous bound](bounds.md) · [Interval search](exposure.py) · [Independent integration](exposure_check.py)

A detector records radiation for a finite time. Optimizing one instant at a time would allow a different emission history for every reading. Here the source must follow **one schedule for the whole exposure**.

For a one-unit exposure starting at wall age 3.671418, the mean incident flux can be about **7.3962% higher** than the uninterrupted maximum-power reference. Limiting the rate of change of the arriving power fraction to two per wall time unit lowers that gain to about **5.6824%**. In the latter example the best schedule reaches full power a little **after** the exposure begins. It leaves the wall with about **12.46% less radiation density** at the end.

These ratios compare different solutions of the homogeneous model with adjustable pressure. They are conditional predictions in dimensionless units. The freedom to vary pressure is absent in the strictly stiff angular experiment.

## What the detector integrates

Let $t$ be receiver proper age from first light, $s=\tau_*$ the age at reception of the first ray that could have responded to a return, and $s<t_1<t_2<\infty$. Use the [spherical comparison family](radial.md) with common emission at maximum power up to $s$. On arriving rays write $0\le\alpha(t)\le1$ for the fraction of the instantaneous source limit. The retarded clock is strictly increasing on each history, so this can be preprogrammed. With receiver radius $a=1/z$ define
$$
 I_d=\int_{t_1}^{t_2}a^d Q\,dt
     =\int_{t_1}^{t_2}\alpha E_d\,dt
     =-\int_{t_1}^{t_2} W_d\,\dot\mu\,dt,\qquad 0\le d\le4,
$$
$$
 E_d=\frac{L(\mu) z^{5-d}}{2x^2},\qquad
 W_d=\frac{z^{4-d}}{2x},\qquad
 \dot\mu=-\alpha L(\mu)z/x .
$$
For $d=0$ divide by the duration to get mean flux per area. For $d=3$ this is incoming energy per solid angle. For $d=4$ it is the increment of comoving yield $Y=a^4\mathscr R$. Stored energy per solid angle changes by $I_3-\int H z Y\,dt$ because of expansion work.

## Two order comparisons

**Lowering the power before opening helps.** Compare two histories with $\alpha_2\le\alpha_1$ before $t_1$ and identical fractions during the exposure. From the [ordered histories estimate](bounds.md) their logarithmic radius difference $r=\log(a_2/a_1)$, $p=x_2-x_1$ and $m=\xi_1-\xi_2$ are nonnegative, $m$ is nondecreasing, and $r+p\le0.00105m$. Hence
$$
 \log(E_{d,2}/E_{d,1})\ge0.25m-(5-d)r-2p/1.588\ge0.244m .
$$
A genuine reduction before opening therefore increases the exposure whenever the shared schedule emits for positive duration within it.

**Raising the power during the exposure helps.** Now keep the same prehistory and let $\alpha_1\ge\alpha_2$ inside. Put $M=\mu_2-\mu_1\ge0$, with $M(t_1)=0$. Then $W_{d,1}\ge W_{d,2}>0$ and $\dot W_{d,2}<0$ since $z$ decreases and $x$ increases. Integration by parts gives
$$
 I_{d,1}-I_{d,2}
 = W_{d,2}(t_2)M(t_2)
 -\int_{t_1}^{t_2}\dot W_{d,2} M\,dt
 +\int_{t_1}^{t_2}(W_{d,1}-W_{d,2})(-\dot\mu_1)\,dt .
$$
All terms are nonnegative. The endpoint term is positive if the schedules differ on a set of positive duration. This resolves the possible trade between receiving energy now and retaining source mass for later in the same window.

**Unrestricted switches.** These two comparisons give the maximum by keeping the source off from $s$ to $t_1$ and at full power throughout the exposure. Both comparisons are strict up to changes on sets of measure zero. Choices after closing do not matter. This schedule preserves the higher cap when the exposure starts. Delaying the switch further loses more in the early part of the window than it can recover later.

## A finite rate of change

Assume an absolutely continuous control with $\alpha(s)=1$ and $|\dot\alpha|\le K$ for finite $K>0$. The bound applies to the **fraction on arriving rays per unit wall time**. It is a benchmark constraint, with no microscopic rate assigned. A bound in source proper time would transform with the varying redshift. A literal bound on surface pressure would also involve the changing source mass.

For fixed opening value $c=\alpha(t_1)$, the permissible range is $c_0=\max(0,1-K(t_1-s))\le c\le1$. Every feasible schedule lies above the following prehistory and below the following continuation, both attainable by the same continuous function,
$$
 \alpha_c(t)=
 \begin{cases}
 \max\{0,\,1-K(t-s),\,c-K(t_1-t)\},&s\le t\le t_1,\\
 \min\{1,\,c+K(t-t_1)\},&t_1\le t\le t_2 .
 \end{cases}
$$
The two comparisons show this is optimal at fixed $c$. The problem reduces to one scalar maximum. Continuous dependence on $c$ on the compact interval ensures existence.

**Neither endpoint can maximize the integral.** For clarity all order estimates below keep the times and $K$ fixed. On these finite intervals the state equations are Lipschitz on a compact regular neighborhood and the control enters linearly. An integrated absolute change $\delta$ in the fraction gives an $O(\delta)$ state change by the integral inequality for differences. Also $z/x$, $L$ and $W_d$ are bounded away from zero on the compared histories.

* Start at $c=1$ and lower it by $\epsilon$. There is a fixed subinterval of the final rising ramp before opening where the control falls by $\epsilon$. Thus $m(t_1)\ge C\epsilon$ for some $C>0$, since $\dot m\ge(\alpha_1-\alpha_2)z_2/x_2$. This gain in the cap persists across the window. The direct loss from the initial ramp inside the exposure has integrated fraction $\epsilon^2/(2K)$ for small enough $\epsilon$. The linear gain beats the quadratic loss.
* Start at $c_0$ and raise it by $\epsilon$. The added prehistory is confined to at most $\epsilon/K$ before opening, with height at most $\epsilon$. Its cost is $O(\epsilon^2/K)$. Compare the two continuations from the same modified opening state, temporarily allowing a jump there for the comparison. The higher fraction exceeds the lower by $\epsilon$ on a fixed early subinterval. Therefore $m(t_2)\ge C'\epsilon$ and $M(t_2)\ge(\min L)m(t_2)$. The positive endpoint term in the second comparison already exceeds the quadratic cost for small enough $\epsilon$.

For $K=0$ only uninterrupted full power is possible. If opening coincides with $s$, the value there is fixed. The interior result needs a genuine preparation interval, positive duration and positive finite rate limit.

The [strict concavity argument](concavity.md) proves uniqueness under these assumptions.

## Numerical example

Use $t_1=3.671418026706$, $t_2=t_1+1$, $K=2$ and $s\simeq2.23774287$. The last two columns compare closing states to uninterrupted emission. All ratios are evaluated at the same receiver ages.

| History | Mean flux per area | Flux ratio | Density ratio | Yield ratio |
|---|---:|---:|---:|---:|
| Uninterrupted | $8.3978854\times10^{-7}$ | 1 | 1 | 1 |
| Free switches | $9.0190101\times10^{-7}$ | 1.07396203 | 0.804622 | 0.804679 |
| Rate limited, $c=0$ | $4.7181418\times10^{-7}$ | 0.56182497 | 0.828657 | 0.828689 |
| Rate limited, $c=0.5$ | $7.6612431\times10^{-7}$ | 0.91228240 | 0.850907 | 0.850940 |
| Rate limited, $c=1$ | $8.8742694\times10^{-7}$ | 1.05672666 | 0.876015 | 0.876047 |
| Rate limited, $c\simeq0.988497$ | $8.8750891\times10^{-7}$ | 1.05682426 | 0.875403 | 0.875435 |

The last schedule resumes full power about 0.00575 after opening. Its gain over reaching full power at opening is only about **0.0098 percentage points** relative to the uninterrupted reference. The larger gain comes from saving mass earlier. The 7.40% mean gain for free switches can exceed the 6.31% instantaneous gain at opening because the later reference flux continues to fall and the ratio can increase. No extra energy source is introduced.

### How the numbers were checked

For any candidate interval $l\le c\le h$, take the prehistory of $l$ and the in-window continuation of $h$. A jump at the join is permitted for this upper estimate. By the two order comparisons this hybrid bounds every feasible integral on the interval from above. Every matched pair gives a lower estimate for the global optimum. [exposure.py](exposure.py) repeatedly subdivides the interval with largest upper estimate. At 128 Runge–Kutta steps per unit time, the best sampled and largest remaining upper ratios were about 1.056824263 and 1.056824462. The comparison of schedules is analytic. The bracket uses floating-point integrations and does not enclose the numerical error rigorously.

[exposure_check.py](exposure_check.py) uses a different state variable, independently finds the first return, and integrates each segment over a fixed unit interval with an adaptive eighth-order method. Complex-step differentiation includes the change in segment durations. A zero of the derivative occurs at $c\simeq0.98849691$. Central differences, step refinement and the interval search check the result. Rerun with Python 3.12 and SciPy as described in [checks](checks.md).
