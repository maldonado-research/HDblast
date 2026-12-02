# Why runs with the same emitted energy separate

In the inherited shell model a scalar field $\phi$ controls when neutral parents can decay. Its velocity is $\pi=d\phi/d\tau$, where $\tau$ is shell proper time. Decay opens at $\phi=0.53$. Before that happens the scalar crosses two intervals in which it moves freely apart from the effect of expansion. Between them and after them, its coupling to the shell’s electromagnetic field changes. The work done during those short intervals helps explain why equal-energy waveforms give different outcomes. All numbers here use the dimensionless units of the parent solver. [Parent shell and scalar equations](../../HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/prior/coupled/joined_forward.cpp) · [Inherited launch configuration](../../HDBLAST_AXIAL_ENERGY_ORIGIN_20261202/launch/)

## An earlier arrival can lose more speed

For example, compare the reference and a 1% shorter waveform, launched at the same time with the lower of the two energy budgets. The shorter waveform pushes the scalar to the first preparation edge earlier and with more speed. It nevertheless exits preparation *slower*. The table gives the nominal-grid values at each gate. Work is signed energy per local volume for this scalar degree of freedom.

| Quantity | Reference width | Width times 0.99 |
| --- | ---: | ---: |
| Shell time at preparation entry, $\phi=0.36$ | 4.958 | 4.457 |
| Scalar speed entering preparation | 0.00408 | 0.00807 |
| Potential energy released during preparation | 0.0500 | 0.0500 |
| Electromagnetic work on the scalar during preparation | −0.00415 | −0.01367 |
| Expansion work on the scalar during preparation | −0.00249 | −0.00214 |
| Speed leaving preparation, $\phi=0.37$ | 0.29452 | 0.26163 |
| Speed entering final release, $\phi=0.5265$ | 0.10641 | 0.08041 |
| Furthest point of first release excursion in this test | 0.52950, release completed | 0.52707, turned back |
| Potential energy released on that excursion | 0.06100 | 0.00108 |
| Electromagnetic work on that excursion | −0.05562 | −0.00427 |
| Expansion work on that excursion | −0.00042 | −0.00005 |

On the shorter run, the fall in potential energy and the scalar kinetic energy available at release entry together cover only the losses up to the turning point. The neutral-parent mass has yet to rise there. On the finest spatial grid, preparation electromagnetic work is −0.01371 versus −0.00417. The order of the gate speeds and the release outcomes agree with the nominal grid. The reference scalar continues through release and reaches the decay threshold. A 1% *longer* pulse at this budget misses preparation entirely before the radius cutoff. Each comparison uses the energy actually emitted by the moving source. [Run outcomes](../scan/) · [Per-run scalar histories reduced to numerical diagnostics](results.json)

## Scalar displacement on the plateaus

On $[0.05,0.36]$ and $[0.37,0.5265]$, the inherited potential $V$, electromagnetic coupling $K$ and neutral-parent mass ratio $R=m_{\rm parent}/(2m_{\rm daughter})$ are constant. The neutral driving interaction has also ended. The scalar equation reduces exactly to

$$
\dot\pi=-3H\pi,\qquad P=a^3\pi=\mathrm{constant},\qquad
\phi(\tau)-\phi_s=\pi_s J(\tau),\qquad
J(\tau)=\int_{\tau_s}^{\tau}(a_s/a)^3\,d\tau'.
$$

Here $a$ is the shell radius and $H=\dot a/a$. To compare two widths we follow each from its own first upward crossing of the same gate, for the same elapsed shell time. The time window ends when either trajectory first leaves that plateau or reaches the simulation cutoff. The difference in displacement has the exact symmetric decomposition

$$
\Delta(\pi_s J)=
(\pi_s-\pi_{s,0})(J+J_0)/2
+(\pi_s+\pi_{s,0})(J-J_0)/2.
$$

The two terms measure the difference in entry speed and the difference in the subsequent expansion history. At the lower budget on the nominal grid, width times 0.99 advances an extra 0.00290 on the first plateau compared with the reference. Its entry speed accounts for +0.00219 and its expansion history for +0.00071. On the second plateau it falls behind by 0.01569. The entry-speed contribution is −0.01759 and expansion offsets +0.00190. These terms reconstruct differences along the computed trajectories. Changing the source generally changes both terms. The JSON names the reference used for each common-onset or matched-centroid pair.

## Work on an evolving shell

After the neutral drive, the averaged parent action gives a comoving rest inventory $Y$ and local mass-work coefficient $Y/a^3$. The scalar equation on the rising or falling steps gives the exact differential balance

$$
d(\pi^2/2+V)=\tfrac12(E^2-B^2)\,dK -3H\pi^2\,d\tau -(Y/a^3)\,dR.
$$

$E$ and $B$ are the local shell fields. Each result records the balance up to the first scalar turnaround, completion of the step, or the last available preformation state. The inherited parent defines formation by the first accepted step with positive charged daughter rest. Threshold crossings in this analysis use linear interpolation between recorded states. The recorder accumulates the work terms by trapezoidal quadrature at *every accepted step*, then saves a sparse time series including both sides of each crossing.

For the final $0.5295\le\phi\le0.53$ interval only the mass varies. Multiplying the scalar equation by $a^3$ gives an independent momentum check,

$$
d(P^2/2)=-Y a^3\,dR.
$$

The energy required in this interval depends on the shell radius. During monotonic expansion with conserved $Y$ and increasing $R$, $Y a_s^3(1-R_s)$ is a lower bound on the integrated cost of reaching threshold. The JSON gives the actual integrated fraction of entry $P^2/2$ spent, the remaining fraction and their closure error.

## A forecast using only the state just before release

The preparation field coupling falls during release from $K_s=3400.04$ to $K_f=2.54$. The inherited model interpolates the reciprocal coupling, $1/K(s)=1/K_s+s\Delta q$, with $\Delta q=1/K_f-1/K_s$ and smooth release fraction $0\le s\le1$. The scalar potential falls by $0.061s$. Freeze the electric displacement $M_s=K_s E_s$, magnetic field $B_s$, and shell radius at entry. Omit radial forcing, expansion work, and neutral mass work through the short release. The scalar kinetic energy remaining at release fraction $s$ is then

$$
C(s)=\pi_s^2/2+(0.061-\tfrac12 M_s^2\Delta q)s
+\tfrac12 B_s^2[K_s-K(s)].
$$

This follows by subtracting the change in sheet energy $M_s^2/(2K)+K B_s^2/2$ from the available scalar energy. The function $C$ is concave because $K(s)=1/(1/K_s+s\Delta q)$ is convex. Starting with positive velocity, $C(1)>0$ allows the model with frozen fields to traverse the whole release. If $C(1)<0$, the first zero gives a turning point. The code converts the root back to $\phi$ using the exact inverse of the parent’s smooth step. All inputs to this forecast come from the release-entry state and fixed model coefficients. The sign and position can be checked against subsequent fully evolving dynamics.

At the lower energy budget on the nominal grid, the width times 0.99, 0.999, 1 and 1.001 cases give margins −0.30608, −0.00965, +0.01018 and +0.02705. The two shorter runs turn and the others complete release. For width times 0.999 the forecast puts the turn at $\phi=0.5278595$, compared with $0.5278743$ in the evolving solver. The three higher-budget nominal cases that reach release also give the correct sign for their first excursion. Across all 48 primary runs, 33 reach this step. The sign agrees for those 33 first excursions, including 15 completions and 18 turns. The largest absolute discrepancy in the turning position is 0.0000149 in $\phi$, about 0.50% of the release width. Mesh repeats and matched pulses share a model and do not count as independent trials. The other 15 runs never reach the release entry before the stop.

**Targeted test near zero.** After inspecting these coarse cases, we selected three extra common-onset widths for the lower budget on the nominal grid. Linear interpolation of the rounded margins at 0.999 and 1 puts the zero near 0.99949 and predicts negative, positive, positive signs at 0.99945, 0.99950 and 0.99955. The three widths and those estimates were fixed before inspecting their results. For each extra run, first compare the interpolated margin to the frozen expression evaluated on its actual entry state. Then compare its sign and predicted turning position to the fully evolving solver. Interpolation is local, and the true transition width is uncertain because neglected work can matter when the margin is small. [Reproducible targeted test](stress.py) · [Results](stress.json)

| Supplemental width | Margin estimated from two coarse widths | Margin evaluated at release entry | Observed kinetic energy at release exit | First charged rest at shell time |
| --- | ---: | ---: | ---: | ---: |
| 0.99945 | −0.000726 | −0.000362 | 0.000835 | 6.22981 |
| 0.99950 | +0.000266 | +0.000633 | 0.001690 | 6.22327 |
| 0.99955 | +0.001257 | +0.001621 | 0.002574 | 6.22241 |

The first case is a false prediction of a turnaround. Its frozen model predicts a stop at $\phi=0.528789$. During live release the electromagnetic work on the scalar was −0.065459, compared with −0.066907 predicted by freezing the fields. That difference of +0.001448 exceeded the −0.000251 loss to expansion and changed the outcome. All three live cases crossed the decay threshold. We repeated the false negative on doubled and quadrupled spatial grids. The respective frozen margins are −0.000747 and −0.000791. The evolving shell exits with kinetic energy +0.000524 and +0.000489, and charged rest appears at shell time 6.23715 and 6.23841. The other two targeted widths were run at nominal resolution. This stress test shows a repeatable limit of the approximation near its zero. A precise transition width remains unresolved.

## A condition for remaining below threshold after the radius cutoff

For a run that ends on a flat plateau, take the nearest edge *in the direction of motion*. Call the remaining distance $g$, and let $\pi_*$ denote the terminal signed scalar speed. To get to that edge, the subsequent expansion must allow $J=g/|\pi_*|$. Define

$$
h_{\rm crit}=|\pi_*|/(3g).
$$

If $H\ge h_{\rm crit}>0$ thereafter, then $(a_*/a)^3\le e^{-3h_{\rm crit}(\tau-\tau_*)}$ and the edge cannot be reached in finite time. Within the plateau the velocity retains its sign, so the opposite edge cannot be reached either. This condition also applies when the field has turned around and is moving away from the decay threshold. It assumes the same scalar equation continues to hold. The simulation stops at radius 120. A future geometry with sufficiently slower expansion or contraction could violate the condition.

To check the idea on a piece of the trajectory that *was* simulated, the code applies the same calculation at the first outward passage of radius 30 before formation. For histories then on a plateau it also estimates the scalar position at the final recorded radius $a_f$ by holding the radius-30 value of $H$ fixed,

$$
\phi_{\rm estimate}=\phi_{30}+\frac{\pi_{30}}{3H_{30}}[1-(30/a_f)^3].
$$

This estimate uses only the radius-30 state and the specified final radius. This estimate is valid only while the field stays inside the same plateau. The results separately report the subsequent minimum sampled $H/H_{30}$, actual scalar endpoint and whether the field remained within the plateau. Of the 48 primary runs, 35 were on a plateau at their radius-30 passage before formation. In the 33 cases that remained there, the smallest entry ratio $H_{30}/h_{\rm crit}$ was 12.31 and the largest endpoint error of the constant-$H$ estimate was 0.00000553 in $\phi$. On the two delayed runs that later did form, the entry ratios were only 0.555 and 0.581. Both left the plateau and formed at radii 71.72 and 78.32. The terminal $H_*/h_{\rm crit}$ for the 33 stalled cases ranged from 728 to 18,492. Continued expansion above the computed floor is a sufficient condition. Its violation alone does not guarantee formation.

## Numerical closure

Across 92 recorded plateau segments, fractional momentum drift was at most $5.50\times10^{-11}$ and absolute displacement closure error at most $2.06\times10^{-11}$. The largest preparation or release work residual was $4.32\times10^{-5}$ of the sum of the absolute work, potential and kinetic terms. Among the 15 primary completions, the final mass step used between $2.31\times10^{-9}$ and $6.95\times10^{-6}$ of the available squared comoving momentum divided by two, and the momentum-balance residual stayed below $2.61\times10^{-11}$ of its entry value. These are numerical consistency checks within the specified model.

## Reproduction

Generate the histories with the parent study’s scan, then extract the scalar diagnostics.

```sh
python scan/run.py --traces /tmp/hdblast-width-traces --output /tmp/hdblast-width-scan.json
python mechanism/check.py --traces /tmp/hdblast-width-traces --output /tmp/hdblast-width-mechanism.json
python mechanism/stress.py --output /tmp/hdblast-width-stress.json
```

Run these commands from the study directory. The optional C++ recorder samples accepted solver states. Each raw history begins after the microscopic neutral drive and the analysis stops at the first accepted state with positive daughter rest or at the original simulation cutoff. The initial source and the earlier neutral-drive period are covered by the parent scan. [Recorder](recorder.hpp) · [Analysis](check.py)
