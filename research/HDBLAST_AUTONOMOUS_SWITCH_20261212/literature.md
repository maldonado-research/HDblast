# How far can the returning wave slow the switch?

The switch can give energy to the pulse or take some back. Its final kinetic energy alone cannot tell us if it stopped along the way. We can test for a hidden reversal by tracking how strongly the wave pushes the switch throughout its travel. These checks apply to the resistive load. The [second wave model](line.md) adds a separate force.

## Two checks on a complete history

Use the notation of [the donor equations](mechanics.md), with initial speed $V(0)=1$. The endpoint equation fixes a signed integral at every time $t$ on the donor clock,

$$
\int_0^t (U-S-\gamma w)\,ds=h(Z(t))D(t)-D(0).
$$

If the switch closes, the integral becomes $-D(0)$ even if waves keep arriving. For the lower mixture this is about $-0.02962948$ for either sign. A calculation using only the powers $U^2$ and $S^2$ would miss this check. Conversely the integral reaching that value is insufficient to establish closure since $D$ itself may cross zero.

For the **freely moving switch**, take a fixed final time $T$. Count the entire load energy $H_{\rm load}$ through $T$, including any energy received after closure. Define

$$
J_Z=\int_0^T \frac{h_Z^2 D^2}{\gamma}\,ds,
\qquad C=\frac{\sqrt{H_{\rm load}J_Z}}{2K_0},
\qquad a_V=\sqrt{1+W_Z/K_0},
$$

where $W_Z=\int_0^T h_Z V D w\,ds$ is work **on** the switch. Hence $a_V=|V(T)|$. Set the integrand of $J_Z$ to zero outside the transition. The apparent singularity at the open end is removable. For $r=(Z_f-Z)/(pZ_f)\in(0,1)$, the identity $1-h=(1-r)^3(1+3r+6r^2)$ gives

$$
\frac{h_Z^2}{\gamma}
=\frac{900r^4(1-r)(1+h)}{(pZ_f)^2(1+3r+6r^2)} .
$$

Integrate the absolute value of $2K_0\dot V=h_Z D w$ and apply Cauchy–Schwarz to the factors $h_ZD/\sqrt\gamma$ and $\sqrt\gamma\,w$. The total variation of the signed velocity satisfies

$$
\int_0^T |\dot V|\,ds \le C.
$$

If the switch ever stops, the variation is at least $1+a_V$, since its velocity changes from 1 to zero and then to its final value. Thus $C<1+a_V$ excludes even a temporary stop. Under this condition $V(T)=a_V$ and, for **every** $s\in[0,T]$,

$$
1+a_V-2V(s)\le |1-V(s)|+|a_V-V(s)|\le C,
\qquad V(s)\ge v_{\min}^{\rm bound}=\frac{1+a_V-C}{2}.
$$

For $T=1.25 Z_f$ and $p=1/3$ the switch coasts to $2Z_f/3$ at unit speed. It has $7Z_f/12$ left in time to travel $Z_f/3$ in position. A lower bound above $4/7$ therefore guarantees closure by the cut. The argument uses no sampled minimum or detected closure time.

| Lower mixture, $K_0=0.01$ | $C$ | $a_V$ | Lower bound on $V$ | Minimum sampled $V$ |
| --- | ---: | ---: | ---: | ---: |
| $\eta=-1$ | 0.1620 | 0.9557 | 0.8969 | 0.9557 |
| $\eta=+1$ | 0.5170 | 0.7095 | 0.5962 | 0.7078 |

Values use the [4,096-step calculations](4096.json), rounded for display. The velocity bound exceeds $4/7$ for all eight reference runs. In the second row the simpler bound $V\ge1-C$ would give only 0.483. Including final kinetic energy makes the difference. The [double-null calculation](rays/) at 128 cells in each of eight windows reproduces both lower bounds to four decimal places.

With $K_0=0.001$ and the same lower mixture, the test is inconclusive for **both** signs. For $\eta=-1$ we get $C\simeq1.79$ and $1+a_V\simeq1.46$, and the switch closes. For $\eta=+1$ the values are 2.65 and 2.25, and the switch runs back out. These examples show why the criterion works in one direction only.

In [the calculation](switch.py), look for `signed_area`, `initial_D`, `heat`, `switch_norm2`, `control_work` and `speed_bound` (the value $C$). The inequalities are exact under the local laws. Their numerical evaluations use approximate histories, without interval enclosures. This is a consistency check after evolution. Its inputs are model quantities, and the result gives no probability of a cosmic event.

## Checking a smaller budget in shorter intervals

The test can resolve some of those inconclusive cases if we keep track of **when** the work happens. Divide the travel from the onset of switching to $T$ into 16 nearly equal time intervals. Round each cut down to a solver node. Up to the first cut $s_0$ the switch coasts at unit speed. On interval $[s_i,s_{i+1}]$ use the increments of load heat and $J_Z$ to form $C_i$. Let $a_i=\sqrt{1+W_Z(s_i)/K_0}$ using cumulative work through that cut.

A stop in this interval would require $C_i\ge a_i+a_{i+1}$. If every interval passes the strict opposite test, the initial positive sign persists. The same variation argument now gives

$$
V(s)\ge b_i=\frac{a_i+a_{i+1}-C_i}{2}>0,
\qquad Z(T)\ge s_0+\sum_i b_i(s_{i+1}-s_i).
$$

Run `python -I -B segments.py` for the five $K_0=0.001$, $\eta=-1$ cases below. [The script](segments.py) uses 4,096-step histories and Simpson quadrature. It uses the position-dependent coupling and oscillator history, without reading the velocity samples, detected event or final position as a closure test.

| Mixture | Lowest interval bound on $V$ | Lower bound on $Z(T)/Z_f$ |
| --- | ---: | ---: |
| −1.134765625 | 0.4581 | 1.0417 |
| −1.10 | 0.4916 | 1.0550 |
| −1.12 | 0.4728 | 1.0475 |
| −1.15 | 0.4422 | 1.0355 |
| −1.17 | 0.4200 | 1.0270 |

All five estimates put the switch past the closing position. The switch coasts freely after crossing. These bounds use simulated inputs and round to four decimal places. This additional check was designed after inspecting the trajectories. It is separate from the [earlier predictions](protocol.md). It addresses switch motion only.

## Connections to earlier research

* [Jarzynski, Deffner and Rahav, Eq. 8](https://arxiv.org/html/2607.07843#Sx1.E8) identify the work delivered by a freely moving source with its loss of kinetic energy. With inertia $2K_0$ that sign convention gives $-W_Z$. The useful comparison here is between a moving source and an imposed trajectory. No equilibrium distribution or fluctuation theorem is assumed. The limit of infinite inertia at fixed initial speed would violate this donor's finite energy budget.
* [Lin, Eqs. 6–9](https://arxiv.org/html/1806.00816#S2.E7) shows why a derivative coupling can disappear from the energy in velocity variables yet contribute the derivative of a whole product to the wave equation. The force on the moving switch and the resistive load here require additional assumptions.
* The [December TOE study](https://doi.org/10.5281/zenodo.25113144) varies the independent volume and bath coordinate before eliminating the waves. Its [power identity](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/8d4953eddac7b1ed0d207297f972c671f02cfa99/checkpoint_2026_12_12/wave_capture/WALL.md#variation-power-and-pressure) includes work by interaction pressure. Here the independent coordinate is $Z$, and its reaction force carries the missing work. The TOE calculation concerns a reservoir on the receiving shell. Its echo times, pressure and late expansion results do not apply to the present donor.
* The [earlier changing-mass calculation](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/8d4953eddac7b1ed0d207297f972c671f02cfa99/checkpoint_2026_09_06/dynamic_eft_review.md) identified prescribed driving and omitted backreaction as limitations. The [AntiMatter budget test](https://github.com/maldonado-research/AntiMatter/blob/69c01f5e3fb6567933383cbaca8b1760371c34d8/research/AM1231/v1.23.1/v1.23.1_efficiency_energy_frontier.md) separated a necessary kinetic-energy condition from successful conversion. Here too, one must pay for the initial motion and test the evolution separately. No particle identification, numerical efficiency or physical scale is imported from either study.
