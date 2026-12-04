# Charging three oscillators on a gravitating shell

At the instant a radiation port could first open without prescribing a finite incoming field on a blank exterior, the smooth interaction has placed **0.00064736 to 0.00066024** into the slow oscillator per copy. The calculation covers two original source preparations and ten allowed initial geometries. All twenty exceed the previous 0.0006 energy comparison at coupling ratio 0.96. Reducing that ratio to 0.90 produces 0.00056895 to 0.00058026. The ordinary linear spring produces 0.0000062480 to 0.0000063149.

## Stress and equations

The proposed apparatus consists of homogeneous, isotropically distributed, co-located oscillator energy on the closed shell. Its material properties are fixed by the specified radius scaling. There is no separate original high-frequency emitter in the exterior. We evolve one copy, or two identical copies, whose total density sources the shell geometry. We use the dimensionless units of the parent junction model; per-copy oscillator energy is integrated over a unit of comoving solid angle. The closed exterior has constant mass parameter $\mu$. We take the positive root of the unsquared normal junction condition as in the parent. Evolution covers only the charge and free-coast intervals.

For canonical coordinates $(Q_i,p_i)$ set $X_i=Q_i/\sqrt a$, $P_i=\sqrt a\,p_i$. The proper oscillator Hamiltonian per copy is $E=T+V$, with $T=\sum_i P_i^2/2$. In addition to the three quadratic potentials the original lower-frequency donor couples to the slow receiver through $-gY f(X_1)$. The smooth model uses $f(X)=\sqrt{X^2+\epsilon^2}-\epsilon$. The signed-force control uses $f(X)=X$. All parameter values, including the dimensional smoothing length, are held fixed as the shell moves. The fractional coupling is $g/(\Omega_1\omega)$ and the at-rest initial energy is $U_0=0.9781151496823585$ per copy.

The canonical equations in the scaled variables, lapse one on the shell, are

$$
\dot X_i=P_i-H X_i/2,\quad \dot P_i=-\partial_i V+H P_i/2,\quad
\dot E=H\left(T-\tfrac12\sum_iX_i\partial_iV\right).
$$

For $\kappa$ copies the density and pressure follow from changing the physical volume at fixed original canonical coordinates,

$$
e=\kappa E/a^3,\quad p=\frac{\kappa}{3a^3}\left(\tfrac12\sum_i X_i\partial_iV-T\right),
\qquad \dot e=-3H(e+p).
$$

The interaction contributes to both $e$ and $p$. We solve $\dot a=aH$, $\dot H=a^{-2}-3(1+e)(e+p)-2\mu/a^4$ and check $H^2=e(2+e)+\mu/a^4-a^{-2}$ separately. This evolution is regular at a turning point. The energy records give the geometric work on each bare mode and on the interaction, the signed nonlinear work on the two interacting modes, and the independent total $-\int 3a^3Hp\,d\tau/\kappa$.

## Allowed initial geometries

| At the full per-copy charge | One copy | Two copies |
|---|---:|---:|
| Allowed $\lvert H\rvert$ at $a=2,\mu=4$ | 0.509389 | 0.740845 |
| Minimum $\lvert H\rvert$ at $a=2$ for $\mu\ge0$ | 0.097352 | 0.546673 |
| Positive radius giving $H=0$ at $\mu=0$ | 2.064894 | 3.973461 |

We follow expanding and contracting signs of both fixed-radius roots, and the unique positive radius satisfying $a^4-2\kappa U_0a^3-(\kappa U_0)^2=0$ for a zero initial expansion rate at $\mu=0$. The six fixed-radius comparisons in the JSON independently hold the geometry constant to recover the original oscillator benchmark. For a finite charge, assigning the original empty-shell triple $a=2,H=0,\mu=4$ would violate the constraint.

## Events, units and scope

At the sixth zero of the donor displacement we disconnect the interaction, which has zero energy there. The slow energy at that instant is recorded both before and after the switch. All three modes then evolve freely on the same moving, gravitating shell until $g_1P_1+g_2P_2$ reaches its first zero. The change in a decoupled mode's energy over this interval is the signed mechanical work associated with expansion or contraction. Both switches are prescribed. This stage ends at the current zero and contains no emitted wave.

The raw positions for all three oscillators use the same unit $X_*=\sqrt{2U_0}/\Omega_1$ and the raw momenta use $\sqrt{2U_0}$. Both have order high donor 1, high donor 2, slow receiver. The energy quadrature entries are $(\Omega_i X_i,P_i)/\sqrt{2U_0}$, so the second donor's displacement quadrature is **four times** its raw scaled position. Each bare energy is $U_0$ times the squared norm of its quadrature pair. The slow phase is $\operatorname{atan2}(P_s,\omega Y)$. The stored scaled current has the same zeros as the physical current and differs by a common normalization. A plain opening into a blank wave field at such a zero provides continuous initial boundary data. Its first time derivative generally differs from the initially zero interior derivative. A differentiable corner needs a physically specified smooth opening or an initially matched wave profile.

The shell radius and expansion rate respond to the preparation energy. This local completion therefore changes the permitted initial geometry and the state available when radiation could begin. A subsequent transfer into the original five-dimensional emitter would need stress, energy, geometry and characteristic data matched across a physical surface. The result here supplies charged states for testing such a transfer.

Run `python -I moving.py --input <rectifier-results.json> --output moving-results.json` with NumPy and SciPy. The 66 cases are integrated at two time resolutions. The solver checks the two event orderings, the work balances and the Friedmann residual, as well as positive enthalpy, the dominant-energy inequality and the exterior metric function on a fixed sampling grid. [Numerical record](results.json) · [Source code](moving.py)
