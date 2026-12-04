# Independent late evolution of the prepared state

The late replay starts only when the same native shell reaches the matching radius with the neutral-density switch closed. It reads all wall fields and the slow oscillator transfer matrix from that launch. The initial receiver drive uses the measured oscillator energy and phase after the static preparation and coast. Each matched history has a nominal run and controls with the source port or the scalar's axial coupling removed.

The independent integrator uses $N=\ln(a/a_{\rm match})$ as time. It evolves the scalar displacement and its comoving momentum, comoving radiation and electromagnetic fields, signed gravity and bulk mass, and both oscillator quadratures. With $e,p$ the shell energy density and pressure, $u=\mu/a^4$, $G=H^2+a^{-2}-V_0(2+V_0)$ and $M=e^{4N}u$, the gravity equations are

$$
G_N=-6(1+e)(e+p)-4u-4P_n,\qquad M_N=-4e^{4N}[P_n+(1+e)J/H].
$$

The clock contributes its pressure $(2\lambda/3)qg_N XB$ to $p$. The solver tracks the Friedmann residual, shell energy, and oscillator energy, including expansion work and both output ports. It compares the first positive saddle crossing, first radiation majority, maximum uninterrupted radiation-majority expansion, bulk-mass boundary and terminal radius/time against the proper-time calculation. One e-fold requires continuous majority while the radius increases by a factor $e$. The first-majority energy diagnostic divides the gross incoming energy $\int 2a^3 I^2\,d\tau$ since the match by $a^3R$ at that event. Radius, energy and time use the parent study's dimensionless units.

All four native preparations reached the match with the switch closed. The centered preparation crosses the barrier and sustains a radiation majority at both resolutions. An early, brief recrossing of the 50% threshold makes the first majority time slightly earlier than the start of the longest interval. On the eightfold grid that interval begins at $\tau=2.38162$ and continues through the endpoint at 12.

| Native grid | Center first saddle time | Center first majority time | Time at one continuous e-fold | Longest majority span (e-folds) | Offset available density / barrier at $\tau=12$ |
|---|---:|---:|---:|---:|---:|
| Fourfold | 0.782617 | 2.373169 | 9.983000 | 1.103090 | $1.85180\times10^{-9}$ |
| Eightfold | 0.782874 | 2.373942 | 9.983780 | 1.103054 | $1.85239\times10^{-9}$ |

The offset trajectory stays in the initial well on both grids. All eight controls (four source-port removals and four axial-coupling removals) stay below the saddle through the endpoint. Recorded event times and radii agree with the proper-time solution to better than $1.5\times10^{-9}$ relative, and majority spans differ by at most $1.5\times10^{-9}$ e-folds.

## Where the radiation energy comes from

Let $v=\dot q$, $K=v^2/2$ and $F_a=2\lambda gBX$. Two shell energy identities follow from the homogeneous field and damping equations,

$$
\begin{aligned}
\frac{d(a^3K)}{d\tau}&=a^3[-V'v+F_av-\Gamma v^2-3HK],\\
\frac{d(a^3R)}{d\tau}&=a^3[\Gamma v^2-HR].
\end{aligned}
$$

Both $K$ and $R$ start at zero in the late model. The replay integrates each term independently on every accepted log-radius step up to the first majority. Potential-force work includes the varying volume weighting of the rolling field. Expansion pressure work accounts for the radiation's subsequent dilution. The two-sided signed incoming flux uses $2a^3(I^2-O^2)$, where $O=X-I$. The signed flux can be negative when the shell returns energy.

At the first majority in the centered, eightfold case, gross incident energy since the match is $5.268\times10^{-6}$ of the radiation energy at the event. Signed net incident energy is $-0.010985$ on that same scale. The potential force does $+1.49014$ units of work, the axial force does $-0.011034$, damping transfers $1.048443$ into radiation, and radiation pressure work uses $0.048443$. The remaining kinetic energy is $0.251970$ and kinetic pressure work is $0.178694$. The initial disturbance triggers conversion of energy stored in the prescribed potential.

## Can a failed trajectory cross later?

On an expanding continuation with nonnegative bulk mass, fully open clock $g=1$, the same passive source, and no additional incident waves, the available density below the saddle is

$$
W=V(q)-V_0+K+R+S+2E(x_s^2+u_s^2)/a^3 .
$$

Here $S=k(X^2+B^2)/2$ is sheet energy, and $x_s,u_s$ are the source's physical quadratures, normalized to per-copy launch energy $E$. Adding the shell and two-source balances cancels the mixed flux $4IX$ and gives

$$
\dot W=-2X^2-H(3v^2+4R+4S)-4EH(2x_s^2+u_s^2)/a^3\le0 .
$$

For $x=q/F\le b$ write $\delta=b-x$. The exact excess $V-V_0=A x^2[b(2-b)/12+(2-b)\delta/6+\delta^2/4]$ is nonnegative. If $W$ falls below the barrier, continuity rules out a first future crossing on that branch. Dust dilutes monotonically, keeping the switch fully open. The bound $H\ge [V_0(2+V_0)-a_{\rm end}^{-2}]^{1/2}$ holds up to any hypothetical crossing because $\mu\ge0$ and $e\ge V_0$. It bounds the remaining displacement of the original scalar, whose velocity falls as $a^{-3}$, and verifies that its potential stays flat. This is a classical homogeneous result with the specified external and geometric conditions.

Run `python -I late_check.py --joint joint-results.json --output late-check-results.json` with the combined JSON emitted by the joint native calculation. A row ending before the match or opening its gate earlier records the native stopping reason and stays outside the late continuation. The calculation uses a homogeneous shell and modeled radiation with density $R$.
