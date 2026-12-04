# Can the original emitter charge a reservoir and trigger its release?

The original five-dimensional emitter drives both scalar fields and the shell in this test. The new interaction turns on as the old scalar starts filling the potential. At both source angles the new field crosses a small barrier during filling, repeatedly returns across it, and reaches only about **1% of the distance to the true minimum** on the positive side. The old field subsequently retreats, the potential falls to zero, and the shell contracts to the inherited radius-1 stopping surface.

## Model

The extension starts at the original launch with $a=2$, $H=0$, $\mu=4$ and $q=\dot q=0$. It retains the original two-mode source energy and phase preparation, collar Maxwell and gravitational evolution, electromagnetic sheet, scalar $\phi$ and original matter sector. The single new scalar $q$ has canonical kinetic energy. Its late potential $U$ and parameters match the previous axial benchmark. Write $V_0=0.111$, $b=0.0003$, $A=12V_0/(1-2b)$, $F=\sqrt{Ab}/4$, $x=q/F$ and $q_b=Fb$. The potential, dimensionless ramp fraction and axial coefficient are

$$
\frac{U(q)}{V_0}=(1-x)^2\left(1+2x+\frac{3x^2}{1-2b}\right),\qquad
S(\phi)=\frac{V_{216}(\phi)}{V_0},\qquad W(\phi,q)=S(\phi)U(q),\qquad
h(\phi,q)=2\lambda q S(\phi).
$$

The quadratic factor in $U$ is strictly positive for real $x$. The old potential is nonnegative, and the canonical normalization makes $W(\phi,0)=V_{216}(\phi)$ exactly. The saddle at $q_b$ and minimum at $F$ exist when $S>0$. When $S=0$, the potential is flat in $q$. For the first ramp the inherited $S$ is zero below $\phi=0.004$ and smoothly reaches one at $\phi=0.012$. The primary coupling is $\lambda=200000$ in model units.

In the native normalization $X$ and $B$ are the local electric and magnetic fields. The scalar equations contain the two forces $h_q B X$ and $h_\phi BX$ and their respective potential gradients. The displacement equation contains the reciprocal term $-B(h_q\dot q+h_\phi\dot\phi)$. The conservative part of the total scalar work from this interaction is $BX\dot h$, with the opposite sign in the sheet. A damping term $4\dot q$ heats an explicitly tracked radiation fluid at rate $4\dot q^2$ per unit shell proper time. The shell geometry uses the full $W$, both kinetic energies and the radiation stress.

Two signed balances track how the reservoir fills and empties,

$$
W(t)=\int_0^t S_\phi\dot\phi\,U(q)\,dt'
     +\int_0^t S U_q\dot q\,dt',
$$

$$
\frac{\dot q^2}{2}+S[U(q)-V_0]+\int_0^t(3H+4)\dot q^2dt'
=\int_0^t h_qBX\dot q\,dt'+\int_0^t S_\phi\dot\phi[U(q)-V_0]\,dt'.
$$

A separate identity checks total shell energy against its two incident and outgoing wave ports and expansion work. Other diagnostics track emitter energy, both scalar fields' combined energy, the electromagnetic sheet, radiation and the Friedmann constraint. Work can return to the source or one of the fields. A peak in stored energy need not become heat.

## Native outcomes

| Quantity at the registered benchmark | Center | Positive angle offset |
|---|---:|---:|
| First positive-barrier crossing time, 8× | 0.014457539 | 0.014467376 |
| Radius at this crossing | 1.996961 | 1.996944 |
| Charged fraction $S$ at crossing | 0.8112% | 0.7737% |
| Actual potential $W$ at crossing | 0.00090044 | 0.00085876 |
| $W$ as a fraction of the shell energy at crossing | 0.7775% | 0.7459% |
| Largest positive $q/F$ reached | 0.009842 | 0.010024 |
| Highest $W$ later in this history | 0.090876 | 0.089856 |
| Peak radiation fraction $\rho_r/\rho$ | 2.3430% | 1.6865% |
| Time at the contracting radius floor | 0.765837 | 0.764108 |

The source first accelerates $\phi$ through the original gauge interaction. As $\phi$ rises, the same dynamical coordinate builds the reservoir and activates the axial coupling. The initial barrier crossing happens while $W$ is growing. The actual barrier height there is $S[U(q_b)-V_0]$, about $4.9\times10^{-14}$ at the center. Both mesh resolutions count **80 upward and 80 downward crossings** in each primary preparation while the potential is active. The center field first returns below the saddle near $\tau=0.01695$. The old field reaches its turning point near $\tau=0.03068$ and retreats below the activation range near $0.0504$. At the center, the signed axial work done on $\phi$ by the terminal state is about $-0.01569$, and the axial work done on $q$ is about $+0.002557$. The radiation share reaches its maximum at $a=1.85164$ under contraction. At $a\simeq1$, the same share is approximately 0.78%. The original source and Maxwell waves have exchanged energy throughout.

The two radial meshes have 96 and 192 early elements, each with four Lobatto nodes. Both are coarsened fourfold at $\tau=0.08$ according to the original prescription. For the two primary preparations their interpolated first crossing times differ by less than $2.6\times10^{-11}$. Mesh agreement concerns the observables measured here. The local gauge-gradient monitor converges more slowly than the energy ledgers, and its values and scale are included separately in the results.

## Controls and termination

The disabled model sets $\lambda=0$. The initially stationary $q$ then remains exactly zero as $U_q(0)=0$. The full equations reduce exactly to the published parent system. All four disabled runs reproduce the parent first ramp, reach $S=1$, and generate zero radiation from $q$ through $\tau=0.07$. Their published parent histories continue to the expanding radius-120 limit. The four controls here are directly recomputed through the first complete ramp.

A separate zero-energy emitter control keeps the benchmark axial coupling but sets the original emitter fluence to zero. With both source modes and matter fields initially at rest, the homogeneous field equations preserve their zero values. The earlier geometric mass $\mu=4$ remains in the closed-shell Friedmann equation $H^2=4/a^4-1/a^2$. The contracting solution from $a(0)=2$ is $a^2=4-\tau^2$ and $H=-\tau/(4-\tau^2)$. Both mesh runs check the geometry throughout the recorded interval and test whether the waves, original scalar, charging fraction, new scalar, radiation or neutral population acquire any amplitude. Both runs reach $\tau=0.5$, $a=1.93649167$ and $H=-0.13333333$. Every monitored wave, emitter and matter observable is exactly zero while $\mu$ stays at four. A hypothetical protected late source treated as a spectator exchanges no matter energy on its closed port. The control includes only the original bulk mass and emitter in its gravitational initial data.

The ungated calculation uses the same $W$ and a constant axial derivative, $h=2\lambda q$. At the center it reaches $q_b$ during the initial illumination while $S=0$. At this point $q_b$ is only a displacement marker. It subsequently reaches $q=F$ with the potential active during contraction. The native stopping criterion then brackets a zero of the minimum radial-gradient norm within the collar. The geometry beyond the first marginal sphere lies outside this calculation. The primary gated calculations reach the separate inherited cutoff $a=1$ with positive radial-gradient norm. Evolution to a singularity or a later expanding branch is unresolved. The benchmark assumes a phenomenological radiation fluid and a chosen axial coupling. Its outputs concern classical energy transfer in this model.

After the primary simulations, we repeated the gated center experiment at $\lambda=100000$ and $400000$ at both resolutions. Halving the coupling produces 53 up/down pairs, a maximum $q/F$ of 0.01181 and a peak radiation share of 0.933% before the radius floor. Doubling it moves the first crossing earlier, at only 0.5172% charge, and gives 109 pairs and a peak radiation share of 2.718%. Both meshes encounter a marginal sphere in this case at $a\simeq1.21532$. Neither sensitivity run reaches the minimum at $q/F=1$. The largest absolute energy-ledger residual across the complete suite is $3.96\times10^{-8}$ in the coarse doubled-coupling run. Its fine-grid counterpart is $1.25\times10^{-9}$. The primary fine-grid run residuals are below $5.2\times10^{-11}$.

## Replay

Run `python -I -B native/check.py --output /tmp/native-charge.json` from the study folder. The optional `--response-traces /tmp/forcing.npz` produces the two disabled center histories used in the response calculation. Required software is Python, NumPy and a C++17 compiler selected by `CXX` (default `g++`). The standalone runner authenticates the upstream emitter configuration, generated source and headers. The code reduces the step when the local axial or scalar-curvature frequency demands it and checks the inherited geometric termination criteria at every accepted step.

The JSON records individual signed work terms, interpolated crossing states, the event bracket and maxima. The small center curves use a fixed presentation-time grid. The first upward crossing is interpolated within a native step. $W$ at the crossing is evaluated from the interpolated fields, while cumulative work terms are interpolated independently. Their small interpolation discrepancy can exceed the tiny height of the shallow saddle. Barrier heights use the analytic difference $S[U(q_b)-V_0]$, and energy closure is measured on the accepted native states. The first downward return is interpolated on the compact output trace. [Native results](results.json) · [Original emitter preparation](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json) · [Previous release model](../../HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/native/)
