# From each incident record to a turn or a pressure obstruction

## What changes

Use the [after-crest shell equations and input definitions](../HDBLAST_AFTER_CREST_20261213/inclusion.md). The contact state, potential, coupling $b_s$, incident amplitudes and gravity equations are unchanged. The old crest position $D=.0012$ is denoted by $d$ here. **In this study $D$ is the channel round trip**. At contact the channel is at rest and $\phi=u=r=0$. We remove both the earlier damping term and the fluid supplied by it. Replace them by the force and density of the [internal line](channel.md), with
$$
 \dot\phi=u,\quad
 \dot u=2b_s j-(3H+b_s^2)u-V_\phi-h-f,\qquad
 \dot r=hu-4Hr .
$$
The return flux toward the prescribed source, $(j-b_su)^2$, is retained. Set $j=0$ immediately after the last sample, even if the last amplitude is nonzero. No return in the internal channel modifies that prescription.

For $\alpha=a/a_0$, $ds=dt/\alpha$, $v=\alpha u$, and $v=0$ for negative $s$, use
$$
 h=\gamma u+h_m,\qquad
 \gamma=z/\alpha^3,\qquad
 h_m=\frac{2z}{\alpha^4}\sum_{kD\le s,\ k\ge1}(-R)^k v(s-kD)+\delta,\qquad
 |\delta|\le10^{-6}.
$$
For a fixed end $R=-1$, for a free end $R=1$. The code uses $R=0$ to omit delayed terms for $D=10$ because $s<9/.94<10$ through every reported event. Either end is therefore allowed for that length. The exact line has $\delta=0$. Both [finite oscillator prescriptions](cutoff.md) with $N\ge10^{13}$ lie within this force allowance on their own histories. Finite approximations may already differ slightly before the ideal echo. A semi-infinite line with no incoming disturbance agrees with the long-line prediction until the limit of the enclosed calculation.

## Simultaneous error bounds

As in the [earlier interval calculation](../HDBLAST_AFTER_CREST_20261213/inclusion.md), $L=1/a^2$, $Z=r+u^2/2$, $e_0=V+Z$, and
$$
 \dot L=-2LH,\qquad
 \dot H=-L-2H^2+4V+2V^2-2Z^2-(1+e_0)u^2-j^2-(j-b_su)^2+\delta_H .
$$
Allow $|\delta_H|\le4\times10^{-10}$ and $|f|\le4\times10^{-9}$. The acceleration error follows from the same completion of squares because the new $r$ enters the shell with zero trace. The [new wave proof](waves.md) gives a tighter density and trace allowance than needed for that reduction. Both one active mode and the specified two-mode preparations are included. Their restrictions on seed, shape, subtractions, and fixed momentum cutoff apply throughout.

Argue on contracting prefixes, stopping at the first zero of $H$, the pressure checkpoint or the first possible violation of the following bounds. Require regularity, $t\le9$, $.94\le\alpha\le1$, $-.03\le H\le0$, $0\le V$, $|V_\phi|\le17$, $|u|\le.2$, $E_+\le.02$ including positive wave energy, and $\int|V_\phi|dt\le15.5$. On the same prefix, first bound the channel force error provisionally by $10^{-6}$ and the quantum terms by the above allowances. The line on the actual path has energy below .020002 by the channel energy equation and the force error. The return bound then closes the wave estimate. The cutoff estimate on that path closes the force error. This is a simultaneous continuation argument. In the kinetic correction prescription the bounded acceleration follows directly by collecting its positive inertia coefficient as in the cutoff proof.

For the numerical step use $|b_s|\le151$, $|j|<5$, $z\le2$ and at most six returns. Then $|h|<7$ and $|v_s|<6400$. The provisional derivative caps for $L,H,\phi,u,r$ are $.004,1300,.2,6400,2$. In particular
$$
 |\dot u|\le1510+(151^2+.09)(.2)+17+7+4\times10^{-9}<6400,\qquad
 |\dot r|\le 7(.2)+4(.03)(.02)<2.
$$
For $\dot H$ use $|(j-b_s u)|\le35.2$ and the prefix bounds. The code checks the entire tube on every step and the running upper sum for the potential slope integral. It requires $e_0<.0199$, which leaves room for the wave density. Nonnegative channel energy follows from the action for each allowed physical solution. We intersect the endpoint with that bound. The potential is nonnegative on the tested position range. The verified strict inequalities preclude a first violation. The line has a causal solution interval by interval in $s$. The finite systems have smooth oscillator equations with positive kinetic coefficients. The shell evolution is piecewise regular with continuous state and bounded coefficients on these prefixes. A discontinuity in the external amplitude changes derivatives only.

## Replaying the delays

[enclose.py](enclose.py) checks the prescribed input bytes and compiles [enclose.cpp](enclose.cpp). The previous [outward interval methods](../HDBLAST_AFTER_CREST_20261213/inclusion.md#3-how-the-interval-integrator-works) for the potential, coupling, state tubes, incident averages and crossing tests are retained. They require binary64 arithmetic with nearest rounding, gradual underflow, and no fast math or contraction. These are computer-assisted inequalities with human derivations and tests. There is no formal proof assistant certification.

1. Advance in proper time through each linear incident segment, accumulating a channel-clock interval using $ds=dt/\alpha$. After cutoff advance in specified channel-clock steps. An interval for the corresponding proper step is obtained first from $.94\le\alpha\le1$ with slack and then intersected with the step times the enclosed local $\alpha$ range. This permits interval uncertainty in the geometry without shifting the delayed pulse by the accumulated uncertainty in proper time.
2. Store the channel-clock interval swept by each completed step and the whole range of $v$ on that tube. For each delay take the hull over every overlapping stored interval, including zero when the query straddles contact. Ordered forward pointers drop an interval only after its upper limit lies strictly below the new query. No interpolation of delayed velocities or derivatives is required. Steps are shortened near delayed copies of the pulse. Extra overlap enlarges the bound.
3. In the speed update include the local term $-\gamma u$ in the smooth part. Its state derivative along the path is $3H\gamma u-\gamma\dot u$. The memory and quantum forces are integrated by their **range** on the step. No time derivative of the delay or cutoff discrepancy enters. In the energy equation use $\gamma u^2+h_m u$. The interval for $r$ can include negative values inside the step. Physical nonnegativity is used at completed endpoints.
4. Continue through a candidate zero only for histories still contracting. Require the entire enclosure of $\dot H$ to be positive from the first candidate step through an endpoint with strictly positive lower $H$. Any still contracting path at that endpoint would contradict its enclosure. The recorded event hull contains each first zero. Positive derivative implies a local expanding interval. No assumption on a later expanding solution is needed.
5. A blocked result uses the [previous pressure inequality](../HDBLAST_AFTER_CREST_20261213/pressure.md). The checkpoint satisfies $C-A L/L_0<-\sqrt{2C}H$ with $A=.0452588$, $C=.0512035968$. Starting from the last occurrence of that negative rate before a proposed first turn gives a radius no larger than at the checkpoint. The comparison then contradicts recovery. This exclusion assumes the same regular gravity, $0\le V\le.01272$ after the checkpoint to the proposed turn and radius fraction at least $10^{-4}$ there. It is independent of a small-wave approximation after the checkpoint.

## Data conventions

[events.csv](events.csv) has 48 rows. Test names gentle and steeper cover full closed parameter boxes. The point50 and point80 rows repeat the central choices for tighter bounds. The two input resolutions are separate prescribed histories. The 48 rows overlap and do not count independent observations. Parameter choices followed exploratory calculations.

$t$ is proper time from contact, $s$ is channel time from contact. Turn times bracket the first upward crossing. For blocked rows the proper upper time is a deadline for the checkpoint, and the listed $s$ range brackets that checkpoint. Echo columns bracket the proper time of $s=2$ for the short channel. The long channel has no such echo. The energy columns give $\alpha^4r$ at a turn. For fixed ends $E\ge z\phi^2/D$ even for finite truncations. A positive lower bound can round down to zero. Empty cells carry no assertion. Decimal endpoint bounds are rounded outward to six places.

[snapshots.csv](snapshots.csv) encloses the state at five specified channel times by taking the hull over all tubes touching each time, before the earliest possible event. The [signature checks](signature.md) use the rounded data. The independent [reduced control](line.md) uses a different proper-time origin and a different criterion for stopping on a contracting history.
