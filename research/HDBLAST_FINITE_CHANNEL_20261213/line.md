# Can a reflection alone change whether the shell turns?

**Yes in this reduced calculation.** A disturbance enters an initially quiet channel. The scalar has identical dynamics until the first returning signal. With a fixed far end both incident records give a turn into expansion. With a free far end both instead reach a state from which a regular turn is excluded. Both ends conserve energy, yet changing the sign of the returning wave changes the outcome.

This test uses a homogeneous shell, a scalar and an internal channel. It omits the electromagnetic modes, charged states and any independent damping or heating term. The two incoming histories remain prescribed. The calculation leaves the physical choice of boundary condition open.

## Numerical comparison

Use channel impedance $Z=1$, round trip delay $D=2$ and either $m=.05$ or $m=.08$ in the quadratic part of the [scalar potential](../HDBLAST_AFTER_CREST_20261213/control.md). Keep the incident amplitude piecewise linear in proper time from contact, then set it to zero immediately after its last sample. Reflected power back toward the incident source continues. The table uses the finer input files. Both input resolutions give identical classifications.

| Descent parameter $m$ | Channel | Signal 0 | Signal 1 |
|---:|---|---:|---:|
| .05 | Fixed end | Turn 3.54731 | Turn 3.54954 |
| .05 | Free end | Blocked 13.97950 | Blocked 14.27991 |
| .05 | No return | Turn 3.73516 | Turn 3.72902 |
| .08 | Fixed end | Turn 4.48242 | Turn 4.44950 |
| .08 | Free end | Blocked 10.45718 | Blocked 10.58120 |
| .08 | No return | Blocked 15.07356 | Blocked 15.29563 |

Times in this table are **proper model units after the last sample**. A turn is the first upward crossing of zero expansion rate with positive derivative. Blocked means the contracting shell reached $M/a^2=1.01$, where $M$ is the gap mass. Different events are being timed. Contraction may have become irreversible before the blockage checkpoint. The runs stop at the first event and do not establish sustained expansion.

For example, in the finer signal 0 file with $m=.08$, all three cases reach the first echo with $H=-.00602932$ and $\phi=.02963346$. At the turn with a fixed end the scalar has reversed direction and has $\phi=.00710313$. The channel can give energy back to the scalar.

## Shell and channel equations

Use the contact data and conventions of the [fluid control](../HDBLAST_AFTER_CREST_20261213/control.md). Replace the fluid and constant friction by a channel of density $r$ whose work on the scalar has either sign. Its pressure $r/3$ follows from the [specified action](channel.md). Put $\alpha=a/a_0$, use $ds=dt/\alpha$ with $s=0$ at contact and let $v=d\phi/ds=\alpha u$. Here $t$ is proper time, $u=\dot\phi$ and $a_0$ is the radius at contact. This conformal clock has no extra frequency factor.

Let $R=+1$ for a free far end and $R=-1$ for a fixed far end. Use $R=0$ as a separate reference with no returning wave, meaning the energy remains in a channel extending away indefinitely. Let $p$ denote the outgoing amplitude $A$ of that derivation, with $p(s)=0$ for $s<0$. Define
$$
 p(s)=v(s)-R p(s-D),\qquad
 h=Z\alpha^{-4}[v(s)-2R p(s-D)] .
$$
The proper time equations are
$$
 \dot u=2bj-(3H+b^2)u-V_\phi-h,\qquad
 \dot r=hu-4Hr .
$$
Here $j$ is the incident amplitude, $b=b(\phi)$ is the port coefficient in the earlier control and $V$ is that control's cubic ascent with a smooth joining segment to the quadratic descent. The symbol $D$ in this note denotes the echo delay. The field crest remains at .0012. The no-return force is $h=Z\alpha^{-3}u$, so it differs from the previous constant friction even before any reflection.

Set $e=V+u^2/2+r$, $F=j^2$, $L=(j-bu)^2$ and $H=\dot a/a$. The receiver still obeys
$$
 \begin{aligned}
 \dot H&=a^{-2}-2M/a^4-(1+e)(3u^2+4r)-F-L,\\
 \dot M&=-2a^4[(1+e+H)F-(1+e-H)L],\\
 \dot e&=F-L-H(3u^2+4r),\\
 H^2&=e(2+e)+M/a^4-a^{-2}.
 \end{aligned}
$$
The channel force cancels from the total energy identity. The channel energy obeys
$$
 \frac{d(\alpha^4r)}{ds}=Z v(v-2Rp(s-D))=Z[p(s)^2-R^2p(s-D)^2].
$$
Thus the finite channel stores $Z\int_{s-D}^s p(x)^2dx$, and the no-return channel stores $Z\int_0^s p(x)^2dx$, both in comoving units. For the fixed end $v=p-p(s-D)$, so $\phi=\int_{s-D}^s p(x)dx$ and $\alpha^4r\ge Z\phi^2/D$. Both reflecting cases exhibit negative transfer rates while channel energy remains nonnegative. A model of heat would need further assumptions.

**Why the blocked state excludes a later turn.** The potential used here is nonnegative for every scalar position. With the incident signal off, $M$ is nondecreasing as long as $H<0$. Hence once $M/a^2>1$ during contraction, the constraint implies
$$
 H^2\ge (M/a^2-1)/a^2>0 .
$$
A first regular zero is impossible under these assumptions, including when the scalar changes direction. This is an analytic consequence of reaching such a state on the exact constraint. Reaching the state is a numerical result.

## Computation and checks

The [driver](line.py) reads the four [archived records](../HDBLAST_PAIR_SOURCE_20261213/previous/inputs.zip) after verifying the input digest. Run **python -I -B line.py**. The [event table](line.csv) has 24 rows covering the two records, their two resolutions, two potential choices and three channel laws. Its first three state columns refer to $s=D$. The [sampled histories](line_history.csv) use the finer records and finer solver, recording contact, cutoff, every .05 conformal units and the event. In both files $s$ counts from contact and $t$ counts from the cutoff. The energy column is $\alpha^4r$.

* Through the incident signal we take one or two classical Runge–Kutta steps per linear segment and accumulate conformal time. All input knots are retained. The solver then advances in successive delay intervals with DOP853. Each interval is split at the phase of the original cutoff and at .05. On the returning copies of the input interval, the maximum step is the conformal input duration divided by 192 or 384. The next two segments use maximum steps .0002 and .02, both halved on refinement. Relative and absolute tolerances change from $2\times10^{-10},2\times10^{-13}$ to $2\times10^{-12},2\times10^{-15}$.
* The history of $p$ uses cubic Hermite interpolation. The first segment uses the original conformal input grid including any midpoint refinements. The other two use 1,000 and 2,000 subintervals, doubled on refinement. Derivatives come from $v'=\alpha^2(\dot u+Hu)$ and the delayed spline. The solver uses dense output to populate these grids. No interpolation crosses the cutoff jump in the incident drive.
* At history points we compare the evolved channel energy to the integral of the square of the stored piecewise cubic, evaluated by polynomial antiderivatives. We also compare its cumulative integral from contact with a separate running variable. The largest sampled discrepancy in either check was below $3\times10^{-10}$ locally. The sampled channel density stayed nonnegative. The largest sampled absolute residual in the junction constraint or integrated shell energy was below $10^{-11}$.
* At reported endpoints the largest absolute change divided by the larger of one and the absolute refined value was below $10^{-8}$ on solver refinement and $10^{-5}$ on input refinement. These are numerical checks. A proof of channel passivity does not enclose trajectories or guarantee event classifications. The cases were selected after exploring different delays and have no statistical interpretation.
