# Methods and cross-checks

## From the start of the pulse

Start with the two [autonomous switch](../HDBLAST_AUTONOMOUS_SWITCH_20261212/) design mixtures in two identical emitting shells, one on each side of the receiver. This uses the resistive donor load, not the short internal echo channel in the later [tensor test](../HDBLAST_SPREADING_TENSOR_20261212/). The source initially moves toward the receiver. The receiving shell starts at rest and contracts before first contact. These are prescribed, already excited sources. The experiment does not create them.

[pulse.py](pulse.py) checks the [historical inputs](inputs.sha256) and applies [the changes](receiver.patch) to a temporary copy of the autonomous solver. It reruns the moving sources, outgoing and returning radiation, gap gravity, field and receiver together. The controller, gravitational equations and time cuts are unchanged. The intermediate amplitude has its own differential equation and affects the density, pressure and transfer at every stage. The field starts from zero. For zero lag the code uses the instantaneous term directly. Both 8,192-step controls recover the original cut values of $a,H,\phi,u,\mu,r$ within $10^{-14}$ absolute.

On all 68 pulse histories the switch closes, the output vanishes at the cut, and the surfaces stay separated. The comparison cut is at donor time 1.25 times the switch target. All post-pulse event times start when that ray reaches the receiver, slightly after arrival of the last direct signal. Through this cut, the fastest finite rate, 10, produces only about **0.411% and 0.421%** of the weighted heat that instantaneous damping would give on those same two trajectories. [kernel.py](kernel.py) checks this comparison and the [finite-time inequalities](material.md) by direct quadrature at 2,048 steps. The denominator is not total incident energy.

| Pulse steps | Histories | Max energy error | Max junction error in mass units | Max radial diagnostic |
|---:|---:|---:|---:|---:|
| 2,048 | 16 | 6.46e−8 | 2.99e−5 | 2.19e−5 |
| 4,096 | 24 | 1.02e−8 | 5.02e−6 | 4.84e−6 |
| 8,192 | 24 | 1.15e−9 | 9.31e−7 | 1.39e−6 |
| 16,384 | 2 | 2.05e−10 | 1.94e−7 | 4.94e−7 |
| 32,768 | 2 | 2.21e−11 | 5.65e−8 | 1.62e−6 |

Rounded up. The final two rows cover rate 1 only. The first diagnostic compares $a^3e$ with net received energy and pressure work. The second compares the inferred and propagated gap masses. The last uses a finite difference on radial rays. Its increase at the finest resolution means we cannot claim uniform convergence of all diagnostics.

## Why the two surfaces stay apart after closure

Continue only with a perfectly absorbing pressureless donor and no later outgoing power. The [ingoing gap comparison](../HDBLAST_RETURN_FEEDBACK_20261212/post/README.md) applies also to a failed contraction. At the cut take $4.699<a_0<4.7$, $0.013<-H_0<0.014$, $9.42<\mu_0<9.47$ and donor $4.69<R_D<4.7$, $0.58<-v_D<0.66$, $\mu_D>9.4$. Both junction projections satisfy these inequalities. The numerical pulse supplies these bounds conditionally.

Until a first turn or $a^2=2\mu$, total $e_0<0.013006$ by the junction. Since $p\le e$, $e\le E=0.013006(4.7/a)^6$ in contraction. Also $a^2\ge18.84$. Hence $\dot a^2\le a^2 E(2+E)-1/2<0.55^2$, evaluating the right side at its smallest allowed radius for the upper bound. The donor recedes at proper speed above 0.58 and accelerates inward. At a hypothetical first contact in the regular exterior the common ingoing coordinate preserves that ordering of velocities, excluding a collision.

The bound $\dot H\le a^{-2}-2\mu/a^4<0.006661$ places a first turn after time 1.95. For the trapping comparison we use the **computed** first event times. In every case the first turn or radius boundary occurs after time 3.7. Thus the ingoing null coordinate interval from the cut at the receiver exceeds $3.7/[4.7(1+0.021+0.55/\sqrt{18.84})]>0.68$. In contrast, putting $c^2=R_D^2+v_D^2$ and $h_D$ for the donor's initial horizon radius, the earlier comparison gives a donor trapping interval at most
$[\operatorname{atanh}(R_D/c)-\operatorname{atanh}(h_D/c)]/(2c)<0.31$
using $4.69<c<4.75$, $R_D/c<0.993$ and $h_D>1.6$. The donor starts this comparison on an earlier ingoing slice. The receiver stays exterior on the computed histories. This reasoning assumes regular continuation to the indicated events and a nondecreasing gap mass. It does not resolve the interior after trapping.

## Propagation after the cut

[evolve.py](evolve.py) uses DOP853 in proper time with an event at each join of the scalar potential and a separate rate variable $H$ through the turn. The exact constraint would leave no choice at the cut. With a finite numerical residual, the main calculation keeps $H$ and adjusts $\mu$. The alternative keeps $\mu$ and takes the contracting root for $H$. The field `mu_correction` always reports the shift **needed if H were fixed**, regardless of whether it was applied.

Starting from a turn, we check for a maximum and follow any recollapse back to $a^2=2\mu$. A second turn would require separate review. Once the radius reaches 12 on the expanding branch the primary solver uses the positive junction root, with the sign checked by the [second solver](replay.md) on the other projection at the fine grids. The control and the response models both keep returning power to the bulk. The density, clock and mass conventions are given in [theory.md](theory.md). Through the radius boundary or radius 12 we integrate pressure work, mass gain, comoving heat and the three contributions to the change of $C$. The final one describes bulk leakage. For the archived detailed runs the largest absolute budget residual over those checks was below $8\times10^{-12}$.

At the 28 states from 8,192 or more steps, the two methods starting at the same corrected $H$ agree in classification. The maximum event-time discrepancy is below $9\times10^{-7}$ and the maximum absolute difference in the final $\ln a$ is below $5\times10^{-9}$. They share the pulse trajectories. These are numerical comparisons, not independent empirical replication.

## The sensitive case

| Steps | Time of maximum, fixing H | Time of maximum, fixing mass |
|---:|---:|---:|
| 2,048 | 31.636 | Expanded through 5,000 |
| 4,096 | 30.874 | 37.257 |
| 8,192 | 30.770 | 31.293 |
| 16,384 | 30.752 | 30.806 |
| 32,768 | 30.750 | 30.743 |

This is mixture 0 with rate 1. Both corrections show a turn and subsequent recollapse at every tested resolution from 4,096 upward. The 32,768-step maximum time differs by about 0.007 between corrections. At time 0.1 after the maximum the [radiation test](theory.md) is already strictly positive for the main 32,768-step solution. The event at roughly 39.68 is the later, simpler radius boundary. The calculations do not prove the continuum trajectory lies on this side of the transition.

## A local check with exact arithmetic

For the eight planned no-turn cases, take each main 8,192-step state at the crossing of $C=0$. [box.py](box.py) permits independent variations of $10^{-7}$ in $a,H,W,r,\mu$ about the stored binary values, restricted to physical states. Use lower endpoints of $W,r,\mu$ and $a$ to bound the coefficients of $F$ below and the upper endpoint of $a$ for the lower domain endpoint $k$. For the resulting polynomial $P$ with quadratic coefficient $A$, $P''\ge2A$. Its minimum is at $k$ when $P'(k)\ge0$. Otherwise $P(d)-P'(d)^2/(4A)$ is a lower bound using **any** trial $d$. In each box the lower bound exceeds $4\times10^{-7}$ while $a^2>2\mu$. The two exploratory cases at 0.75 pass the same test. This certifies a neighborhood in state space. There is no rigorous error estimate placing the exact pulse in that neighborhood.
