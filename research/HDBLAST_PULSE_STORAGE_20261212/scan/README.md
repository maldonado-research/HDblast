# Sensitivity to direct heating, particle motion and field parameters

A small amount of incoming energy diverted into immediate radiation can prevent the field from reaching the crest. Keeping the baseline potential, pulse and couplings fixed, **1%** direct radiation permits the field to cross and the shell to turn. **1.5%** direct radiation leaves the field short of the crest on its first ascent. The simulations stop at the first reversal of a failed climb. Later encounters with the barrier are outside this comparison. These discrete tests do not establish a unique threshold.

## Letting the particles move

Let $b$ be the direct fraction of incoming power going to radiation. The remaining captured energy creates an isotropic population with a common comoving momentum magnitude. Its physical momentum is $p=4.7M_0 q/a$, with dimensionless input $q$ and $M_0=M(0)$. This specifies the same comoving momentum for particles born at different times even while the mass changes. Their instantaneous squared speed is $w=p^2/(p^2+M^2)$ in light-speed units, and pressure is $P_B=wB/3$. Differentiating the single-particle energy at fixed comoving momentum yields the trace factor $1-w$ in the work term. The particle sink uses the common receiver clock, independent of momentum.

$$
\begin{aligned}
\dot B&=(1-b)F-[(3+w)H+\lambda]B-c(1-w)Bu,\\
\dot u&=c(1-w)B-V'-(3H+\gamma)u,\\
\dot r&=bF+\lambda B+\gamma u^2-4Hr.
\end{aligned}
$$

Here $c=-d\ln M/d\phi$ and $u=\dot\phi$. The receiver acceleration equation uses the same pressure, replacing $3B$ by $(3+w)B$. For the late expansion the mass is constant after the coupling shuts off. In addition to dilution and decay, particle energy per survivor scales as $\sqrt{(1-w_{25})/(1-w)}$ relative to the cut at time 25. This factor follows directly from $M/\sqrt{1-w}$. [Equations and implementation](../field/check.py) · [Broad distribution test](../spectrum/README.md)

With no direct radiation, $q=0.010$ permits a turnaround while $q=0.015$ fails the first climb. Testing both changes together at $b=q=0.004$ gives minimum radii of 4.603610 and 4.603622 for the center and offset pulses. Both sustain expanding solutions to the time-5,000 cut with a radiation share above 99.99%. At $b=q=0.008$ both first climbs fail. Thus in these examples changing two inputs together can defeat a solution that survives each individual change at even larger values. [Recorded cases](results.json)

## Other controls

At fixed $q=b=0$, the center launch succeeds through time 25 at the tested coupling strengths 4,000 to 9,000. Strength 3,000 fails its first climb. Damping 0.4 reaches the inward radius cut at 4.1, while 0.6 gives a temporary bounce followed by a maximum. The tested damping values 0.8 through 2 permit expansion through time 25. All seven sampled crest positions from 0.0009 through 0.0018 also pass that short test. The one-at-a-time runs end at a first failed ascent, a contracting cut, a maximum, or time 25. Only the successful joint tests and main reference cases receive the longer integrations here.

The separate height controls in the primary record illustrate why sufficient delivery by itself can fail. With $A=0.01260$ the field crosses and the receiver reaches the inward radius cut without rebounding. At $A=0.01265$ it rebounds. At $A=0.01285$ it still rebounds. At $A=0.01290$ the field fails its first climb. All these controls hold the remaining model constants fixed, including the curvature of the descending side. [Center height scan](../field/results.json) · [Other controls](check.py)
