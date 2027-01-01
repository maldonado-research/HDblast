# How narrow must the receiving cone be?

For a single continuum, a receiving cone with $\sin\theta\le .08693$ (about $4.987^\circ$ from the normal) suffices to retain **more than 99%** of the opening comoving radiation through $H=.01$ if there is no transmission outside it. A fully open $5^\circ$ cone with no other transmission falls short. These are bounds on angular selectivity under the [earlier hot-era assumptions](../HDBLAST_RETURNS_20270101/channels.md). They also give a test for smooth transmission with some leakage.

## Which power counts?

Consider a stationary, passive, flux-normalized scattering problem with one propagating bulk combination across both faces at each frequency and tangential momentum. Include all other channels in a unitary scattering matrix. If all the other inputs are independent and at the wall temperature, the thermal emissivity into the bulk is
$$
 \sum_{j\ne B}|S_{Bj}|^2=1-|S_{BB}|^2=\sum_{j\ne B}|S_{jB}|^2=\mathcal A.
$$
This equality uses both the row and column norms, so it holds even for a biased internal junction. It requires a *single* external bulk channel in each block. A hot dump counts in the sum. A cold auxiliary sink would change the calculation. The equality compares stationary powers. It gives no force law for the driven field.

Use the [thermal power measure](../HDBLAST_RETURNS_20270101/opacity.md) with $\Theta=TL$, $x=\omega/\Theta$, $a=\cos\theta$ and $u=\sin\theta=|p|/\omega$, where $p$ is tangential momentum. Write
$$
 f(\Theta)=\int_0^\infty \frac{x^4\,dx}{24\zeta(5)(e^x-1)}
             \int_0^1 3u^2\,du\ \mathcal A(x\Theta,u).
$$
The angular weight follows by changing variables in $3a\sqrt{1-a^2}\,da$. Full transmission for $u\le d$ and zero elsewhere gives $f=d^3$. A normally incident coherent wave can carry finite power at $u=0$, a set of zero thermal measure. A matched channel there must still transmit the reverse thermal power for that mode.

## A sufficient budget including tails

Set $s=R/R_a$, $y=s^2H$ and $W=s^4r/r_a$. For the initial ranges below, it is sufficient to have a nonnegative envelope $f(\Theta)\le F(s)$ for $.989\le W\le1.001$ with
$$
 \boxed{\int_1^{3.5862} F(s)\,ds\le .0016995.}
$$
The following are separate ways to satisfy this condition.

* Any response with $f\le .000657$ throughout qualifies. For example, fully admitting $u\le .08$ leaves $.000145$ of the unfiltered power for the entire tail $u>.08$.
* Even if all directions are open up to $\omega=75$ in bulk units, an integrated thermal tail above 75 of at most $.000045$ of the unfiltered power at each state suffices. Indeed $\Theta\ge397/s$, $e^x-1\ge x$ and $\zeta(5)>1$ give $F(s)=(75s/397)^4/96+.000045$.

The sharp cones and bands are comparison functions. A real interface can be tested with its full response including sidelobes and transition regions. No exact angular or spectral cutoff is assumed realizable. A finite pulse has spectral tails. A finite aperture also introduces transverse spread. Passing the coherent waveform would require a separate amplitude and phase calculation.

## Proof with pressure and repeated visits

Take the [gravity and transport model](../HDBLAST_RETURNS_20270101/retention.md) with the wall energy above tension entirely in radiation at opening and no subsequent coherent signal. The opening radius exceeds $10^{26}$, $k=0$ or $1$, and the initial ranges are
$$
 \begin{aligned}
 H_a\in[h_0,h_1]&=[.12886025,.12886034],\\
 r_a\in[r_0,r_1]&=[.00826830,.00826831],\\
 B\in[B_0,B_1]&=[.1901646,.1901648],\qquad 399\le\Theta_a\le399.5 .
 \end{aligned}
$$
Here $B=15\zeta(5)\Theta_a/(\pi^5\,106.75)$. Assume regular evolution with the stated chart and stress conditions, free massless rays, instantaneous elastic specular reflection or absorption, no independent illumination or interior reflection, and the stationary thermal law applied locally. In units of opening comoving radiation let $Q$ be cumulative emission and $I$ cumulative recovered heat. With $P$ the total positive normal pressure,
$$
 W=1-Q+I,\qquad \Theta=\Theta_a W^{1/4}/s,\qquad
 \frac{dQ}{ds}=\frac{4B f(\Theta) W^{5/4}}{y},\qquad
 \dot y=-s^2(k/R^2+2r^2+P),\qquad dt=\frac{s\,ds}{y}.
$$

Provisionally take $y\ge .123$ and $.989\le W\le1.001$ through the first cut or first exit. Then $y\le h_1$, $s<3.592$ and elapsed time is below 49. Curvature changes $y$ by less than $10^{-48}$. The term $2r^2$ gives
$$
 y(s)\le h_1-\frac{(r_0\cdot.989)^2}{2h_1}(1-s^{-4}).
$$
At $s=3.5862$ this is already below $.01s^2$. Thus the budget covers the entire provisional interval.

The [ray bounds](../HDBLAST_RETURNS_20270101/focusing.md) and [sum over visits](../HDBLAST_RETURNS_20270101/retention.md) give $I\le1.0072 Q$. A returning ray has $a<.095$ and costs at most $.2381$ more in comoving impulse over all visits per unit launch energy. Its total cost including launch is below one. A nonreturning ray costs at most one at launch. Hence $\int s^2P\,dt\le\int s^4P\,dt\le r_a Q$ for arbitrary directional transmission. Consequently
$$
 Q\le\frac{4 B_1(1.001)^2}{.123}\, .0016995<.01054,\qquad
 1-Q\le W\le1+.0072 Q,
$$
$$
 y\ge h_0-\frac{(r_1\cdot1.001)^2}{2\cdot.123}-r_1 Q-10^{-48}>.12849 .
$$
These strict estimates prevent exit. Since $I$ is nondecreasing, $d(W^{-1/4})/ds\le B f/y$. Integration yields $W_c\ge (1+B_1\cdot .0016995/.12849)^{-4}>.9900019$.

## Why five degrees falls short

Suppose all emission has $u\le .99$ and $f\ge .087^3$ throughout. This includes a fully open $5^\circ$ cone with zero transmission elsewhere. Monotonic $y\le h_1$ gives $H<.129$. Even the [weaker return test](../HDBLAST_RETURNS_20270101/focusing.md) requires $a<H$ at launch, whereas $a\ge\sqrt{1-.99^2}>.129$. Thus $I=0$. If $W_c\ge.99$, then $W\ge.99$ and $Q\le.01$ on every prefix. As before, starting provisionally at $y\ge.123$ gives
$$
 y\ge h_0-r_1^2/(2\cdot.123)-r_1\cdot.01-10^{-48}>.12849.
$$
This closes the bound and implies $s_c>s_0=3.5845$. Put $D=(.99r_0)^2/(2h_1)$. Using $y\le h_1-D(1-s^{-4})$ gives
$$
 J=\int_1^{s_c}\frac{ds}{y}\ge
 \frac{s_0-1}{h_1}+\frac{D}{h_1^2}\left(s_0-1-\frac{1-s_0^{-3}}3\right)>20.0919.
$$
With no recovered heat the differential comparison for $W^{-1/4}$ is an equality. Thus $W_c\le(1+B_0\cdot .087^3 J)^{-4}<.99$, a contradiction. No monotonicity of the coupled histories in cone width is used.

Run `python3 -IB cone.py` for [rational checks](cone.py). The inequalities condition on the opening boxes and the transport model. They do not show that changing the junction preserves those boxes, produces the desired acceleration, or allows thermalization without delay.
