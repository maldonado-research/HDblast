# The minimum rate needed to reach a specified exposure

[Reduction](reduction.md) · [Interior contact](interior.md) · [Spherical model](../HDBLAST_LATE_RECEPTION_20261219/radial.md)

Fix the early history, finite window $s<t_1<t_2$ and weight $0\le d\le4$ as in the reduction. Let $V_d(P)$ be the maximal $I_d$ for a source pressure rate limit $P\ge P_*=g(b(s))/(2e)$ after $s$. Write $V_d(\infty)$ for the [freely switched maximum](../HDBLAST_LATE_RECEPTION_20261219/exposure.md).

**The attainable maximum increases strictly and continuously with the allowed pressure rate.** Every target $I$ between $V_d(P_*)$ inclusive and $V_d(\infty)$ exclusive has a unique finite threshold $P_I$ such that $V_d(P_I)=I$. This is the least admissible rate at which some history can deliver at least the target. A numerical estimate of $P_I$ still needs a numerical check of the maximal exposure at trial rates.

## Strictness and equality

Take any maximizing trial at a finite $P$. By the interior result its fraction at opening is below 1 and it first saturates on its rising portion strictly inside the window. For $P'>P$ keep that history to opening, then increase pressure at the new maximum until saturation. The fastest-rise comparison increases the fraction pointwise over the window. The increase is strict on a small initial interval, since at opening the two right derivatives differ by $(P'-P)kb/w>0$. The exposure increases strictly by the positive terminal mass term in the comparison by parts. Thus $V_d(P')>V_d(P)$.

In fact every maximizing history must coincide with some maximizing trial through closing. Replacing its in-window control by the fastest continuation would strictly improve the integral if the fractions differed on any interval. In the subsequent matched trial comparison, the competitor B therefore has strictly positive fraction on the open window. Equality of the integrals with $\alpha_{\rm A}\ge\alpha_{\rm B}$ and $E_{d,{\rm A}}/E_{d,{\rm B}}\ge\exp(0.006M_+)$ forces $M_+=0$ on that window. This running maximum includes the prehistory. Since $m\ge0$ throughout, the two depletion coordinates coincide from $s$ through closing, so the same is true of the geometry and finally the fractions by $\dot\xi=\alpha k$. This does not rule out several different turns tying for the maximum.

## Continuity and the free limit

The trial objective is jointly continuous in finite $P$ and turn $r\in[s,t_1]$. On each smooth arc the state depends continuously on both parameters. Contact with zero on the falling portion and with 1 on the rising portion has nonzero speed. At coincidence with a turn or endpoint a vanishing arc changes the state by a vanishing amount. These arguments hold from the feasible side at $P_*$. Maximizing over the same compact turn interval preserves continuity.

For the limit take $r=t_1$. The magnitude of each ramp speed in the fraction is at least $k(P b/w-D)$ when $P$ is sufficiently large. On the finite interval $k$ and $b/w$ have uniform positive lower bounds and $D$ is uniformly bounded. Hence the durations of both ramps are $O(1/P)$. The fraction converges in integrated absolute difference to the free schedule with zero emission from $s$ to opening and full emission during the window. Continuous dependence of the state on that integral norm follows by Gronwall's inequality since $\alpha$ enters the depletion equation linearly and the relevant coefficients are regular. The trial objective converges to $V_d(\infty)$, which is also an upper bound. Strict increase excludes attainment of this limit at any finite $P$.
