# A single turn suffices under a source pressure limit

[Study](README.md) · [Exact constant checks](reduction.py) · [Spherical comparison](../HDBLAST_LATE_RECEPTION_20261219/radial.md) · [Previous exposure law](../HDBLAST_LATE_RECEPTION_20261219/exposure.md)

**Result.** In the pressure-adjustable stationary spherical model, start at maximum power through the common early history. After that require the pressure to be absolutely continuous on every finite source-time interval and impose $|dp_e/du|\le P$ almost everywhere in **source proper time** $u$, with a finite constant $P$ at least as large as the initial saturated pressure decline at that cut. For a finite exposure opening later, the global maximum can be found by varying one turn time. The following schedules suffice.

1. Decrease pressure at the fastest allowed rate. If the power reaches zero, leave it off.
2. At the chosen turn start increasing pressure at the fastest allowed rate. Once power reaches its cap follow the cap, which requires decreasing pressure.

The turn may precede the time when the power would have reached zero. Either the last or the first ramp may be cut short. Specify the turn by the age of the receiver when the corresponding ray arrives. The retarded clock is strictly increasing and the schedule can be programmed in advance. No second trip of a signal is required.

The reduction applies to the integral of incident flux, to incoming energy per solid angle and to the increment in comoving yield. Each objective can have a different best turn. This argument does not establish that the maximizing turn is unique.

## Variables and bounds

Use $t$ for receiver proper age from first light, $s$ for the age receiving the label $u_*$, and $s<t_1<t_2$ for the exposure. All schedules are saturated until $s$. The hypothesis on $P$ is for the subsequent interval. Follow the [earlier spherical equations](../HDBLAST_LATE_RECEPTION_20261219/radial.md) with $e=1.8$, $A=\sqrt{1+e^2}$, $C=2A-1/A$, $b^2=A^2-\mu/e^2$ and
$$
 g=\frac{(A-b)(4b-C)}{e},\qquad
 L=2e^2 b^2g,\qquad w=\frac g{6b},\qquad
 p_e(b,\alpha)=\frac{A-b}{2e}-(1-\alpha)w.
$$
Here $\alpha\in[0,1]$ is the fraction of the local power limit. For $a$ the wall radius, set $y=\log a$, $z=1/a$, $x=9/8+\mathscr R+H$, $k=z/x$, $\xi=\int_\mu^8 dm/L(m)$. Dots denote $d/dt$. The equations are
$$
 \dot y=H=\frac{x^2-1-z^2+\mu z^4}{2x},\quad
 \dot x=2[(9/8)^2-1]-2(x-9/8)^2-z^2,\quad
 \dot\xi=\alpha k,\quad \dot u=bk,\quad b_\xi=bg.
$$
Then $db/du=\alpha g$. Saturation requires $dp_e/du=-g/(2e)$. Since $g$ decreases and $b$ increases or stays constant, saturation remains feasible for $P\ge g(b(s))/(2e)$. At zero power $b$ and $p_e$ stay constant. Define the objective
$$
 I_d=\int_{t_1}^{t_2} a^d Q\,dt=\int_{t_1}^{t_2}\alpha E_d\,dt,\qquad
 E_d=\frac{L z^{5-d}}{2x^2},\quad 0\le d\le4 .
$$
A comparison at fixed opening fraction would involve different subsequent rise rates for the different histories. We match the **end** of the rising portion instead.

The [late-state bounds](../HDBLAST_LATE_RECEPTION_20261219/concavity.md) imply
$$
 1.689<b<1.88,\quad 1.622<x<1.844,\quad H>0.497,\quad
 0<z\le Z(t)=0.134\,e^{-0.497(t-s)},\quad L<12,\quad L_\mu>0.25 .
$$
In this display we tightened the previous expansion bound using $H^2\ge (9/8)^2-1-z^2>0.497^2$ and $x\ge9/8+H$. Consequently $\int_s^\infty k\,dt<J=0.167$, $g<0.643$, $w>0.034$, $0<p_e<0.103$ and $P>0.177$. The mass satisfies $\mu\ge\mu(s)-12 J>4.48-12(0.167)$, giving the sharper upper bound $b<1.865$. At fixed $\alpha$, $-1/(2e)\le\partial_b p_e<0$. All margins below can be checked with [rational arithmetic](reduction.py).

## The fastest rise and why it improves the exposure

By differentiating the pressure, the wall-time bound on the fraction is
$$
 F_-\le\dot\alpha\le F_+,\qquad
 F_\pm=k\left(\pm P b/w + D\right),\qquad
 D=\frac{\alpha}{e}\left[(1-\alpha)AC+(4\alpha-1)b^2\right].
$$
The fastest decline has $F_-\le0$ since the fixed-fraction decline of pressure has magnitude at most $g/(2e)$. The fastest rise, used until saturation, satisfies $F_+>0$ and increases with $\alpha$. It also increases with $\xi$ at fixed $k,\alpha$, with
$$
 0<\partial_\xi\log F_+ <3.99 .
$$
Indeed $\partial_\xi\log(b/w)=2g-b\,dg/db=[(4A+C)b-2AC]/e$ lies between 2 and 3.99, and $D_\xi=2\alpha(4\alpha-1)b^2 g/e\le 2gD$. The negative part of $D_\xi$ is at most $2b^2g/(16e)$, smaller than $2Pb/w$.

On a fastest rise the system in $(-y,-x,\xi,\alpha)$ has nonnegative off-diagonal partial derivatives. Thus fixing the opening state and replacing any continuation by that rise, followed by saturation, increases or preserves $\alpha$ and $\xi$ and decreases or preserves $a,x$ pointwise. For example, apply the linear comparison from the [spherical study](../HDBLAST_LATE_RECEPTION_20261219/radial.md) to the four equations up to clipping at 1. Afterward the first three equations continue to be ordered because the highest fraction is already 1.

Higher $\alpha$ inside the exposure with the same earlier state increases or preserves $I_d$. In detail, label the higher fraction by 1 and the lower by 2, put $W_i=z_i^{4-d}/(2x_i)$ and $M=\mu_2-\mu_1\ge0$. Integration by parts yields
$$
 I_{d,1}-I_{d,2}=W_2(t_2) M(t_2)
 +\int_{t_1}^{t_2}\left[(-\dot W_2)M+(W_1-W_2)(-\dot\mu_1)\right]dt\ge0 .
$$
Thus for the remaining argument take any competitor, called history B, that already rises as fast as possible from opening and then stays saturated whenever the cap is reached.

## Align the end of the rise

Let $T$ be the first saturation time of B on $[t_1,t_2]$, or $t_2$ if B never saturates there. Test the schedules in the result, called trial histories A, with turn $r$ anywhere in $[s,t_1]$. Their opening-to-closing evolution uses the same maximal rise and clipping as B. One can choose a trial in either of the following cases.

* **Matched.** At $T$ trial A has the same fraction as B and did not reach saturation on its rising arc earlier than $T$.
* **Later start at the opening.** Set $r=t_1$. Trial A still reaches the cap earlier than B or is already above B's fraction at $T$.

To see this, move the turn from $s$, which keeps full power, toward $t_1$. The fractions vary continuously since the ramp equations are smooth and the hitting speeds at zero on the decline and at one on the rise are nonzero. An earlier turn gives a pointwise larger or equal fraction. Between the turns this follows from the opposite signs of the two rates. From the second turn onward it follows by the same cooperative comparison. If the target is 1 and the latest trial fails to reach it by $T$, take turns approaching the supremum of turns whose rising arcs reach 1 before $T$. That set contains $s$ and some later turns. By continuity the limiting fraction is 1 at $T$. If it had hit earlier, transversality at the rising contact would give an earlier hit also for slightly later turns, a contradiction. A latest trial hitting exactly at $T$ is already matched. For a target below 1 use the intermediate value theorem on the terminal fraction.

## How much geometry can remember

Use the differences
$$
 m=\xi_{\rm B}-\xi_{\rm A},\qquad
 \delta=\alpha_{\rm B}-\alpha_{\rm A},\qquad
 R=y_{\rm A}-y_{\rm B},\qquad X=x_{\rm A}-x_{\rm B}.
$$
Write $M_+(t),M_-(t)$ for the running maxima of $m_+=\max(m,0)$ and $m_-=\max(-m,0)$ since $s$. Both are at most $J$. The earlier order bound extends to differences of either sign,
$$
 R_\pm(t)+X_\pm(t)\le\varepsilon M_\pm(t),\qquad \varepsilon=0.00105 .
$$
Indeed differentiating both positive parts almost everywhere gives the upper bound $2.63 Z^2(R_++X_+)+4 Z^4m_+$ for their summed derivative. Use the state Jacobian on the straight segment in $(y,x,-\xi)$, with $H_y=(z^2-2\mu z^4)/x$, $0<H_x=1-H/x<1$, $H_{-\xi}=Lz^4/(2x)$ and $\partial_x(\dot x)=-4(x-9/8)$. The coefficient of $X_+$ in the sum is at most $1-4(0.463)<0$. Exchange the histories for negative parts. Integration starting at zero gives at most $4\exp(2.63\int_s^\infty Z^2dt)\int_s^\infty Z^4dt<\varepsilon$ times the respective running maximum.

In particular
$$
 -\varepsilon M_-\le\log(k_{\rm B}/k_{\rm A})\le\varepsilon M_+,\qquad
 -0.002 k_{\rm B} M_-\le k_{\rm B}-k_{\rm A}\le0.002 k_{\rm B} M_+.
$$
Use the convex secant of the exponential on $[0,J]$ for these and the following bounds. We need no initial assumption about which history has the larger mass.

## Bounding the possible fraction deficit

**On trial A's descent**, $p_{\rm B}-p_{\rm A}\ge-P\int_s^t(b_{\rm B}k_{\rm B}-b_{\rm A}k_{\rm A})dt$. The integrand is at most $0.69 M_+(t)b_{\rm A}k_{\rm A}$ since $\partial_\xi\log b=g<0.643$. The total pressure drop on A is below 0.103. Using the slope bounds on $p_e$ and $w>0.034$ gives
$$
 \delta\ge -2.1 M_+ -10 M_- .
$$
Here the second term covers $b_{\rm B}<b_{\rm A}$, since $b_\xi\le1.88(0.643)$. During any zero-power coast of A, $\delta\ge0$.

**On trial A's rise in the matched case**, B obeys the upper rate inequality and A attains it up to $T$. The bound on $\partial_\xi\log F_+$ gives
$$
 \dot\delta\le A_0(t)\delta+5.68 M_+(t)\dot\alpha_{\rm A},\qquad A_0(t)\ge0 .
$$
To obtain it, change the fraction first at B's state using the nonnegative derivative in $\alpha$. Compare the remaining two upper rates at A's fraction using $\exp[(3.99+\varepsilon)M_+]-1\le5.68 M_+$. We claim that $\delta(t)\ge-5.70 M_+(t)$ throughout this rise.

If the claim fails at $v$, let $M_0=M_+(v)$. Until $\delta$ first recovers to $-0.002 M_0$, the running maximum stays at $M_0$. Indeed
$$
 \dot m=k_{\rm B}\delta+\alpha_{\rm A}(k_{\rm B}-k_{\rm A})
 \le k_{\rm B}(\delta+0.002M_+)
$$
prevents an increase, by continuity or the integral inequality for the positive part of $M_+-M_0$. On this interval $\delta$ is negative so the $A_0$ term cannot help the recovery. Integrating bounds the total increase by $5.68 M_0$ since $\alpha_{\rm A}$ rises by at most one. This is insufficient for recovery, including when $M_0=0$ and the starting deficit is strict. This contradicts $\delta(T)=0$.

**If the turn at opening still overshoots**, use instead the pressure difference after $t_1$. Until $T$ the derivative of $p_{\rm B}$ is $P b_{\rm B} k_{\rm B}$ and that of $p_{\rm A}$ is at most $P b_{\rm A} k_{\rm A}$, including any saturated part. The same exponential estimate with the histories exchanged shows that the negative contribution to the pressure difference since opening is at most $0.69 M_- P\int_{t_1}^T b_{\rm B}k_{\rm B}\,dt$. B's total pressure rise is below 0.103. If A descended all the way to opening, its earlier pressure estimate costs at most $2.1 M_+$ after dividing by $w$. If instead A coasted until opening, use $p_{\rm B}\ge p_e(b_{\rm B},0)$ and $p_{\rm A}=p_e(b_{\rm A},0)$ there. The floor slope obeys
$$
 |\partial_b p_e(b,0)|=(AC/b^2-1)/(6e)<0.541/(2e).
$$
Thus the cost after division by $w$ is at most $0.541(1.88)(0.643)M_+/(2e\cdot0.034)<5.35 M_+$. During the rise the additional cost is at most $2.1 M_-$ by the opposite clock estimate, and converting back to fractions costs at most $10 M_-$. Hence $\delta\ge-5.70 M_+-30 M_-$ suffices in both cases.

## Conclusion of the comparison

After $T$ either the exposure is over or both histories are saturated. Throughout the comparison the preceding bounds give
$$
 \dot m\ge-k_{\rm B}\big(5.70 M_+ +31 M_-\big).
$$
Integrate from an age attaining the running maximum $M_+(t)$, using $m(s)=0$ if that maximum vanishes. Since $\int k_{\rm B}<0.167$,
$$
 m(t)\ge0.048 M_+(t)-31\int_s^t k_{\rm B}(v)M_-(v)\,dv .
$$
The running maximum of the negative part is bounded by the last integral times 31 and vanishes by Gronwall's inequality. This proves $m\ge0.048 M_+\ge0$ at all times. Consequently $R,X\ge0$ and, in particular,
$$
 \log(E_{d,{\rm A}}/E_{d,{\rm B}})
 \ge0.25m-5\varepsilon M_+\ge0.006 M_+\ge0 .
$$

In the window both histories are on fastest rises until they clip. While both are rising, $\dot\delta\ge A_0(t)\delta$ by the ordering of $\xi,k$. Thus $\delta$ cannot be positive and subsequently vanish during that interval. At the matched endpoint it is zero. If A saturates earlier it is nonpositive there, and if A overshoots at closing it is negative there. In all cases $\alpha_{\rm A}\ge\alpha_{\rm B}$ throughout the window. Trial A therefore dominates B in the integrand at every age in the exposure. This proves the reduction. A maximum is attained by continuity on the compact interval of turn ages.

## Bounding a search without assuming a single peak

Write $\alpha_r,E_{d,r}$ for a trial with turn $r$. For $l\le r\le h$ the fraction histories satisfy $\alpha_l\ge\alpha_r\ge\alpha_h$ by the turn ordering. Thus $E_{d,l}\le E_{d,r}\le E_{d,h}$ by the [cap comparison](../HDBLAST_LATE_RECEPTION_20261219/bounds.md) with $5-d$ in place of 5. It follows that
$$
 I_d(r)\le\int_{t_1}^{t_2}\alpha_l E_{d,h}\,dt .
$$
This analytical bound mixes two evolutions only for the estimate. Each trial uses a single consistent history. Any numerical implementation must still account for integration error.
