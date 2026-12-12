# Why the same delay gives opposite first climbs

This is a sufficient-condition proof for states selected **after** the [timing experiment](timing_plan.md). At a delay of 0.0023125 after the comparison cut with $\nu=290000$, suppose all wave and reservoir energy instantly becomes thermal radiation. Both launch resolutions give states inside these intervals.

| Pulse | Field $\phi_i$ | Speed $u_i$ | Result under the post-switch law |
|---|---|---|---|
| 0 | [0.0011241, 0.0011242] | [0.01732, 0.01734] | Reaches crest before 0.1 |
| 1 | [0.0011237, 0.0011238] | [0.01616, 0.01619] | Reverses below 0.00118 before 0.1 |

Use $0.00024\le r_i\le0.00026$, $4.69\le a_i\le4.70$, $9.42\le\mu_i\le9.46$, $-0.014\le H_i\le-0.013$, satisfying the junction. These are hypotheses on the state. [split.py](split.py) checks the numerical records against the intervals and uses exact fractions for the inequalities. The intervals do not certify the error in transporting the pulse. The proof concerns the first climb, with late expansion assessed separately by integration.

## A common bound on friction

Apply the archived [post-cut law](https://github.com/maldonado-research/HDblast/blob/6e7a7ef9b1f353a964423a36ce903fad0863358b/research/HDBLAST_GAUGE_HEATING_20261212/model.md) with $K=1000$, zero incoming flux and $w=r^{1/4}$. Write $V(\phi)=A(\phi/D)^2(3-2\phi/D)$ with $A=0.01272$, $D=0.0012$. The energy still available to climb is $E=V+u^2/2$. While $u>0$,

$$
\frac{dE}{d\phi}=-(3H+b^2+1000w^3)u,\qquad
\dot w=250u^2-Hw.
$$

Until the first crest, reversal or elapsed time 0.1, temporarily suppose $4.5<a\le4.7$, $0<\mu<10$ and $-0.04<H<0$. Then $w\ge w_i>0.124$, so friction is positive. Since $V_\phi\ge0$, $u$ decreases and is at most $U=0.01734$. The port satisfies $b^2<0.02$ for $\phi\ge0.0011237$ on the climb. The material conservation equation yields $e\le e_i(a_i/a)^6<0.02$. This bounds $0\le\dot\mu<0.05$ and $-0.2<\dot H\le1/4.5^2$. Over 0.1 these preserve the bounds on $\mu,H$ and $a\ge4.69(1-0.004)>4.5$. This closes the argument by continuity, as in the [earlier ascent study](https://github.com/maldonado-research/HDblast/blob/6e7a7ef9b1f353a964423a36ce903fad0863358b/research/HDBLAST_GAUGE_HEATING_20261212/ascent.md).

The total climb bounds the integrated speed squared by $U(D-\phi_i)$. An integrating factor now gives

$$
w\le e^{0.004}[w_i+250U(D-\phi_i)]<0.129 .
$$

## Pulse 0 has enough energy to finish

Even the lower corner of its interval has $E_i-A>3.76\times10^{-6}$. Since $H<0$, the remaining loss of $E$ is at most

$$
[0.02+1000(0.129)^3] U (D-0.0011241)<2.86\times10^{-6}.
$$

Thus $u^2/2\ge E-A>0.90\times10^{-6}$. In particular $u>0.0013$ until the crest. That speed suffices to cover the remaining distance in less than 0.1.

## Pulse 1 already lacks the energy to finish

Even the upper corner has $A-E_i>1.62\times10^{-5}$. Since $E$ decreases, it cannot reach $0.00118$, where $V>E_i$. Throughout its possible remaining climb $V_\phi>1$, so $\dot u<-1$. It reverses within 0.01619 model time units. This says nothing about later attempts.
