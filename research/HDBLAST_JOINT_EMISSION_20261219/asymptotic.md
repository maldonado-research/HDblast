# The pressure cost near the entropy threshold

[Study](README.md) · [Independent integration](independent.md) · [Reproduction](asymptotic.py) · [Entropy ceiling](../HDBLAST_SOURCE_PRESSURE_20261219/entropy.md)

The [trial schedules](independent.md) need a pressure rate of about 33.37 at entropy allowance 4.2 to reproduce the earlier 5.68% mean gain. At allowance 5 the rate drops to about 2.88. Why does the rate change so much?

For this family, let $C(P)$ be the allowance that matches the target after choosing the best turn. Near the threshold $C_0$ for arbitrarily rapid pressure changes, the calculation gives
$$
 C(P)=C_0+\frac{K}{P}+O(P^{-2}),\qquad
 C_0\simeq4.1379679041,\quad K\simeq2.03811536 .
$$
Thus its inverse grows as $K/(C-C_0)+O(1)$. The coefficient comes from the response of a single history with an instantaneous return to full power. The numerical trials below test that prediction. This analysis is for one turn from the fastest permitted pressure decrease to a rise at rate $P$ and then full emission. Any use as a limit for arbitrary histories requires the separate reduction to this family.

## The marginal cost of radiating earlier

Use the unit window and conventions of the [receiver calculation](independent.md) and the [previous exposure comparison](../HDBLAST_LATE_RECEPTION_20261219/exposure.md). Consider $1<C<4.2$ fixed, including the neighborhoods of 2 and $C_0$. The unrestricted schedule accumulates $V=(C-1)(\Sigma_*-\Sigma)$ until opening at $t_1$, then restores full power immediately. Denote its opening state by $(y,x,\xi)$, with $y$ the logarithm of the wall radius, $z=\exp(-y)$, $k=z/x$ and $\xi=\int_\mu^8 dm/L(m)$, so $\dot\xi=k\alpha$ where $\alpha$ is the fraction of full power. At opening define
$$
 a=\alpha(t_1^-),\qquad h=\Sigma-p_0,\qquad
 D=\frac{bk}{h},\qquad E=\frac{L z^5}{2x^2}.
$$
Here $a$ denotes a fraction, $0<a<1$, and $E$ is the full incident flux per area at opening. Let $G(y,x,\xi)$ be the subsequent integral with full power, through closing at $t_2$. It is smooth near the opening state by the reduced equations. Define
$$
 m=-k\,\partial_\xi G
$$
at fixed $y,x$. Increasing the integral of the fraction by a small amount $\delta$ over a short interval immediately before opening adds $k\delta$ to depletion at leading order. Hence the later integral decreases by $m\delta$ to that order.

**The coefficient satisfies $0<m<E$.** To see both strict inequalities, use two short variations of the fraction in the unconstrained spherical comparison. They need not satisfy the pressure or entropy limits. Change the fraction by a fixed small amount on an interval of length $\ell$ adjacent to opening, with unsigned integral $\delta$ proportional to $\ell$. The change in depletion is $\pm k\delta+O(\ell^2)$ at the end of that interval. Changes of $y,x$ are $O(\ell^2)$ there because their rates depend only on states, with no direct fraction term.

* Increase the fraction just before opening. The [ordered cap estimate](../HDBLAST_LATE_RECEPTION_20261219/exposure.md) bounds the log advantage of the unaltered cap during the window from below by $0.244$ times the depletion difference, which stays at least $k\delta+O(\ell^2)$. The integrated advantage $m\delta+O(\ell^2)$ therefore has a strictly positive first-order coefficient.
* Reduce the fraction just after opening. The full history now has advantage $(E-m)\delta+O(\ell^2)$, since the short-term loss is $E\delta$ at first order and the saving increases subsequent full-power flux. The comparison by parts in the same reference bounds this advantage below by $W(t_2)$ on the reduced history times the difference in closing mass parameters. Here $W=z^4/(2x)>0$ and $L>8.85$ on these histories. The mass difference is at least $8.85[k\delta+O(\ell^2)]$ by ordered depletion. This proves the other strict inequality.

## Smoothing the rise

Set $\epsilon=1/P$. For sufficiently large $P$ the entire descent in these trials is limited by entropy since $P>(2C-1)J_*$. A maximizing turn can be sought among rises that contain opening. In fact if the rise ends earlier, delay the turn until the first cap contact on the rise coincides with opening. This is possible by continuity. The earlier turn has the larger fraction on the intervening interval because the descent is decreasing and the rise increasing. The order persists during the two rises by [cooperative comparison](../HDBLAST_SOURCE_PRESSURE_20261219/reduction.md), then by clipping. Both trials emit fully in the window, so the later turn wins by the ordered cap estimate.

On a rise $\dot\alpha=Pbk/h+O(1)$ in wall time. Its duration through cap contact is $O(\epsilon)$ uniformly near opening because $bk/h$ has a positive lower bound there. During this interval $\dot\alpha=D/\epsilon+O(1)$ by smoothness of the bounded state rates. Parameterize a crossing rise by its opening fraction $c$. Up to errors $O(\epsilon^2)$, the excess integral of the fraction just before opening and the missing integral just after opening are triangular areas
$$
 A_-=\frac{\epsilon(c-a)^2}{2D},\qquad
 A_+=\frac{\epsilon(1-c)^2}{2D}.
$$
At cap contact the changes relative to the instantaneous schedule are $k(A_--A_+)+O(\epsilon^2)$ in depletion and $O(\epsilon^2)$ in the other two states. The direct change of the window integral through contact is $-E A_++O(\epsilon^2)$. Taylor expansion of the remaining full-power integral around the reference state at contact uses the opening derivative with a difference of only $O(\epsilon)$. The total exposure loss is therefore
$$
 G-I(P,C,c)=m A_-+(E-m)A_++O(\epsilon^2).
$$
The quadratic is strictly convex in $c$ and has an interior minimum. With $I_F$ the uninterrupted integral and $R_\infty(C)=G/I_F$, this gives the limiting opening fraction and best trial ratio
$$
 c_\infty=1-\frac mE(1-a),\qquad
 \max_c\frac{I(P,C,c)}{I_F}
 =R_\infty(C)-\frac{B(C)}{P}+O(P^{-2}),\qquad
 B(C)=\frac{m(1-m/E)(1-a)^2}{2D I_F}.
$$
The remainder is uniform over crossing rises on a compact neighborhood of the stated $C$. More explicitly, scale the rise coordinate to $(t-t_1)/\epsilon$ and the turn to $r=t_1-\epsilon v$. Its limiting pressure velocity in this coordinate is $bk>0$, the state velocities vanish there, and $c=a+Dv$ at leading order. The solutions and the cap event depend smoothly on the rescaled parameters by transversality. The limiting interval of $v$ is $[0,(1-a)/D]$. Near the interior minimum one may thus differentiate the expansion in $c,C$. Strict convexity of the leading loss and the implicit function theorem give a smooth maximizing branch for small positive $\epsilon$.

For this window $R_\infty'(C)>0$ near the target. In the [entropy comparison](../HDBLAST_SOURCE_PRESSURE_20261219/entropy.md), the unclipped preparation feedback in $(y,x,-\xi)$ has a nonnegative off-diagonal Jacobian. Its third equation has a strictly positive forcing derivative $2k(\Sigma_*-\Sigma)/h$ at positive elapsed times. Thus the derivative of $-\xi$ with respect to $C$ at opening is strictly positive. The log cap estimate of at least 0.055 times that ordered depletion difference after opening gives a positive derivative of the integrated signal as well. Consequently, for a target $R_\infty(C_0)$ the local inversion has the coefficient
$$
 K=\frac{B(C_0)}{R_\infty'(C_0)} .
$$

## Numerical checks

[The program](asymptotic.py) perturbs the opening depletion at fixed $y,x$ by complex step. The required variations are $b_\xi=6b^2h$ and $Y_\xi=L/(2x)$ for the comoving yield $Y$. It separately differentiates the relaxed preparation with respect to $C$ and checks this slope by a real centered difference. For the target ratio 1.0568242627433, the resulting slope is about 0.005469187. Halving the maximum step changed all reported coefficient estimates by less than $10^{-10}$.

| Allowance | $a$ | $m/E$ | $c_\infty$ | $B(C)$ |
|---:|---:|---:|---:|---:|
| 2 | 0.407333 | 0.014306 | 0.991521 | 0.00575106 |
| $C_0$ | 0.067656 | 0.010070 | 0.990612 | 0.01114683 |

The limiting fraction at opening is less than one even as the duration of the rising arc tends to zero. The limits from fixed times on each side differ from this value on the opening ray.

| $P$ | $C(P)$ from stationary trials | $P[C(P)-C_0]$ | $P$ times ratio loss at fixed $C_0$ |
|---:|---:|---:|---:|
| 50 | 4.179154 | 2.059303 | 0.01112691 |
| 100 | 4.158454 | 2.048655 | 0.01113690 |
| 200 | 4.148185 | 2.043372 | 0.01114188 |
| 400 | 4.143070 | 2.040740 | 0.01114436 |
| Predicted limit | 4.137968 | 2.038115 | 0.01114683 |

Run **python3 -IB asymptotic.py** under the conditions for [the receiver check](independent.md). Each finite-rate row comes from the differential equations with pressure and entropy enforced together. The numbers have no certified integration error enclosures. A physical realization would need a material law valid on the short rising interval.
