# Can the modeled wave force supply the assumed radiation?

**Along every enclosed turning history, the scalar sends too little energy through its direct wave coupling to account for the added radiation. Even counting transfers in both directions as positive, the total is less than 9 parts in 100 million of the required amount.** The magnitude of the net transfer is below 1.6 parts in 100 billion. These are bounds on the full time integral up to the first turn. A small final density alone would not give these bounds.

This comparison uses the [26 turning rows](enclosures.csv), including all parameter values and initial states covered by each row. It uses the same finite local model, [one-wave](waves.md) or [two-wave](pair.md) hypotheses, and [verified trajectory bounds](inclusion.md). All quantities are in the normalized shell units.

## Transfer with radiation dilution included

Write $w=\alpha^4$, with $\alpha$ the radius divided by its initial value. Let $T$ be the first zero of $H$ after contact, $u=\dot\phi$ and $r$ the added radiation density. From $r(0)=0$ and $\dot r+4Hr=\Gamma u^2$ the required transfer is
$$
 Q=w(T)r(T)=\int_0^T w\Gamma u^2\,dt.
$$
For each turning row the lower bounds on radius, fluid density and damping and the upper bound on turn time give
$$
 Q>0.000322,\qquad \sqrt{\Gamma Q/T}>0.0082,\qquad T<5.54.
$$
Here $Q$ is the radiation density scaled by the fourth power of the relative radius. It is distinct from the wave variable $Q_+$. The same weight on the scalar work compares the transfers at a common time as if each contribution redshifted as radiation. This comparison makes no claim that massive particles actually redshift this way.

For any force entering the scalar acceleration as $-h$, write
$$
 W(h)=\int_0^T w u h\,dt,\qquad U(h)=\int_0^T w |u h|\,dt .
$$
The signed energy loss of the scalar through this term uses $W$. The absolute integral $U$ allows even a hypothetical use of all exchanges, ignoring their direction. Since $0<w\le1$ and $\Gamma$ is constant and positive in these rows, Cauchy–Schwarz gives
$$
 U(h)\le \sup|h|\,\sqrt{TQ/\Gamma}.
$$
In particular, a force supplying the fluid through scalar work alone on this same history needs $\sup|h|>0.0082$. The direct wave force $f$ satisfies $\sup|f|<7\times10^{-10}$ by the nine-unit bounds. The slope condition for those bounds holds on these trajectories after time .03. Thus
$$
 U(f)/Q<9\times10^{-8}.
$$

## A tighter bound for net transfer

The signed impulse is more informative than the peak force. Set $v=w u$, $v(0)=0$. On the actual history,
$$
 \dot v=w(2b_s j-V_\phi-f)-(b_s^2+\Gamma-H)v .
$$
The coefficient of the loss is nonnegative up to $T$. If $B_0=\int_0^T w|2b_sj-V_\phi-f|\,dt$, the equation for $|v|$ gives
$$
 \int_0^T(b_s^2+\Gamma-H)|v|\,dt\le B_0-|v(T)|,\qquad
 \operatorname{Var}(v)\le2B_0-|v(T)|.
$$
It follows that the upward and downward variations are each at most $B_0$. The incident amplitude has $\int|j|\,dt<.009$ by Cauchy–Schwarz and the input bounds. With $b_s\le151$, slope magnitude at most 17 to .03 and at most .02 thereafter,
$$
 B_0<302(.009)+17(.03)+.02(5.54)+7\times10^{-10}(5.54)<3.34.
$$

For an integrable comparison force let $F(s)=\int_s^T h\,dt$. Integration by parts gives $W(h)=\int_0^T F\,dv$. Since $F(T)=0$, its range includes zero. The upward variation can contribute at most $B_0\max F$ and the downward at most $-B_0\min F$. Applying this also to $-F$ gives
$$
 |W(h)|\le B_0(\max F-\min F)
 = B_0 \sup_{0\le l\le r\le T}\left|\int_l^r h\,dt\right|.
$$
A force with $W(h)=Q$ therefore needs a signed impulse of magnitude exceeding $9.6\times10^{-5}$ on some subinterval. For $f$ the one-wave and two-wave estimates bound that magnitude by $1.5\times10^{-15}$ on every subinterval. Consequently
$$
 |W(f)|/Q<1.6\times10^{-11}.
$$

The [rational checks](work.py) test the numerical inequalities. The force limits and trajectory enclosures have their own checks.

## A test that allows the trajectory to change

Consider an alternative that removes the damping and asks a force $-h$ to supply the fluid. Start at contact with the same input, $v(0)=r(0)=0$, and let the shell contract to any time $T\le9$. Keep $b_s$ in the same range. Assume the slope magnitude stays at most 17 to .03 and at most .032 thereafter. Suppose $h$ obeys the same force and subinterval impulse limits as the wave term. Allow one other force $-f_0$ with $|f_0|\le7\times10^{-10}$, setting $f_0=0$ if $h$ is the wave term itself. Then
$$
 \dot v=w(2b_s j-V_\phi-h-f_0)-(b_s^2-H)v .
$$
The same variation proof uses $B_0<302(.009)+17(.03)+.032(9)+2(7\times10^{-10})(9)<3.52$. If $\dot r+4Hr=u h$ with no other source, this gives
$$
 |w(T)r(T)|<3.52(1.5\times10^{-15})=5.28\times10^{-15}.
$$
This would miss the $0.000322$ target even if the trajectory changed. The alternative must satisfy the stated bounds on its own path. It could turn with far less radiation. This argument neither requires nor establishes such a turn.

For a dissipative replacement, $hu\ge0$ almost everywhere, we can drop the pointwise limit on $h$. Take $h$ integrable. The term $-wh$ now removes variation in the same sense as $-(b_s^2-H)v$. Indeed, away from $v=0$,
$$
 (|v|)'=\operatorname{sgn}(v)w(2b_sj-V_\phi-f_0)-(b_s^2-H)|v|-w|h|.
$$
On the zero set the derivative of an absolutely continuous $v$ vanishes almost everywhere. There $wh=w(2b_sj-V_\phi-f_0)$, so the inequality $(|v|)'\le w|2b_sj-V_\phi-f_0|-(b_s^2-H)|v|-w|h|$ still holds almost everywhere. Integration and the triangle inequality for $\dot v$ give both one-sided variations below 3.52 as before. Thus even without a force ceiling, a dissipative replacement supplying more than $0.000322$ requires a signed impulse exceeding $9.14\times10^{-5}$ in magnitude on some subinterval.

## Physical interpretation

The scalar exchanges energy through distinct fluid and wave terms. The direct wave term cannot be used to justify the separate phenomenological damping on the histories where the shell turns. A proposed microscopic replacement has to account for the energy transfer and the resulting pressure. The two ratios above hold the path fixed and compare only the total transfer. The work of the existing wave term already enters the wave and charge balance and cannot be counted a second time. Changing the coupling, adding modes, introducing another source of energy or removing the damping can change the path and requires a fresh calculation. The bound addresses only this scalar work channel. It does not bound all possible routes to heating, prove irreversible production, or identify the origin of the incoming signals.
