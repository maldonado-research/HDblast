# Where the best turn and the return to full power occur

[One-turn reduction](reduction.md) · [Exact constant checks](interior.py)

Use the hypotheses and symbols of the [reduction](reduction.md). For every optimal trial with turn age $r$ the first subsequent contact with the full-power cap occurs at a finite age $T$ satisfying
$$
 s<r<t_1<T<t_2 .
$$
The source therefore turns upward before opening and reaches full power strictly during the exposure. This conclusion allows the turn to occur on the zero-power floor or exactly at first contact with that floor.

## Comparing nearby turns

Subscripts $e,l$ denote an earlier and a later turn separated by $h>0$. Write $\delta=\alpha_e-\alpha_l\ge0$ and $m=\xi_e-\xi_l\ge0$. The reduction gives $k_e\ge k_l$, $\dot m=k_e\delta+(k_e-k_l)\alpha_l\ge k_e\delta$, and
$$
 0.006m\le\log(E_{d,l}/E_{d,e})\le2.54m .
$$
The upper bound follows from $L_\mu<2.54$ and the signs of the area and clock terms. The lower bound follows from the same ordered cap estimate used in the reduction, since $m$ is nondecreasing.

**Before the earlier rise hits the cap**, $\delta$ is nondecreasing. Between turns the earlier fraction rises while the later one falls or stays at zero. When both rise, the rate $F_+$ is increasing in all three arguments $k,\xi,\alpha$. Since $k_e-k_l\le0.002 k_e m$, integration gives
$$
 m\le0.167(\delta+0.002m)\le0.168\delta ,
$$
where the last bound follows by solving for $m$. Convexity on $0\le\delta\le1$ gives $\exp(2.54\cdot0.168\delta)-1\le0.54\delta$. Thus while both are still below the cap,
$$
 \alpha_e E_{d,e}-\alpha_l E_{d,l}\ge0.46\delta E_{d,e}.
$$

For either one-sided displacement of a fixed turn $r>s$ by small $h$, the fractions differ by at least $C h$ at the later turn, with $C>0$ independent of $h$. Indeed the declining trial leaves 1 strictly before $r$, even at the limiting pressure rate. At that rate $g$ decreases strictly as soon as $b$ starts increasing, so the fastest descent is strictly negative shortly after $s$. The earlier rise therefore has room to increase for the entire intervening $h$, and $F_+$ is bounded below by a positive constant on this finite domain. The lower estimate persists until the earlier cap contact. Consequently $m\ge C' h$ after any fixed positive length of shared rising interval, with $C'>0$.

All state and fraction changes on a fixed finite interval are $O(h)$. The two schedules coincide up to the earlier turn, have bounded velocities between the turns, and then follow the same smooth rise equations until first clipping. The rising contact is transverse since $F_+>0$ there, so finite nearby contact times differ by $O(h)$ and the clipped solutions remain $O(h)$ apart. A small finite continuation beyond closing may be used for contact at closing. The argument only uses bounded velocities during the turn displacement, including a corner or a coast at zero. It requires no derivative of the objective at such a corner.

## Excluding the other possibilities

* **Turn at $s$.** Delay slightly. The new history still reaches the cap before opening by continuity, and emits less on a positive interval before opening. The strict cap advantage throughout the exposure improves the objective.
* **Turn at $t_1$.** Advance it by $h$. The mass difference $M=\mu_l-\mu_e$ at opening is $O(h^2)$ since the fractions differ by $O(h)$ over length $h$ and $\dot m\le k_e(\delta+0.002m)$. At closing $M\ge C''h$ by the shared initial rising interval and $d\mu/d\xi=-L$, with $L$ bounded away from zero. The integration by parts in the reduction now gives $I_{d,e}-I_{d,l}\ge W_l(t_2)M(t_2)-W_l(t_1)M(t_1)>0$ for small $h$. The two omitted integrals remain nonnegative.
* **Contact at or before opening, with $r>s$.** Delay the turn by $h$. The earlier rise contains a fixed positive interval after both turns and before opening. On the full-power part of the exposure the later trial therefore gains at least a positive constant times $h$ in its integral by the strict cap advantage. If contact was exactly at opening, the possible loss over the first $O(h)$ of the window is only $O(h^2)$.
* **Contact at or after closing, or no contact.** For $s<r<t_1$, advance the turn by $h$. Before the earlier contact the flux comparison gives a gain of order at least $h$ on a fixed initial part of the window, and no loss elsewhere on that rising portion. Only a contact at closing can introduce a loss for arbitrarily small $h$, and then at most $O(h^2)$ on the final $O(h)$ of the exposure.

This locates the turn and the contact for any maximizing trial. It supplies no numerical separation from the endpoints uniform in window or pressure limit.
