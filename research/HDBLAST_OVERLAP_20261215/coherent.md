# A sharp jump bound and a stronger test for coherent production

[Study guide](README.md) · [Expansion model](expansion.md) · [General pairing test](pairs.md) · [Spinor correction](connection.md) · [Rational checks](coherent.py)

**All nine [original integer exclusions](../HDBLAST_MIXING_BOUND_20261215/limits.csv) survive arbitrary incoming pair coherence** in the following restricted case. Use $B=0$ in the expansion model and require the survival unitary at production to preserve the dark projector. The pairing unitary need not preserve it. This includes a common scalar survival amplitude. The [more general test](pairs.md) permits arbitrary survival unitaries and a range of resolution caps.

| Full spread | 99% visibility excluded through scale factor |
|---:|---:|
| $10^{-1}$ | 12 |
| $10^{-2}$ | 19 |
| $10^{-3}$ | 30 |
| $10^{-4}$ | 91 |
| $10^{-5}$ | 197 |
| $10^{-6}$ | 424 |
| $10^{-8}$ | 3,861 |
| $10^{-10}$ | 83,203 |
| $10^{-12}$ | 1,792,561 |

The key is to track how much dark population **enters** the gas, before any later losses. If this injection stays small, the three bright combinations alone cannot drain much of the field. Enough field then remains to force further production even under adverse interference.

## Exact range at fixed incoming trace

In the notation of [the paired jump](pairs.md), use the upper row $(\sqrt{1-s}\,U,\sqrt s\,V)$ of a canonical rotation, $U^\dagger Q U=Q$ in each sector, and arbitrary compatible phases. Let $T=T^-$ be the mean incoming trace across equally weighted spin and charge sectors. The exact possible interval for the change $\delta T$ at fixed $T$ is

$$
 s(N-2T)-2\sqrt{s(1-s)T(N-T)}
 \le\delta T\le
 s(N-2T)+2\sqrt{s(1-s)T(N-T)}.
$$

Indeed the cross term is twice the real inner product of the survival and partner-creation contributions in the state norm, summed over output modes and averaged over sectors. Their squared norms are $(1-s)T$ and $s(N-T)$. Equality is attainable by taking each matched incoming pair in a superposition of vacuum and a pair with probabilities $1-T/N$ and $T/N$, choosing constructive or destructive phase in the paired basis. Common two-mode rotations already attain both bounds. This is sharp given only the trace. The incoming state of a particular history can have further constraints.

Use $J'=-\kappa^3 a^3\delta T/(N\beta)$ with derivative in $\log a$. Interference can make $J$ increase. Yet $\delta T\le N$ still gives $J(a)\ge J_i-(a^3-1)/(3\beta)$. Since $dY/da\ge J\ge0$,

$$
 Y(a)\ge399a-\frac{(a^4-1)/4-(a-1)}{3\cdot1.477}.
$$

Evaluating at 6, 10 and 12 and using monotonicity gives respective lower bounds $46,58,60$ on $a^2q$ from each of these times onward.

## Force enough dark injection by 16

For $\Delta\le10^{-4}$ use the [dispersion bound](expansion.md) and the sharper per-segment allowance from [the connection estimate](connection.md). Write $R=(2+\Delta)/(2-\Delta)$,

$$
 e_\Delta=9(R-1)/4+6(R-1)[0.786+(R-1)/4]+0.006<0.007 .
$$

This includes the change of the projectors. Put $b(a)=20,46,58$ on the intervals cut by 6 and 10 respectively. For $1\le y\le16$, incoming dark occupation is bounded by

$$
 d^-\le0.007+\frac{0.59\mu^2\Delta}{20g\kappa y}
 \int_1^y 3a^2\frac{20}{b(a)}\,da <0.066.
$$

The integral divided by $y$ increases on each piece, as checked by differentiating. Use $d_0=0.07$. Before crossing $T^-\le3+d_0$. After projecting onto the 157 dark directions, the partner term has squared norm at least $s(157-T^-)$ by Pauli exclusion. The survival term has squared norm at most $(1-s)d_0$ by projector preservation. The reverse triangle inequality therefore gives

$$
 d^+\ge g_*(s)=
 \left[\sqrt{s(154-d_0)}-\sqrt{(1-s)d_0}\right]_+^2 .
$$

This bound is nondecreasing in $s$. Put $Z(a)=\int_1^a d^+(y)\,dC(y)$ and $V_a=2(a^3-1)/(3N\cdot1.477)$, an upper bound on shell volume. Since $\delta T\le d^++3$ and $\delta T\,dC=-2\,dJ$,

$$
 J(a)\ge399-\tfrac12[Z(a)+3V_a].
$$

For $t=a^{3/2}$ step from 1 to 64 by $1/64$. Start with $L=0$ a lower bound for $Z$. On a step ending at $t_1$, let $V_1$ be the upper cumulative volume there and $\delta V$ its increment. Set $U_*=L+157\delta V$. Either the final $Z$ exceeds $U_*$, or monotonicity gives $Z\le U_*$ throughout the step. In the latter case the jump exponent is at least

$$
 z=\frac{1.477}{20t_1}\left[399-(U_*+3V_1)/2\right]>0,\qquad
 s\ge s_* = 1-\left(\sum_{k=0}^8 z^k/k!\right)^{-1}.
$$

In either case update $L$ by adding $g_*(s_*)\,\delta V\,0.99979^3(1.477/1.478)$, since this increment never exceeds $157\delta V$. The code rounds square roots outward and the updated bound downward to multiples of $10^{-8}$. It gives **$Z(16)>561.39$** without a monotone-field assumption.

## From injection to the exclusions

Use the loss primitives $G_z$ and $\mathcal R$ from [the expansion proof](expansion.md). At any proposed 99% crossing, $J+\mu U\le0.01J_i$ for any surviving dark count $U$. Summing over all shells then gives the necessary condition

$$
 3V_a+\text{loss}\ge J_i+98J>399 ,
$$

because $U\ge2(J_i-J)-3V_a-\text{loss}$. For the first three rows the upper bound $(3+e_\Delta)V_A+0.00515\Delta\,\mathcal R_{G_\infty}(A)$ is below 249, 201 and 360 respectively. Here the formula for $e_\Delta$ is used with its actual spread. For all six smaller spreads it gives less than 36 through 16.

After 16 retain only shells through 16. The target would require their count below 400. After subtracting $0.007V_{16}$ from the injection budget above 400, more than 161.30 remains for dispersion. For rows four through six use $0.0049\Delta[G_{16}(12)+(20/60)(G_{16}(A)-G_{16}(12))]$. This costs less than 160. For the last three rows the count at 16 exceeds 400 since the mass bound $5013\Delta(16^2-1)$ fits the same budget. Until a first contact with 400, $D\ge4a$ gives $q\ge2a^{-3/2}$, also valid before 16 by $q\ge20/a^2$. Thus the [first-contact bound](../HDBLAST_MIXING_BOUND_20261215/README.md) costs at most $66840\Delta A^{3/2}<160.42$. Continuity of the tracked count after 16 rules out contact. Charge the post-jump endpoint allowance only once per shell through the chosen readout.

Run **python3 -I -B coherent.py**. The argument keeps the assumed production probability, common kinetic stress, energy conservation and between-jump dynamics. It does not derive them from a self-consistent cosmological source.
