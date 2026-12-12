# A test at the end of the pulse

**The wall equations alone can settle some outcomes.** Take the state at the comparison cut after the source has shut off. If this state lies in either of two regions below, the field clears the barrier and the contracting shell starts expanding within a bounded time. In a third region, the field reverses before reaching the crest. These are sufficient conditions on whole regions of initial data.

The regions were chosen after seeing numerical cases. Their mathematical checks use rational arithmetic. The simulated journey **to** the cut still has numerical error. These results assume the same receiver equations and no further incident signal. They cannot classify a source that is still on or a subsequent echo. All times below use receiver proper time, with zero at the comparison cut. The closure of the source corresponds to an earlier ray.

## The regions

Use $A=0.01272$ for the barrier height, $D_\phi=0.0012$ for the crest position and $x=\phi/D_\phi$. In this note $V$ denotes the receiver potential, $u=\dot\phi$ and $\mu$ the gap mass at the receiver. In the approach to the crest, $A-V=A(1-x)^2(1+2x)$. Define the initial excess scalar energy density

$$
\delta=\tfrac12u_0^2-A(1-x_0)^2(1+2x_0).
$$

Subscript zero here refers to the cut. Require the junction $H^2+a^{-2}=e(2+e)+\mu/a^4$, where $e=V+u^2/2+r$. The common region is

$$
4.699\le a_0\le4.7,\quad 0.013\le-H_0\le0.0143,\quad
0.00104\le\phi_0\le0.00106,\quad 0<u_0\le0.039,
$$

$$
0\le r_0\le0.00012,\qquad 9.42\le\mu_0\le9.61 .
$$

| Region | Additional conditions | Consequence |
|---|---|---|
| Reversal | $\delta < -5\times10^{-6}$ | Reverses before the crest, within 0.08 |
| I | $\delta >13\times10^{-6}$, $2\delta\le0.0085^2$, $\mu_0\le9.566$ | Turns within 4.46 of the crest at $a>4.571$ |
| II | $\delta >13\times10^{-6}$, $2\delta\le0.0171^2$, $\mu_0\le9.469$, $-H_0\le0.0139$ | Turns within 5.57 of the crest at $a>4.561$ |

In both turning regions the field reaches the crest within 0.044. States outside these regions can require further investigation.

## Reaching the crest

Use the [post-emission equations](../HDBLAST_RETURN_FEEDBACK_20261212/post/check.py). Write $L=b^2u^2$ for the power density returned to the bulk. Then

$$
\dot a=aH,\quad \dot u=-(1+b^2+3H)u-V_\phi,\quad
\dot r=u^2-4Hr,\quad \dot\mu=2a^4(1+e-H)L,
$$

$$
\dot H=a^{-2}-2\mu/a^4-(1+e)(3u^2+4r)-L.
$$

Work up to the first crest, reversal or time 0.08. Assume temporarily $-0.02\le H\le0$ and $e\le0.02$. The port obeys $b^2<0.011$ for $\phi\ge0.00104$. The field slows down. The integral of $u^2$ is at most $0.039(D_\phi-0.00104)$ by changing variables to $\phi$. Consequently

* $a>4.69$ from the bound on $-aH$.
* $r<0.000128$ by integrating its equation with $-4Hr\le0.08\sup r$. Thus $e<0.02$.
* $\mu-\mu_0<0.001$ by the integral bound on $u^2$.

These estimates give $0<\dot H\le1/4.69^2$. They preserve strict contraction over this time and close the temporary assumptions by continuity.

For negative excess below the reversal threshold, $V+u^2/2$ decreases since its derivative is $-(1+b^2+3H)u^2$. Hence $3A(1-x)^2>5\times10^{-6}$, so $1-x>0.011$ and $V_\phi=6Ax(1-x)/D_\phi>0.60$. The field stops within $0.039/0.60$ and accelerates back downhill.

For positive excess above the indicated threshold the scalar loss is at most $1.011(0.039)(D_\phi-0.00104)$. Even at the crest, $u>0.00365$. This lower speed guarantees arrival by 0.044. With $-H\le0.0143$ we have $a>4.696$ at arrival. The upper speed there is $\sqrt{2\delta}$.

## From the crest to a turn

From the crest onwards, bound $-H,u,r,\mu$ from above by $h,U,P,M$ and $a$ from below by $l$. Initialize $l=4.696$, $P=0.000128$, and take $(h,U,M)=(0.0143,0.0085,9.567)$ for I or $(0.0139,0.0171,9.47)$ for II.

The prescribed shoulder and quadratic potential satisfy $0\le -V_\phi<0.008$ up to their minimum, over three field units away. For six time units $0\le u\le0.0171$ cannot cover this distance. The port obeys $b^2<0.0062$ throughout. Until the turn assume $\dot H>0$ and $e\le0.02$. Then $-H\le h<0.015$ and $\dot u\le0.008-0.955u$. Since each $U\ge0.008/0.955$, $U$ bounds $u$ on the entire step. Applying the exponential comparison with $\exp(-z)\le1/(1+z)$ gives an improved endpoint bound. For step $q=0.01$ set

$$
l'=l-4.7qh,\quad U'=\frac{U+0.008q}{1+0.955q},\quad
P'=\frac{P+qU^2}{1-4qh},\quad
M'=M+2q(4.7)^4(1.035)(0.0062)U^2 .
$$

Primes here denote the new bounds. $P'$ bounds the supremum during the step by integrating the radiation equation. Because $4M'>4.7^2$, the function $a^{-2}-2M'a^{-4}$ increases with $a$ in this range. Use

$$
B=\frac1{(l')^2}-\frac{2M'}{(l')^4}-1.02[3U^2+4P']-0.0062U^2,
\qquad h'=h-qB.
$$

At every step [cost.py](cost.py) checks $B>0$, $A+U^2/2+P'<0.02$ and $M'<(l')^2$. These verify $\dot H\ge B>0$, close the temporary matter bound and keep the receiver exterior regular. At the crest the same strict inequalities apply directly. Continuity then carries them through each step up to the first zero of $H$. The recursion rounds bounds outward to multiples of $10^{-13}$. Its upper bound on $-H$ becomes negative after 446 or 557 steps, respectively, so a first turn must already have occurred. At the crossing $\ddot a/a=\dot H>0$.

## What the donor can retain

A **necessary** energy test also applies to the common region outside the two sufficient turn boxes. Suppose the first ascent reaches the crest before or at the first turn. Then

$$
\delta>1.95\times10^{-6}.
$$

To see why this persists even for a slow ascent, set $k=A(2+A)$ and denote the turn radius by $d$. The [crest-to-turn comparison](../HDBLAST_COHERENT_RETURN_20261212/general.md) uses only the receiver equations on this interval. It gives $\mu_0\le\mu_C\le d^2-kd^4\le1/(4k)$, since the mass increases after cutoff. Thus $d>3.97$. Before the crest, $\dot e=-L-3Hu^2-4Hr\le-6He$ gives $e\le e_0(4.7/3.97)^6$. Since $\mu/a^2<1$ here, the junction gives $-H<0.30$. Scalar energy decreases all the way to the crest.

For any such ascent, $u\ge\sqrt{2(A-V)}\ge0.26(1-x)$. The first 90% of the remaining distance must be covered within $9D_\phi/0.26<0.08$ by using the smallest speed bound on this segment. Thus $1+b^2+3H>0.94$ on it. The scalar loss on this segment alone is at least

$$
0.94\int_{\phi_0}^{\phi_0+0.9(D_\phi-\phi_0)}
0.26(1-\phi/D_\phi)\,d\phi
=\frac{0.94(0.26)(0.99)(D_\phi-\phi_0)^2}{2D_\phi}
>1.95\times10^{-6}.
$$

In donor variables, use the same outgoing cut. Let $R,v,\beta_i=\sqrt{1+R^2+v^2}$ refer to that donor state, and let $m_f\ge0$ be the mass increment from returning rays still in flight. The receiver junction and $\mu_0=m_f+4E(\beta_i-E/R^2)$ translate the test into a ceiling. Put

$$
z=A+r_0+1.95\times10^{-6},\qquad
J=a_0^4[H_0^2+a_0^{-2}-z(2+z)]-m_f .
$$

On the branch $\beta_i-2E/R^2>0$ and for $0<J<R^2\beta_i^2$, inversion gives

$$
K_0 V_{\rm switch}^2 + H_{\rm load}+\|x_{\rm modes}\|^2
<\frac{J}{2(\beta_i+\sqrt{\beta_i^2-J/R^2})}
-\left(\frac{E_0}{2}-K_0\right).
$$

Here $E_0$ is the donor's original launch energy, as in the [switch law](mechanics.md). This is a diagnostic at given geometry, radiation and mass in flight. Varying the controller changes those quantities too. The ceiling and the scalar test express the same restriction, so they provide one check.

## Numerical use

Run the following in the study directory, with a fresh output path.

~~~sh
python -I -B cost.py --research .. --input 8192.json --output replay-cost.json
~~~

For **each of the 13 tested states**, the [calculation](cost.py) also checks a whole neighborhood. Center on the supplied binary64 values and vary $(a,H,\phi,u,r)$ independently with respective half-widths

$$
(10^{-6},\ 5\times10^{-7},\ 2\times10^{-8},\ 5\times10^{-6},\ 10^{-8}).
$$

Every point remains in its assigned region. The code bounds $\delta$ using the monotonicity of $V$ and $u^2$ in the common region and encloses $a^2+a^4H^2-a^4e(2+e)$ term by term with rational endpoints. The junction determines $\mu$ throughout. These widths describe sensitivity to perturbations around the supplied states. Establishing that the exact incident wave produces a state in such a neighborhood requires an error bound for the coupled pulse calculation.

The [output](cost.json) separately checks numerical mass projection and integrates the eight reference cases with the earlier post-emission solver. The two clock origins differ by the travel along the receiver worldline from the last signal to the comparison cut. The data include that offset in times labelled from closure. They also record numerical checks of the donor trapping comparison, energy sent back and fed to radiation through the crest, and late radiation fractions on the expanding trajectories. Those additional diagnostics rely on numerical integration and the assumptions of the [earlier study](../HDBLAST_RETURN_FEEDBACK_20261212/post/README.md).

At $f=-1.134765625$, $K_0=0.01$, the negative sign leaves about 0.01427 in the three donor stores against a ceiling of 0.01518. The positive sign leaves about 0.01567 against 0.01430. The latter fails even though its final switch kinetic energy is lower. More energy remains in the load.

The eight reference cases give one in I, four in II and three reversals. The four closed velocity cases in the prediction set and the velocity case at the original lower mixture, all at $K_0=0.001$, are also checked for membership in I. These last checks use only the sampled cut and the rational comparison. They exclude any run with the switch still open.
