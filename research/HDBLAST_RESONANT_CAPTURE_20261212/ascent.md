# Can the last ray tell us which climbs will fail?

After delivery ends, the scalar has a potential energy and an upward speed. Even if their combined energy exceeds the barrier height, friction can stop the field before the top. We can bound that loss using only the state at the last ray and the coupling law. The calculation below uses no later trajectory samples.

For the [45 trials](scan/results.json) this gives the same classification as direct integration in time. It is a **retrospective check** conditional on the numerically calculated states at the end of illumination and on the subsequent shell equations continuing to apply. The 17 source angles include two calibration cases. The other 28 rows vary individual receiver parameters.

| Outcome | Rows | Upper time from last ray | Energy bound |
|---|---:|---:|---|
| Reaches the crest | 29 | 0.018 | Kinetic energy at crest above $2.99\times10^{-6}$ |
| Reverses before the crest | 16 | 0.025 | Scalar energy below the barrier by over $6\times10^{-7}$ before reversal |

**Four of the 16 reversals would be missed by simply comparing scalar energy with the barrier height.** The center preparation with gain 85 or core 5 and the half-positive preparation with 0.95% or 1% orthogonal power all have excess scalar energy at the last ray. For example, at 0.95% the initial excess is about $7.46\times10^{-6}$. Energy lost during the remaining climb changes the outcome.

All 29 successful climbs also clear the shoulder by time 0.031 under the same assumptions. These bounds stop there. Expansion after a turnaround of the shell requires a separate calculation. All times and energies here use the model's dimensionless units, with energy per unit proper volume.

## A short interval for the geometry

Write $u=\dot\phi$, $E=V+u^2/2$ for scalar energy density and $e=E+r$ including radiation. On every row the pulse ends with

$$
4.699<a<4.70,\quad -.014<H<-.013,\quad
9.3<\mu<9.5,\quad e<.0131,\quad
.0009<\phi<.001,\quad u>0,\quad r\ge0.
$$

After the pulse, $\mu$ is constant. On the climb and shoulder $V\ge0$, and the radiation equation preserves $r\ge0$. Suppose $4.69\le a\le4.70$ and $-.018\le H\le-.012$ up to the first possible exit or time 0.04. With $\dot e=-H(3u^2+4r)$ we have

$$
e\le .0131(4.70/4.69)^6<.0135,\qquad
a\ge 4.699\exp(-.018\cdot.04)>4.69 .
$$

Then $-.077<\dot H=a^{-2}-2\mu/a^4-(1+e)(3u^2+4r)<.008$. Neither $H$ boundary can be reached by time 0.04. The radius decreases. These bounds therefore persist while needed, including the response of $H$ to the material energy.

## Energy bounds on each step in field displacement

For crest position $w=.0012$ and height $V_* = .01272$, write $x=\phi/w$. Then $V=V_*x^2(3-2x)$ for $0\le x\le1$. With no incoming signal and unit intrinsic damping,

$$
\dot u=-D u-V',\qquad D=1+3H+b^2,\qquad
\frac{dE}{d\phi}=-D\sqrt{2(E-V)}\quad(u>0).
$$

On a step from $p$ to $q=p+d\le w$, $V$ increases, $E$ decreases and $b^2$ decreases. Starting with $L\le E(p)\le U$, bound the fastest speed and hence the largest possible loss,

$$
v_+=\sqrt{2(U-V(p))},\qquad
L'=L-d(.964+b(p)^2)v_+ .
$$

If $L'>V(q)$, the field must keep climbing across this step. The minimum speed $v_-=\sqrt{2(L'-V(q))}$ bounds its time by $d/v_-$. It also bounds the least energy lost, giving

$$
U'=U-d(.946+b(q)^2)v_- .
$$

Thus $L'\le E(q)\le U'$. Accumulate the time bounds while advancing. At the crest the lower bound gives $u_*\ge\sqrt{2(L'-V_*)}$. On the shoulder of length $\ell=.00003$, $V'\le0$ and $D\le .964+b(w)^2<1$ for all the tested couplings. Hence $du/d\phi\ge-1$ and the additional time is at most $\ell/(u_*-\ell)$ when $u_*>\ell$.

## Recognizing a reversal before it happens

If $U<V_*$ at some $p$, the identity $V_*-V=V_*(1-x)^2(1+2x)$ keeps the field away from the top for the rest of the climb. Until it stops,

$$
-\dot u\ge V'(\phi)\ge
\frac{6V_*p}{w^2}\sqrt{\frac{V_*-U}{3V_*}}=:F_{\min}>0 .
$$

The remaining time to reversal is at most $v_+/F_{\min}$. Accept this conclusion when the cumulative time bound including this last term lies below 0.025. Otherwise continue the displacement steps while their positive lower speed and short time can be verified. An unresolved step is a failed check.

[The verifier](verify.py) implements these inequalities in the functions named **ascent** and **verify_ascent**. It repeats the calculation with 128 and 512 equal steps from the last ray to the crest. Both grids satisfy the table and agree with every time integration. The floating-point calculation widens the initial scalar energy interval by $10^{-12}$ on each side and each update by $10^{-15}$. These allowances do not certify roundoff or integration error in the input states. A fully rigorous end-to-end test would also need validated enclosures for the incoming pulse, its geometry and the resulting states.
