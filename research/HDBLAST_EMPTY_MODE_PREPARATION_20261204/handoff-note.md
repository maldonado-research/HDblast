# Opening the original source after the closed-port charge transfer

The sixth rectifier crossing permits disconnecting the slow receiver with zero interaction energy. Opening the original radiation port at that same instant would prescribe a nonzero incoming wave on an initially empty collar. We let all three co-located, fixed-radius modes coast freely until the first time the original **total emitting current** vanishes. This uses the same initial data and carries all three signed phases. No energy adjustment occurs during the coast.

Define the original dimensionless quadratures $C_i=\Omega_i q_i/\sqrt{2rU_0}$ and $P_i=p_i\sqrt{r/(2U_0)}$, with $U_0=0.9781151496823585$. Each pair rotates as $(C_i\cos d_i+P_i\sin d_i, P_i\cos d_i-C_i\sin d_i)$ under its own proper phase $d_i=\Omega_i\Delta\sigma$. The slow oscillator uses the same energy units and rotates by $4\Delta\sigma$. With $g_1=66.5369234620$ and $g_2=116.641928407$, the source boundary data require $J=g_1P_1+g_2P_2=0$. Analytic bounds in the producer show that $J$ stays positive before $d_1=1.35$ and decreases strictly throughout $1.35\le d_1\le1.8$, with opposite signs at its two endpoints. This establishes that the bracketed root is the first one.

| Quantity | Center | Positive offset |
|---|---:|---:|
| Proper coast time | 0.00103896284 | 0.00103853557 |
| High mode 1 $(C,P)$ | (0.99955860, 0.00019157) | (0.99502210, 0.00083339) |
| High mode 2 $(C,P)$ | (0.01452031, −0.00010928) | (0.09625439, −0.00047539) |
| Total high energy | 0.97745814 | 0.97746452 |
| Slow energy | 0.00065700913 | 0.00065062664 |
| Slow phase $\operatorname{atan2}(P,C)$ | +1.54372343 | +1.54372513 |
| Native $I(0)$ opening directly at the transfer node | −16.48985 | −16.39541 |
| Native $I(0)$ opening at the slow positive turning point | −12.93580 | −11.65581 |
| Native $I(0)$ at first total-current zero | 0 (roundoff) | 0 (roundoff) |

At the launch surface of the native simulation, the source-tube proper time is $\sigma$, $d\sigma=N\,d\tau$ for shell time $\tau$, and $r\simeq1.996005$ is the source-tube radius. The original boundary condition is $I_{\rm emit}=-\sum_i g_i p_i/(2r)$. Returning radiation, sheet and collar fields vanish initially. Since $J=0$, the initial electric field at the tube vanishes and $p_i'=-\Omega_i^2q_i/r$ there. The radius derivative term in $I_{\rm emit}'$ is proportional to $J$. The initial derivative with respect to the **source** clock is therefore

$$
I_{\rm emit}'(0)=\frac{g_1\Omega_1^2q_1+g_2\Omega_2^2q_2}{2r^2}.
$$

It is about 27,473 at center and 41,656 at positive offset. The original #216 preparations, both starting at rest, have corresponding slopes 27,481 and 41,664. In the initially empty interior all spatial wave derivatives vanish. Both old and new source histories therefore satisfy the boundary value at the initial corner and have a slope kink propagating away from it in the weak wave solution. The emitted power grows quadratically at the onset. There is no delta-function energy impulse. A solution differentiable through that corner would require further matching of the initial wave profile or a smooth reciprocal opening law.

Waiting on the free orbits alone cannot remove this kink. In the dimensionless clock $s=\Omega_1\sigma$, write $J=A\sin\theta_1+B\sin\theta_2$ up to a constant sign, where $A=g_1\sqrt{C_1^2+P_1^2}$, $B=g_2\sqrt{C_2^2+P_2^2}$, and the angular rates have ratio $1:4$. The two contributions to $(J,dJ/ds)$ have respective norms $A$ and at most $4B$. Here $A>4B$, so $|dJ/ds|\ge A-4B>0$ whenever $J=0$.

The matching assumes the prepared modes can be brought to the native source and protected slow system at their chosen radii, with the prescribed energy units and clock identification. The preparation stage omits their gravitational stress. The high-frequency source subsequently radiates and responds to the collar under the native equations. The later receiver inherits the slow oscillator's signed phase.
