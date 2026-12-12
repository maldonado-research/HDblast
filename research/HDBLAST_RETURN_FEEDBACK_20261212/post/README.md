# After the final direct ray

The donor stops emitting, but the field on the receiver still radiates back into the gap. For both calibrated runs, the shell reaches the top of its potential barrier, turns outward and eventually contains mostly radiation. The contracting donor crosses a marginally trapped sphere on an earlier ingoing null slice than the one through the shell's turn. The receiver stays outside the trapped region over the interval studied.

Times in the table start at the arrival of the last direct ray. They are receiver proper times in the dimensionless units of the simulation.

| Quantity | Center | Offset |
| --- | ---: | ---: |
| Crest time | 0.009134 | 0.009453 |
| Shoulder exit time | 0.010986 | 0.011444 |
| First turn from contraction to expansion | 3.6507 | 3.5996 |
| Radius at this turn | 4.5992 | 4.6001 |
| End of accelerated expansion | 2104.71 | 2105.00 |
| Radiation reaches half the material density | 2107.53 | 2107.82 |
| Radiation fraction at 5000 | 0.9999706 | 0.9999706 |

The radiation fraction excludes tension. Radiation here has a prescribed equation of state. Establishing a hot particle bath would require microscopic production and equilibration calculations.

## Evolution on the wall

Use $a$ for shell radius, $H=\dot a/a$ and $u=\dot\phi$ for field speed. Overdots denote receiver proper time. Keep the same field potential $V$ and coupling $b$ before and after the last ray. With unit friction, radiation density $r$, total material density $e=V+u^2/2+r$ and pressure $p=-V+u^2/2+r/3$, the post-emission equations are

$$
F=0,\qquad L=b^2u^2,\qquad
\dot u=-(1+3H+b^2)u-V'(\phi),\qquad \dot r=u^2-4Hr .
$$

Here $F$ arrives at the wall and $L$ leaves it. Only $u^2$ feeds retained radiation. Put $m=\mu/a^4$, where $\mu$ is the bulk mass function at the wall. The [junction equations](../donor.md) give

$$
\dot\mu=2a^4(1+e-H)L,\qquad
\frac{\ddot a}{a}=e(2+e)-m-(1+e)(3u^2+4r)-L .
$$

The [solver](check.py) evolves $H$ via $\dot H=\ddot a/a-H^2$ through the turn. With this form of the acceleration the Friedmann residual $C=H^2+a^{-2}-e(2+e)-m$ obeys $\dot C=-2HC$. At the last ray we adjust $\mu$ to impose $C=0$, preserving the supplied matter, radius and speed. A second solve instead retains the supplied $\mu$ and adjusts $H$ to the negative root. The [records](results.json) report both adjustments and the changes in event times. The two projections agree on the outcome.

We integrate $\log a,\log r,\log\mu$ and distinguish the two potential joins with events. Through time 25 we separately accumulate $\int a^3 L\,d\tau$, $\int a^3u^2\,d\tau$, $\int p\,d(a^3)$ and $\int 2a^4(1+e-H)L\,d\tau$ from the last ray. The first and third terms added to $a^3 e$ must recover the initial $a^3e$. The fourth must reproduce the increase in $\mu$. The pressure integral is positive for positive work done by the material, opposite to the convention in the pulse record. The post-emission error estimates exclude the original uncertainty in the launch and illumination.

## Does the donor hit the receiver?

Assume two identical sides and a pressureless donor which absorbs all arriving energy without further emission. Behind the last outward null cut there is only ingoing radial null dust. Its metric is

$$
ds^2=-f\,d\mathcal V^2+2\,d\mathcal V\,d\rho+\rho^2d\Omega_3^2,\qquad
f=1+\rho^2-\mu(\mathcal V)/\rho^2,\qquad \mu_{\mathcal V}\ge0.
$$

The advanced coordinate $\mathcal V$ labels ingoing rays. The final outward cut leaves the donor at event $D$ and reaches the wall at $T$, with $\mathcal V_D<\mathcal V_T$. Between these labels the two surfaces lie on opposite sides of that cut. The mass profile for these labels is inherited from the returning rays crossing the cut. The following bounds require only that profile's regularity and monotonicity. For labels after $T$ the wall supplies the profile, with $d\mathcal V/d\tau=1/[a(1+e-H)]$.

Let $s$ be donor proper time, $v=dR/ds<0$, $Q\ge0$ the absorbed power per donor and $E$ the corresponding proper energy. Until the exterior becomes trapped, the donor equation gives

$$
\frac{dv}{ds}=-R-\frac{2E\beta_i}{R^3}-\frac{\beta_i Q}{E}\le -R,\qquad
\beta_i=\sqrt{1+R^2+v^2}.
$$

Thus $v^2\ge c^2-R^2$ with $c^2=R_D^2+v_D^2$. Write $h(\mu)=\sqrt{(\sqrt{1+4\mu}-1)/2}$ for the algebraic radius where $f=0$. This is only a reference radius at $D$, since the Vaidya gap ends at the donor. The first crossing must occur at or above $h_D=h(\mu_D)$. Outside it,

$$
B_-=\frac{ds}{d\mathcal V}=\sqrt{f+v^2}-v\ge 2|v|,\quad
\frac{dR}{d\mathcal V}=vB_-\le-2(c^2-R^2).
$$

Integrating to the crossing gives

$$
\mathcal V_h-\mathcal V_D \le
\frac{\operatorname{atanh}(R_D/c)-\operatorname{atanh}(h_D/c)}{2c},\qquad
s_h-s_D\le\arccos(h_D/c)-\arccos(R_D/c).
$$

These estimates apply up to any earlier contact. To exclude one, write $B$ for the candidate receiver turn, using its numerically evolved radius $a_B$ and mass $\mu_B$. In contraction $(a^6 e)^{\cdot}=a^6[3H(e-p)-L]\le0$. Therefore

$$
\bar e=e_T(a_T/a_B)^6,\qquad
|\dot a| \le S=\sqrt{a_T^2\bar e(2+\bar e)+\mu_B/a_B^2-1},\qquad
\mathcal V_B-\mathcal V_T \ge
\frac{\tau_B-\tau_T}{a_T(1+\bar e+S/a_B)} .
$$

At contact both surfaces would have the same $f>0$. The map from proper radial velocity $w$ to slope $w(\sqrt{f+w^2}-w)$ in $\mathcal V$ is strictly increasing there. Both cases have $S<0.322$ and $|v_D|>0.505$, so the donor would be receding faster than the wall at a first contact. This excludes contact in the exterior. The upper bound on $\mathcal V_h-\mathcal V_D$ is below 0.273 for both preparations. The lower bound on $\mathcal V_B-\mathcal V_T$ exceeds 0.706. Thus the donor reaches a marginally trapped sphere on an earlier advanced slice than the turn.

The donor energy remains bounded up to crossing since $dE/d\mathcal V=\mu_{\mathcal V}/(4B_-)$ gives $E_h\le E_D+(\mu_B-\mu_D)/(8|v_D|)$. With $R\ge h_D$, $E\ge E_D>0$ and $\beta_i=\mu/(4E)+E/R^2$, the proper speed also remains finite. For future outgoing radial light $d\rho/d\mathcal V=f/2$. Once $f\le0$, an increasing mass cannot allow such a ray to emerge into $f>0$. This is a local trapping argument in a prescribed matter class. It leaves the deep interior, the global event horizon and any resolution of singularities open.

## Why a large mass parameter has a small effect here

After the turn $e$ decreases and $\int_B^\tau L\,d\tau\le e_B$. Since $\dot m=2(1+e-H)L-4Hm$, we obtain $m\le m_B+2(1+e_B)e_B<0.048$ for these expanding branches. During the preceding contraction $m\le m_B$. Thus $f/a^2=1+a^{-2}-m$ stays positive. At time 5000 the raw $\mu$ is of order $10^{112}$, while the term $m$ in the wall equation is about $1.47\times10^{-25}$. The radius is also very large. Although $\mathcal V$ becomes numerically indistinguishable at widely spaced late times, the wall integration uses proper time and never inverts that late coordinate.

There is an extra check using the exact relation

$$
d\mu=2(1+e-H)b^2\,d(a^4r).
$$

Let $q$ denote radiation equality and $t$ time 5000. On this segment $a^4r$ increases and $b^2$ decreases as the field moves toward its minimum. Put $\lambda=a_q^4r_q/(a_t^4r_t)$. Then

$$
\frac{m_t}{r_t}=\lambda\frac{m_q}{r_q}
+(1-\lambda)\left\langle 2(1+e-H)b^2\right\rangle_{d(a^4r)}.
$$

Applying the preceding expansion estimate from $q$ bounds $H$ by $H_*=\sqrt{e_q(2+e_q)+m_q+2(1+e_q)e_q}$. The mean lies between $2(1-H_*)b(\phi_{\min})^2$ and $2(1+e_q)b(\phi_q)^2$. Inserting the two numerical histories gives $9.94\times10^{-18}<m_t/r_t<1.027\times10^{-17}$, bracketing the directly evolved value $1.0075\times10^{-17}$ in each. This ratio compares two terms in the model at a specified time. It is not a measured radiation abundance.

## Reproduce

From this directory run

~~~sh
python -I -B check.py --research ../.. --output /tmp/return-post.json
~~~

This reads the two fine histories in [the coupled calculation](../coupled/results.json). Each post-emission solve uses two maximum step sizes and tolerances. The record reports the maximum change in selected event fields divided by the larger of one and the magnitude of the refined value. The late branch, extrema and event classifications are numerical. The inequalities above are conditional on the specified branch and supplied input ranges.
