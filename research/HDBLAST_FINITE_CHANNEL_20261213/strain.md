# How short can the fixed line be?

A [fixed far end](channel.md) makes displacement cost energy even if all velocities vanish. Write $s=\int dt/\alpha$, $\sigma=z/D$, $x=\alpha^2$, with $D$ the round trip in $s$ and $z$ the impedance. By Cauchy–Schwarz on the spatial gradient,
$$
 E=x^2r\ge \sigma\phi^2 .
$$
For the initially quiet line $\phi=\int_{s-D}^s A_{\rm out}(q)dq$ with zero prehistory, so we can replace $D$ by $\min(s,D)$ in this bound. The free end lacks this cost.

Use the [finite shell](../HDBLAST_MANY_WAVES_20261213/model.md) with its cutoff and constraint allowances, the [potential](../HDBLAST_AFTER_CREST_20261213/inclusion.md) and the exact line replacing the fluid and its damping. We test a regular first zero $t_b$ of the contracting rate $H$ with $\dot H\ge0$, $10^{-4}\le\alpha_b\le1$. Define $d=.0012$, $v=\phi/d$, $p=.01272$, $V=pv^2(3-2v)$ for $v\le1$, $P(V)=4V+2V^2$, $C=P(p)$, $A=.0452588$, $Q=a_0^{-2}$. All limits below are **necessary**, in model units.

| Assumptions | Required $\sigma$ below |
|---|---:|
| Arbitrary incident history, $0\le V_b\le p$ | 151444 |
| Same, with $\phi_b\ge0$ | 41064 |
| Archived inputs and potential range in Section 2 | 2454 |
| Same, with a nonnegative field at a global maximum of $V$ on $[t_f,t_b]$ | 756 |
| Same, if the field reaches $\phi=d$ after input by the turn | 338 |
| Early turn with the extra assumptions of Section 3 | 17 |

## 1. A local obstruction

At the turn put $\rho=u^2/2+r_+$, where $r_+$ counts waves and charged excitation only. The [trace bound](../HDBLAST_MANY_WAVES_20261213/turn.md) applied first to $\rho+r$ gives $\alpha_b>.94$. Applied to $\rho$ alone it gives
$$
 -2\rho^2+(1+V+\rho)\mathcal T_++2\Delta<.0000105/x,\qquad
 \mathcal T_+-4\rho\le (.000314)^2/(16x).
$$
The second estimate maximizes $.000314\sqrt{\rho/x}-4\rho$. The acceleration inequality thus requires $P(V)>(Q-.0000105)/x+2r^2-r(.000314)^2/(16x)$. This rules out $r\ge1$. For smaller $r$ the remaining curvature margin absorbs the last term. Hence
$$
 P(V)>A+2\sigma^2\phi^4 .
$$
For $0<v\le1$ the derivative of $P(V)-2(\sigma d^2)^2v^4$ divided by $8v$ is $3p(1-v)(1+V)-(\sigma d^2)^2v^2$, strictly decreasing. [Bisection](strain.py) at $\sigma=41064$ puts the maximum below $A$. Larger $v$ already costs too much. For negative $v$, $w=-v\le1/2$ and $w\,dP/dw\ge2P$. Thus $(P-A)/w^4$ increases since $4A>2C$. Checking $w=1/2$ gives the signed limit.

## 2. A stronger bound from the incident energy

Use each archived input through its last sample $t_f$, then $j=0$. Require $0\le V\le p$ from $t_f$ through the turn. Write $I=.0131213$, an upper bound on each $\int Fdt$, $F=j^2$, $P_r=(j-b_s u)^2$. The [input estimates](../HDBLAST_MANY_WAVES_20261213/turn.md) apply unchanged because the additional energy $r$ has zero trace and its exchange cancels. Thus $H(t_f)<-b$, $b=.013058$, and $\phi(t_f)<.65d$.

The normalized gap mass $\mu=m_g/a_0^4$ obeys
$$
 \dot\mu=-2x^2[(1+e+H)F-(1+e-H)P_r],\qquad
 e(2+e)=H^2+Q/x-\mu/x^2-\Delta .
$$
In fact $\mu\ge Q-2I$. Initially $\mu>Q$ by the contact constraint. During the file let $E_+=e+\xi H^2=V+\rho+r$. The input bounds give $\dot E_+\le F+.0024$ and $\dot H<.009-.99999F$. Before .002 the latter constant .009 improves to $-.025$ by $|v|\le.28$ and the trace bound. Thus $E_++H$ starts below $-.0000453$ and stays negative, integrating first to .002 and then at most .00414 longer. Hence $\dot\mu\ge-2F$. After the file $\mu$ is nondecreasing. Indeed a proposed turn requires $\alpha>.94$ and $-.01858<H\le0$ throughout the post-file interval by the [last-crossing obstruction](../HDBLAST_MANY_WAVES_20261213/turn.md), so $e\ge-2.2\times10^{-48}$.

Let $V_*$ be the maximum after the file through the turn, $M=P(V_*)$. The [pressure test](../HDBLAST_AFTER_CREST_20261213/pressure.md) applies from any point on this interval because $|H|<.03$. It gives
$$
 M-A/x>-\sqrt{2M}H,\qquad M>A+b^2+b\sqrt{2A+b^2}>.0493616584 .
$$
At the turn itself the first inequality follows locally. Consequently $V_*>.012265197$, requiring $v_*>.8864462$ or $v_*<-.4919686$. At a maximizing time set $W=\sigma\phi_*^2$. Insert $e\ge V_*+W/x^2-\xi H^2$ into the constraint multiplied by $x^2$, using $x^2H^2<(Mx-A)^2/(2M)$. **The terms proportional to $x^2$ cancel** since $V_*(2+V_*)=M/2$. Dropping $(Q-A)(x-1)\le0$ on the right and using $W^2/x^2\ge W^2$ yields
$$
 2(1+V_*)W+W^2 < A^2/(2M)-A+2I+10^{-15}.
$$
The allowance covers $|\Delta|<10^{-17}$ and the subtraction since $e(2+e)<.06$. Inserting the two field bounds gives the limits 756 and 2454. At a crest use $M=C$, $v_*=1$ for 338. The same inequalities hold for $z/\min(s_*,D)$, so a first crest on a successful trajectory requires both $D>z/338$ and elapsed conformal time $s_*>z/338$.

## 3. A momentum test for early turns

Keep Section 2 and require $t_b\le9$ from contact, $0<z\le2.2$, $0\le m\le.055$. From the last $H=-b$ crossing $\tau$ through the turn require **$\phi\ge0$ and $|f|\le4\times10^{-9}$**. The latter is a condition on direct wave forcing, automatic with no waves. A bound derived for long lines alone would not verify it for short ones.

Suppose $\sigma\ge17$. On this final interval define
$$
 g=C-A,\quad \Pi=P(V)-[(1+e)u^2+F+P_r]/[1+2\xi(1+e)],\quad
 \theta=[\Pi-A]_+/g .
$$
The pressure test gives $\int\theta\,dt>2.72817$ and $\int(C-\Pi)dt<.00437502(9-2.72817)$. Project the line momentum onto its static profile, using spatial coordinate $y$,
$$
 J=z\int_0^{D/2}(1-2y/D)X_s\,dy,\qquad J_s=-zX_y(s,0)-2\sigma\phi,\qquad J^2\le zD x^2r/3 .
$$
These follow by parts and Cauchy–Schwarz. Choose $\phi_0$ on the ascent with $V=.01125$, so $\phi_0>.788d$ and $P(V)<A$ there. Write $B=\int_{\phi_0}^\phi b_s^2\,d\phi$ and $Z=\alpha^3(u+B)+J$. The endpoint force cancels exactly,
$$
 \dot Z=-2\sigma\phi/\alpha-\alpha^3 V_\phi-\alpha^3 f+3H\alpha^3 B .
$$
The first two terms sum to at most zero everywhere and at most $-L$ when $\theta>0$, where $L=34d-.16(.055)$. Indeed on the ascent with $\theta>0$ one has $v>.788$ and $\alpha^3V_\phi\ge .94^3(6p/d)(.788)(1-v)\ge34d(1-v)$. Beyond the crest $V_\phi\ge-.16m$.

The [checker](strain.py) bounds $[-B]_+\le3.4(C-P(V))$ and $0\le B\le\delta=10^{-5}$ for $\phi\ge\phi_0$ in the second bound. For the first, the integral from zero to $d$ is below .16 by upper rectangles. Above $.0002$ the remaining tail is below .0012 by integrating $9025(69/q)^4 q^{-2/5}$ with $q=10^6\phi$. The tail from $\phi_0$ is below $\delta$. Hence $\dot Z\le-L\,\mathbf1_{\theta>0}+R$, with $R=|f|+3b[-B]_+$ and $\int Rdt<.00366$.

Apply the constraint argument of Section 2 at **every** time with $\theta>0$, taking ceiling $C$. Retain $\rho+r$ in place of $W/x^2$ and add $x^2(P(V)-\Pi)/2$ to both sides. Since $x\le1$,
$$
 x^2(1.4999u^2+2r)\le x^2[2(1+V)(\rho+r)+(P(V)-\Pi)/2]
 < U-g\theta/2,\qquad U=g/2+A^2/(2C)-A+2I+10^{-15}.
$$
Thus $(\alpha^3 u+J)^2\le K(U-g\theta/2)$ by Cauchy–Schwarz, $K=.667+2.2^2/(6\cdot17)$. Since $\phi>\phi_0$ when $\theta>0$, everywhere
$$
 \theta\le\Psi(Z)=\min\{1,\,2[U-\operatorname{dist}(Z,[0,\delta])^2/K]_+/g\}.
$$
Multiply the differential inequality by $\Psi(Z)$ and integrate using a primitive. Even when $Z$ reverses, its endpoint difference in that primitive is bounded by the total area. With $W=U-g/2>0$ this requires
$$
 .08730<L\int\theta\,dt\le\int_{\mathbb R}\Psi(q)dq+\int Rdt
 < \delta+\frac8{3g}(U\sqrt{KU}-W\sqrt{KW})+.00366
 <.08636 .
$$
The contradiction excludes $\sigma\ge17$. This argument allows any number of returns. Negative excursions during the final interval or larger wave forcing require a separate test.
