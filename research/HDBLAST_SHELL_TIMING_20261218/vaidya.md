# A smooth bulk pulse at a perfectly absorbing wall

[Standard-library replay](vaidya.py)

A decreasing mass in a retarded Vaidya–AdS metric supplies an explicit incident pulse. For two identical retained interiors, the wall radiation density in this example rises from 0.05 to 0.09794507 over a retarded time of 0.01. With the same mass drop compressed into zero duration it reaches 0.10. Expansion slows in both cases.

## Metric and wall equations

Use AdS length one, tuned tension $\lambda$ with $\kappa_5^2\lambda=6$, and stress and energy in units of $\lambda$. The only wall component above tension is radiation, $\rho=R$, $p=R/3$. On each side take
$$
 ds^2=-F\,du^2-2\,du\,dr+r^2d\Omega_3^2,
 \qquad F=1+r^2-\mu(u)/r^2 .
$$
The bulk Einstein equation gives $T_{uu}/\lambda=-\mu_u/(4r^3)$. Thus $\mu_u\le0$ describes positive outgoing null energy that reaches the wall from the retained interior.

Let a dot denote differentiation in wall proper time $\tau$, set $r=a$, $H=\dot a/a$ and $D=d\tau/du>0$. Orient the unit normal from each interior toward the wall. Let $U$ denote the wall velocity. The normal has covariant components $(-\dot a,\dot u)$. Velocity normalization gives $a_u=(D^2-F)/2$. The angular junction condition $n^r/a=1+R$ gives
$$
 1+R=\frac{D^2+F}{2aD},\qquad H=\frac{D^2-F}{2aD},
 \qquad C=1+R+H=D/a .
$$
Since $\Gamma^u_{uu}=-F_r/2$ and $n^u=-\dot u$, the temporal extrinsic curvature is $D_u/D^2+F_r/(2D)$. The radiation junction sets this to $1-3R$. The complete metric evolution is therefore
$$
 a_u=(D^2-F)/2,\qquad D_u=D^2(1-3R)-D(a+\mu/a^3),\qquad \tau_u=D .
$$
These equations require the value of the bulk mass but no derivative of the pulse.

A second integration uses the fluid equations. The normalized incident current on one side equals the normal pressure, $J=-T_{Un}/\lambda=T_{nn}/\lambda=-\mu_u/(4a^3D^2)$. Perfect absorption with two copies gives
$$
 \dot R=2J-4HR,\qquad
 \dot H=(1-3R)(1+R)-1-\mu/a^4-H^2-2J .
$$
Both integrations preserve $H^2=R(2+R)+\mu/a^4-a^{-2}$. In particular $\dot C=-2(C-1)^2-a^{-2}$, so the two terms proportional to flux cancel exactly.

## Smooth profile and domain

Start at $a_0=2$, $R_0=1/20$, $H_0=1/4$. The constraint gives $\mu_0=84/25$ on each side. Set $\mu_1=32/25$. For retarded duration $\epsilon>0$ use $s=u/\epsilon$ and
$$
 \mu(u)=\mu_0+(\mu_1-\mu_0)\frac{b(s)}{b(s)+b(1-s)},\qquad
 b(s)=\begin{cases}e^{-1/s}&s>0,\\0&s\le0.\end{cases}
$$
This smooth mass is constant before and after the pulse. On the collar $1.5\le r\le a(u)$, $F\ge1+1.5^2-\mu_0/1.5^2>0$. The metric and null stress are regular there for every positive width. This construction specifies incoming data at the inner edge. Extending the positive-mass metric down to $r=0$ would introduce a singularity. No regular central emitter is assumed.

For $0<\epsilon\le0.01$ the wall stays on the expanding branch. Indeed, while $2\le a\le2.1$ and $1.25\le C\le1.30$, one has $1.016<F/a^2<1.185$, hence $0.15<H<0.26$ and $0<R<0.11$. The evolution gives $0<a_u<1.50$ and $-1.18<C_u<0$. Starting at $a=2$, $C=1.30$, the wall enters this rectangle and cannot leave during the pulse. Afterward $R\propto a^{-4}$ while expansion continues. The closed spatial geometry contributes a term $-a^{-2}$ that eventually precludes expansion to arbitrarily large radius.

## Thin limit and finite-width correction

In the variable $s$ the right sides of the metric equations acquire a factor $\epsilon$. The bounds above imply $a=a_0+O(\epsilon)$ and $D=D_0+O(\epsilon)$ uniformly across the pulse. In the limit only $F$ changes in the algebraic expressions for $R,H$. Along this limiting jump,
$$
 \frac{dH}{dR}=-1,\qquad
 \Delta R=-\frac{\Delta\mu}{2a_0^4(1+R_0+H_0)}=\frac1{20},\qquad
 H_f=\frac15 .
$$
The mass change here is **per side**. The derivative describes the limiting jump. Between pulses the ordinary wall equations apply.

The profile is symmetric under exchange of its two ends, so its mean mass in $s$ is $(\mu_0+\mu_1)/2$. Inserting the frozen initial $a,C$ in $a_u$ and $C_u$ gives first width derivatives $a_f'=1.17$ and $C_f'=-1.118$ at zero width. At fixed final mass, $R_C=H/C$ and $R_a=(2\mu_1-a^2)/(a^5 C)$. Consequently
$$
 R_f=0.10-0.2125\epsilon+O(\epsilon^2),\qquad
 H_f=0.20-0.9055\epsilon+O(\epsilon^2).
$$
Throughout the specified range $R_C>0$ and $R_a<0$ at the final mass. The strictly larger radius and smaller $C$ at positive width therefore give $R_f<0.10$.

| Retarded duration | Proper duration | Final radius | Final $R$ | Final $H$ |
|---:|---:|---:|---:|---:|
| 0.0100000 | 0.02596812 | 2.01148142 | 0.09794507 | 0.19109747 |
| 0.0050000 | 0.01299202 | 2.00579513 | 0.09895524 | 0.19551108 |
| 0.0012500 | 0.00324950 | 2.00145906 | 0.09973549 | 0.19887056 |
| 0.0003125 | 0.00081247 | 2.00036541 | 0.09993366 | 0.19971718 |
| Limit | 0 | 2 | 0.10 | 0.20 |

## Energy balance and replay

This example uses $V=0$, so it illustrates the local impulse law without relying on the stronger expansion floor of the global timing theorem. Per unit solid angle let $\mathcal E=a^3R$, $dQ=2a^3J\,d\tau$ and $dW=p\,d(a^3)$. The continuity equation gives $d\mathcal E=dQ-dW$. Retarded time supplies the conversion factor $-d\mu/2=D\,dQ$. At width 0.01 the integrated input is 0.4004686252 and the work is 0.0033358636, giving a wall radiation energy gain of 0.3971327616. In the thin limit the input tends to 0.4 and the work vanishes.

Run `python3 -I -B vaidya.py`. The script checks the algebraic bounds and first width derivatives with rational arithmetic. It integrates both systems by fourth-order Runge–Kutta in $s$. An additional mass check avoids differentiating the prescribed mass by using
$$
 (\mu_0-\mu)/2=D\mathcal E-D_0\mathcal E_0+\int(D\,dW-\mathcal E\,dD).
$$
At width 0.01 the peak disagreement in $a,R,H$ fell from $2.40\times10^{-9}$ or less at 64 steps to below $4\times10^{-14}$ at 1024 steps. The maximum constraint and energy balance errors on the latter grid were below $3\times10^{-13}$. These are numerical consistency checks. The zero-width law follows directly from the bounded metric evolution.
