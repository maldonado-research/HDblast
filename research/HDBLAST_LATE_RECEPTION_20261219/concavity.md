# Why the best opening power is unique

[Exposure problem](exposure.md) · [Spherical histories](radial.md) · [Constants check](concavity.py)

For every finite window $s<t_1<t_2$, finite rate limit $K>0$ and weight $0\le d\le4$ in the spherical comparison, the exposure $I_d(\alpha_c)$ is **strictly concave in the opening value** $c$. Together with the endpoint exclusions this gives exactly one optimal opening fraction, strictly between $c_0$ and 1. The strict order comparisons also fix the schedule up to closing. No choice of the control after closing affects the result.

The proof uses the late mass range and stationary pressure law of this example. We compare mixtures of two schedules in wall proper time. Each mixture has its own evolving gravitational field.

## Interpolate the schedules

Take two different opening values $c_-<c_+$. The optimal schedules at those values are ordered pointwise. Join them by
$$
 \alpha=\alpha_{c_-}+\lambda\beta,\qquad
 \beta=\alpha_{c_+}-\alpha_{c_-}\ge0,\qquad 0\le\lambda\le1 .
$$
This is feasible for $c=(1-\lambda)c_-+\lambda c_+$. It need not be optimal there. It suffices to prove that the exposure is strictly concave **along this line**. Indeed $I_d(\alpha_c)\ge I_d(\alpha)$ by optimality at fixed $c$. This avoids taking derivatives of the switch times of the preferred schedule.

Write a prime for $\partial_\lambda$ and a dot for a wall-time derivative. We will show that the weighted cap $E_d=L z^{5-d}/(2x^2)$ obeys $E_d'\le0$ and $E_d''\le0$ with strict inequalities whenever the schedules have differed over a positive duration in the past. Then
$$
 (\alpha E_d)''=\alpha E_d''+2\beta E_d'\le0.
$$
The inequality is strict on an interval just after $t_1$ since $\beta(t_1)>0$ and both schedules are continuous. Integration proves the claim. Derivatives in $\lambda$ follow from the smooth dependence of the state equations on a parameter on this compact time interval. Even at a bend in the time profile, the interpolated control is affine in $\lambda$.

## A late range for the power law

Recall $e=1.8$, $A=\sqrt{1+e^2}$, $C=2A-1/A$, $b=\sqrt{A^2-\mu/e^2}$ and $L=2eb^2(A-b)(4b-C)$. By the [initial clock enclosures](../HDBLAST_FIRST_ECHO_20261219/clock.md) the label of $s$ lies in $(0.5049,0.505)$. The explicit saturated trajectory gives $1.689<b(s)<1.690$ and $\mu(s)>4.48$. On $1.689\le b\le A$ the first and second mass derivatives are
$$
 L_\mu=\frac{16b^2-3(4A+C)b+2AC}{e},\qquad
 L_{\mu\mu}=-\frac{32-3(4A+C)/b}{2e^3}.
$$
The first derivative is positive and increases with $b$. Therefore $L$ decreases with $b$ and is below 12. Use $k=z/x$ and the [background bounds](radial.md)
$$
 z<0.134,\quad 1.588<x<1.844,\quad
 0.463<H\le W=x-9/8<0.719,\quad \dot z=-Hz .
$$
Over any interval after $s$, the mass loss is bounded by $12\int_s^\infty k\,dt\le12(0.134)/(1.588\cdot0.463)$. Consequently $\mu>2.292$ and $b<1.88$. The bounds needed below are
$$
 8.85<L<12,\qquad 0.25<L_\mu<2.54,\qquad L_{\mu\mu}<-0.936 .
$$
In particular $L_\mu^2+LL_{\mu\mu}<-1.831$. The negative curvature of the mass-dependent power law will dominate the variation of the clocks and area.

## First variations

Set $y=\log a$, $\eta=-\xi$ with $\xi=\int_\mu^8 dm/L(m)$, so $d\mu/d\eta=L$. The three evolution equations are
$$
 \dot y=H=\frac{x^2-1-z^2+\mu z^4}{2x},\qquad
 \dot x=2[(9/8)^2-1]-2W^2-z^2,\qquad \dot\eta=-\alpha k .
$$
Use $(u,v,m)=-(y,x,\eta)'$. By the [ordered histories estimate](bounds.md) applied to two neighboring values of $\lambda$,
$$
 u,v,m\ge0,\qquad u+v\le\epsilon m,\qquad \epsilon=0.00105 .
$$
Here $u$ is a variation of log radius. The last two differentiated equations give
$$
 \dot v=2z^2u-4Wv,\qquad
 \dot m=k\beta+\alpha k(u+v/x)\ge k\beta .
$$
All variations vanish initially. At an earlier time $r\le t$ we have $z(r)^2\le z(t)^2\exp(2\cdot0.719(t-r))$. Integrating for $v$ using the nondecreasing $m$ gives
$$
 v(t)\le\frac{2\epsilon}{4(0.463)-2(0.719)} z(t)^2m(t)
 <0.0051 z(t)^2m(t)
$$
when $m(t)>0$. Thus even the terms proportional to $v^2$ alone in the next variation have an integrable coefficient after division by $m^2$.

## Bounding the second variations

Put $(U,V,M)=-(y,x,\eta)''$, $h=(u,v,m)$ and $S=|U|+|V|$. There is no sign assumption on the second variations. Differentiating again gives
$$
 \begin{aligned}
 \dot U &= H_y U+H_x V+H_\eta M-h^\top D^2 H\,h,\\
 \dot V &=2z^2 U-4WV+4z^2u^2+4v^2,\\
 \dot M &=2k\beta(u+v/x)+
      \alpha k\left[U+V/x+(u+v/x)^2+v^2/x^2\right].
 \end{aligned}
$$
Use $H_y=(z^2-2\mu z^4)/x$, $H_x=1-H/x$ and $H_\eta=Lz^4/(2x)$. For clarity the upper triangle of the Hessian has rows
$$
 \begin{aligned}
 H_{yy}&=(-2z^2+8\mu z^4)/x,& H_{yx}&=-H_y/x,& H_{y\eta}&=-2Lz^4/x,\\
 H_{xx}&=(-1-z^2+\mu z^4)/x^3,& H_{x\eta}&=-Lz^4/(2x^2),&
 H_{\eta\eta}&=L L_\mu z^4/(2x).
 \end{aligned}
$$
In the displayed order their magnitudes are bounded by $2z^2,0.4z^2,16z^4,0.26,2.4z^4,9.6z^4$. The $|V|$ coefficient in the derivative of $S$ is at most $1-4W<0$. Using the first-variation bounds yields, almost everywhere,
$$
 \dot S\le 2.63z^2S+4z^4|M|+(10z^4+0.00001z^2)m^2 .
$$
Write $\bar S,\bar M$ for the suprema of $S,|M|$ from $s$ through the current time. Set $J_i=0.134^i/(0.463i)$ so that $\int_s^t z^i\,dr\le J_i$. Gronwall's inequality gives
$$
 \bar S\le e^{2.63J_2}\big[4J_4\bar M+(10J_4+0.00001 J_2)m^2\big]
 \le 0.00075\bar M+0.0019m^2 .
$$
In $\dot M$ the term with $\beta$ integrates in absolute value to at most $\epsilon m^2$ since $k\beta\le\dot m$. The remaining terms give
$$
 \bar M\le\epsilon m^2+0.183(\bar S+2\epsilon^2m^2)
 \le0.183\bar S+0.001051m^2 .
$$
Solving these two inequalities gives $\bar S\le0.002m^2$ and $\bar M\le0.0015m^2$.

## The cap along the interpolation

Take $n=5-d\in[1,5]$. Direct differentiation gives
$$
 \begin{aligned}
 (\log E_d)' &=nu+2v/x-L_\mu m,\\
 E_d''/E_d &=
 [(\log E_d)']^2+nU+2V/x+2v^2/x^2+L L_{\mu\mu}m^2-L_\mu M .
 \end{aligned}
$$
The first line lies between $-L_\mu m$ and $(5\epsilon-0.25)m$. Its square is at most $L_\mu^2m^2$. Substitution in the second line proves
$$
 E_d''/E_d
 \le [2.54^2-8.85(0.936)+5(0.002)+2\epsilon^2+2.54(0.0015)]m^2
 \le -1.8m^2 .
$$
This supplies both signs used in the interpolation argument. The bound controls the cap along ordered linear mixtures. It does not assert concavity for arbitrary intersecting controls.

Run `python3 -I -B concavity.py` with the standard library for exact rational checks of the margins, including an exponential tail bound for the saturated start. The proof depends on the quoted earlier clock bounds. The numerical maximizer in [the exposure example](exposure.md) is an estimate even though uniqueness is analytic.
