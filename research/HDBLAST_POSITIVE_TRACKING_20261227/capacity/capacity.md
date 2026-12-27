# Can the corrected input fit at every angle?

[Study](../README.md) · [Rational checks](capacity.py) · [Source budget](../../HDBLAST_RADIATION_STORAGE_20261226/budget/budget.md) · [Frequency assignment](../../HDBLAST_RADIATION_STORAGE_20261226/spectral.md)

**Each branch needs less than 44.1% of the continuum power per unit angle coordinate. Its disjoint frequencies can supply more than 47.45%.** This includes turn-on and both ends of the angular band. The intensity test holds for $0\le\tau\le0.0001624$. The pressure reserve independently restricts this interval.

## The cost of moving the edges

Use the [earlier steering law](../../HDBLAST_CAUSAL_STEERING_20261226/source.md) with amplitude $0\le\delta\le0.004$ and fixed nonnegative causal averaging of total mass at most one. This covers all four histories here. The desired density is $F=J/(fG')$ at $q=\ell+fG(u)$, where
$$
 G(u)=u+\frac{u^{1/3}+1-(1-u)^{1/3}}8,\qquad
 \ell=10^{-8}+[a(2-a)]^{3/2}.
$$
Write $p=f'/f$, $r=\ell'/f$ and $Z=16\Sigma-g$, with $g$ the source constant. Primes on $G$ denote quantile derivatives. The other primes denote emitter-time derivatives. The source budget gives $J=wJ_0$, $J_0'=JZ$, $0\le p<3.84$, $Z<0.70$. For residence time $T=\tau$ or $2\tau$, the actual input is at most $[F+T\partial_s F]_+/2$ because normalization after clipping only reduces the positive part. At fixed $q$ one has $\partial_su=-(r+pG)/G'$. Thus
$$
 \frac{f}{J_0}(F+T\partial_sF)=
 \frac{w+T(w'+w^2 Z-wp)}{G'}+
 Tw(r+pG)\frac{G''}{(G')^3}.
$$
The taper makes both terms vanish at the ends. Bounding the edge velocity and the slope separately by their global maxima would waste much of the available power margin.

**Velocity.** Write $a=\delta z$, where $z=\mathbb E H$ and $H$ is the unit pulse at the delayed age. Assign any missing probability to zero. On a $\sin^4$ ramp, $|H'|=(4\pi/b)H^{3/4}\sqrt{1-\sqrt H}$, with $b=0.16$ on the rise and $0.124$ on the fall. Use the smaller $b$ once either slope is possible. By Cauchy–Schwarz,
$$
 \mathbb E[H^{3/4}\sqrt{1-\sqrt H}]
 \le\sqrt{z(\mathbb E\sqrt H-z)}\le\sqrt{z(\sqrt z-z)}.
$$
Hence $|\ell'|^2\le18\delta^3(4\pi/b)^2 t^5(1-t)$ with $t=\sqrt z$. The last factor peaks at $t=5/6$. Through age 0.555, causality limits $t\le1/2$ because even the undelayed pulse has completed less than half its rising ramp. The table uses the increasing width $f=1.01J_0/[800(\Sigma/0.10278215)^{5/2}]$ evaluated at each starting age.

| Ages | $b$ | Maximizing $t$ used | Lower bound on $f$ |
|---|---:|---:|---:|
| 0.52 to 0.555 | 0.16 | 1/2 | 0.000199 |
| 0.555 to 0.635 | 0.16 | 5/6 | 0.000225 |
| 0.635 to 0.80 | 0.124 | 5/6 | 0.000296 |

Every row gives $|r|<98$. Earlier $r=0$. Thus $|r+pG|\le102.8$ throughout.

**Angular shape.** Put $m=0.0003248$. The scaled signed input above is bounded by $wE+mw'$ since $G'\ge1$, with
$$
 E=\frac{1+0.70m}{G'}+102.8m\frac{|G''|}{(G')^3}<0.8843.
$$
To check the strict inequality on both halves, put $x=\min(u,1-u)^{1/3}$, $y=(1-x^3)^{1/3}$, $d=x^2+[1+(x/y)^2]/24$. Then $1/G'=x^2/d$ and $|G''|/(G')^3=x[1-(x/y)^5]/(36d^3)$. On each interval of length $1/4000$ up to $2^{-1/3}$, use the right endpoint for the powers of $x$ in the numerators and the left endpoint for the increasing $x/y$ and $d$. The last interval extends slightly beyond the midpoint and covers it. The code bounds $y$ from above by cubing rational candidates. This encloses every angle, including the neighborhoods where the derivative term is largest.

## Turn-on and full power

Let $\chi=1.8(g-8\Sigma)/[6(\sqrt{1+1.8^2}-3.6\Sigma)]$. The unit of power per $dq$ is $800(U/0.10278215)^{5/2}$. In those units the required input to a branch satisfies
$$
 \eta\le\frac{0.8843w+mw'}{2.02(U/\Sigma)^{5/2}},\qquad
 \frac U\Sigma=1-\chi(1-w+w\bar d)-\tau w(g-8\Sigma).
$$
The emitted mean cosine deficit $\bar d$ is at most 0.0071 even with stored directions because all earlier support lies within this limit. Use $g-8\Sigma<2.56$, $\chi<0.336$ and $\chi<0.24$ during turn-on. Once $w=1$, the tangent inequality $(1-X)^{5/2}\ge1-2.5X$ gives $\eta<0.441$. During turn-on set $v=\sqrt{1-w}$, so $w'\le10\pi v$. The same claim follows because
$$
 2.02(0.441)[1-2.5(0.24(v^2+0.0071)+2.56\tau)]
 -0.8843(1-v^2)-10\pi m v>0 .
$$
At the largest $\tau$ this quadratic has positive leading coefficient and negative discriminant. At zero current the injection vanishes by continuity.

## Frequencies and entropy

The same estimates give $0.75<U/\Sigma\le1$. The [alternating frequency intervals](../../HDBLAST_RADIATION_STORAGE_20261226/spectral.md) therefore retain their previous temperature range, angular resolution and supply bound. Evaluating the costs before rounding gives more than 0.4745 per branch. Even retaining only a fraction 0.93 of the available multiplicity uniformly at every frequency and angle gives $0.93(0.4745)>0.441$. This optional 7% reduction assumes identical independent species with whole multiplets removed uniformly, fixed source state and no heat or work cost. Concentrated spectral gaps or dissipative losses require other tests.

At each angle, fully open successive retained multiplets up to the demand and use at most one partial multiplet. Normalization after clipping preserves the total branch power $(J+TJ')/2$, and the input support length is at most $5f/4$. For $w\ge1/2$, integrated demand in the harmonic calculation's units exceeds $24(1-2.56m)f/(4\cdot1.01)>5.9f$. Partial multiplets consume at most $0.0121(5f/4)$. Even crediting excess entropy only on fully open multiplets, the ratio of temperature times local entropy removed to input power exceeds
$$
 1+\frac{1-e^{-16}}{16}\left(1-\frac{0.0121(5/4)}{5.9}\right)>1.062 .
$$
For $0<w<1/2$ the concavity bound of unity still applies. These estimates assume independent thermal inputs, unused power reabsorbed locally and ideal switching. A wave calculation must account for frequency conversion, return paths and drive work.

Run **python3 -IB capacity.py** for the rational inequalities. The script bounds the exponential in the width estimate by a positive Taylor sum and uses $\pi<22/7$. It re-evaluates the harmonic and entropy costs using the bounds derived in the frequency assignment.
