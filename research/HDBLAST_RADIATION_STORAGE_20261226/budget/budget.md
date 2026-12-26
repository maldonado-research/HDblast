# How long can the source hold the outgoing radiation?

[Study](../README.md) · [Spectrum](../spectral.md) · [Exact checks](budget.py) · [Previous source law](../../HDBLAST_CAUSAL_STEERING_20261226/source.md) · [Stationary junction](../../HDBLAST_JOINT_EMISSION_20261219/junction.md)

**A reservoir on a gravitating surface has to fit both its energy and its pressure.** For two equal output currents with exponential residence times $\tau,2\tau$, assume the stored radiation has surface pressure one third of its energy density. With the steering reserve below, the local mechanical bounds pass for $0\le\tau\le0.000162$. They fail for $\tau\ge0.0001624$. This leaves an unresolved interval. These numbers use emitter proper time in units of the anti-de Sitter radius.

The exclusion uses the end of turn-on, long before steering. Placing no restriction on angles beyond the prescribed early support still excludes $\tau\ge0.000302$ with the reserve or $\tau\ge0.000353$ without it. This is a restriction on a particular placement and stress law for the delay apparatus. A different source trajectory, stress law, earlier preparation, or a delay elsewhere changes the question.

## Conservation at the source

Keep the [gradual launch](../../HDBLAST_THERMAL_BANDS_20261226/launch.md) and [angular law](../../HDBLAST_CAUSAL_STEERING_20261226/source.md). Use emitter age $s\in[0,0.8]$, launch fraction $w=\sin^2(5\pi s)$ until $s=0.1$ and unity afterward, and effective age $\xi=\int_0^s w(v)\,dv$. Set
$$
 e=1.8,\quad A=\sqrt{1+e^2},\quad g=3A/e-e/A,\quad
 \Sigma_0=(A-\sqrt{A^2-8/e^2})/(2e),\quad
 \Sigma=\frac{g}{8+(g/\Sigma_0-8)\exp(g\xi)}.
$$
$$
 J_0=\Sigma(g-8\Sigma),\quad J=wJ_0=-\Sigma',\quad
 b=A-2e\Sigma,\quad K=\frac{e}{6b},\qquad Z=16\Sigma-g,\quad J_0'=JZ.
$$

Into each branch $i$ send $P_i=(J+\tau_iJ')/2$. The residence law $B_i'=P_i-B_i/\tau_i$ from empty gives exactly $B_i=\tau_i J/2$. Each branch emits $J/2$. Zero residence is the instantaneous limit. Since $J'/J=w'/w+wZ\ge-2.56$ for $w>0$, these inputs are nonnegative on the passing range. Both vanish at launch. Near zero $J$ rises quadratically and the delay compensation term rises linearly. Their ratio diverges there, but no infinite incident power is needed. This prescription assumes that the launch derivative can be programmed. It does not anticipate a future steering direction.

Use the [stationary shell junction](../../HDBLAST_JOINT_EMISSION_20261219/junction.md) with a vacuum core. Write $\bar d$ for the emitted mean cosine deficit. At the exterior face $T_{nn}=J(1-\bar d)$, so the required pressure and its deficit from the stiff value obey
$$
 p_e=\Sigma-2V_*,\qquad V_*=K[J_0-J+J\bar d].
$$
Let the thermal material, work store and stored radiation have energies $U,V,B$ per proper area and corresponding surface pressures $U,-V,B/3$. The last pressure is a constitutive assumption for isotropic internal transport along three tangential directions. It does not follow from the directions of the escaping rays. Preserving the output direction labels during storage is an additional idealization. The pressure formula requires
$$
 B=B_1+B_2=\tfrac32\tau J,\qquad
 V=V_*-B/3,\qquad U=\Sigma-V_*-2B/3,\qquad U'=-P-V',\qquad P=J+B'.
$$
Thus $V$ must cover the steering reserve $R_c=5\times10^{-6}$ **after** accounting for the stored radiation. For an alternative pressure $w_B B$, the subtracted amount in $V$ would be $(1-w_B)B/2$. An isotropic buffer already uses less of the available pressure deficit than a pressureless one.

The controller is the [previous overdamped coordinate](../../HDBLAST_CAUSAL_STEERING_20261226/actuator.md), with stiffness 0.4, peak $\le0.005$ and dissipated power $D_a$. Its potential is inside $R_c$. Holding this reserve constant requires converter power $V'+D_a$, with $D_a$ returned to the material. The material loses energy at rate $P+V'$. Assume one-way, lossless transport of independent modes inside the buffer. The upstream local entropy allowance is tested at injection,
$$
 Tj_{\rm loc}-P\ \ge\ V'+D_a .
$$
An ideal delay line can carry each packet's entropy forward with it. For example, in an independent-stream description a packet entropy current $j_i$ entering a branch gives stored entropy $\int_0^s e^{-(s-v)/\tau_i}j_i(v)\,dv$ and an outgoing entropy current equal to that integral divided by $\tau_i$. Stored entropy and outgoing transport must not be charged twice. This assumes reversible routing after injection. The upstream allowance counts only the entropy removed locally, including the reduction due to any returning port. No entropy gain from mixing is used. Real routing losses, modulation work, wave coherence or feedback would require additional terms.

## Angle and age bounds

Let $u$ be uniform on $[0,1]$. The injected energy has angle $q=\sin^3\theta$ given by
$$
 q=10^{-8}+[a(2-a)]^{3/2}+fG(u),\qquad
 G(u)=u+\tfrac18[u^{1/3}+1-(1-u)^{1/3}],\qquad
 f=\frac{1.01J_0}{800(\Sigma/0.10278215)^{5/2}} .
$$
The steering coordinate satisfies $0\le a\le0.005$, $|a'|<0.165$ and $a=0$ through age 0.52. Denote $D(q)=1-\sqrt{1-q^{2/3}}$ and $d(s)=\int_0^1D(q)\,du$. The earlier bounds give
$$
 0.064<\Sigma<0.203,\quad 1.33<b,\quad 0.13<J_0<0.205,\quad
 D(q)<0.0071,\quad d<0.0061,\quad |d'|<0.172.
$$
Before steering $|d'|<0.0063$. These follow by concavity of $D$ on this band, $\int G=5/8$ and $f'/f=w(3g/2-4\Sigma)$. A change in $a$ contributes at most $|a'|$ to $|d'|$ since $D([a(2-a)]^{3/2})=a$ and the offset reduces the derivative. For the width contribution bound $D'(q)fG\le(fG)^{2/3}/[3(1-0.0071)]$ and average.

At any age with $J>0$, the law of the age $r$ of an escaping packet in branch $i$ has survival probability
$$
 \Pr_i(r>x)=e^{-x/\tau_i}J(s-x)/J(s)\quad(0\le x<s).
$$
This follows by integrating the injection rate up to $s-x$ with the exponential survival factor. For $x\ge s$ the probability vanishes. The branch deficit $d_i$ is the expectation of $d(s-r)$. Thus $\bar d=(d_1+d_2)/2$ is bounded by 0.0061. In particular no future, more oblique emission can supply extra pressure deficit during launch.

## Upper limits from a single event

At $s=0.10$, $\xi=0.05$ and $J=J_0$. Before this event the angular support lies below $10^{-8}+5f(0.10)/4$ since $f$ increases. Thus $\bar d<0.000803$. A sharper bound uses the whole profile. Since $d$ increases before steering, $\bar d\le d(0.10)$. At this event $10^{-8}/f<0.000195$ and $D=q^{2/3}/(2-D)$, giving
$$
 d(0.10)<\frac{f^{2/3}}{2-0.000803}
 \int_0^1(G+0.000195)^{2/3}\,du
 <\frac{0.70258 f^{2/3}}{2-0.000803}.
$$
Requiring $V\ge R_c$ implies $\tau\le 2(K\bar d-R_c/J)$. The following strict necessary upper limits use outward bounds.

| Information available up to age 0.10 | With reserve | Without reserve |
|---|---:|---:|
| Only the angle support | 0.000302 | 0.000353 |
| Full injected profile with angle-independent residence in each branch | 0.0001624 | 0.0002135 |

The first row retains the matched power and inventory $B=3\tau J/2$. The second uses the absence of angular selection by the delays. Both rows assume that release preserves the early support. No condition at the receiving wall enters the exclusion.

## Keeping the reserve through age 0.80

Set $\tau\le0.000162$, $m=0.000324$ and $L=2.56$. Then $\tau_i\le m$. Since $J'/J\ge-L$, the survival function above is at most $\exp[-(1/\tau_i-L)x]$. Therefore $\mathbb{E}_i[e^{-Lr}]\ge1-L\tau_i$. Also $(2/3)(\log f)'\le L$. Using $D\ge q^{2/3}/2$ and the lower integral bound $\int G^{2/3}\,du>0.70233$ gives
$$
 K\bar d > H(\xi)=K\,\tfrac12 f^{2/3}(0.70233)(1-Lm).
$$
We have $H(0.05)>c=0.000106539$ and
$$
 1.4<\frac{d\log H}{d\xi}=g-\frac{8\Sigma}{3}-\frac{2eJ_0}{b}<L.
$$
After launch $V/J-R_c/J\ge H-\tau/2-R_c/J_0$. The right side increases since $1.4c>L R_c/0.13$.

For the launch, put $y=0.05-\xi$. Then $1-w=\sin^2[5\pi(0.10-s)]\ge100y^2$ since $y\le0.10-s$. On this interval $|Z|<0.70$ and $K>0.219$. Write $(1-w)+w\bar d=\bar d+(1-w)(1-\bar d)$. In the resulting estimate use $H\ge c(1-Ly)$, $1-\bar d>1-0.0061$ and $|d(1/J_0)/d\xi|\le0.70/0.13$. Thus
$$
 \frac{V-R_c}{J_0}\ge
 c-\frac{R_c}{J_0(0.10)}-\frac{\tau}{2}
 -\left(Lc+\frac{0.70R_c}{0.13}\right)y+21y^2>0 .
$$
Here $J_0(0.10)$ is evaluated at emitter age 0.10. The last strict inequality follows at the minimum of the quadratic, covering the end of turn-on and hence the initial point of the increasing post-launch bound. At zero current the expression is interpreted by continuity.

## Pressure rate and entropy

For the delayed rate, differentiate the deficit current using $\tau_i(Jd_i)'+Jd_i=(J+\tau_i J')d$. Define
$$
 M=\tfrac12\sum_i(d-d_i)/\tau_i,\qquad
 \frac{V_*'}{J}
 =K\left[
 Z(1-w+wd)-\frac{w'}{w}(1-d)+M-
 \frac{2eJ_0}{b}(1-w+w\bar d)
 \right].
$$
The survival bound implies $|M|\le\sup_{v\le s}|d'(v)|/(1-Lm)$. The zero-delay limit uses $M=d'$. The pressure derivative is $p_e'=-J-2V_*'$.

* During launch, multiplying out the singular-looking ratio $w'/w$ leaves a bounded term $w'J_0$. Use $|w'|\le5\pi$, $|Z|<0.70$ and the pre-steering derivative bound to obtain $|p_e'|<2$. For an upper bound on $V_*'/J$, $w'/w=10\pi\sqrt{(1-w)/w}\ge30(1-w)$ absorbs the term $0.70(1-w)$, leaving $V_*'/J<0.003$. For $w<1/2$ the result is negative. Since $J'\ge0$ during launch, $V'\le V_*'$.
* After turn-on, use $w=1$ and $|Z|<L$. Before steering use $b>1.33$ and $|d'|<0.0063$, then $b>1.66$ and $|d'|<0.172$. Thus $|V_*'/J|<0.036$ and $|p_e'|<0.220$. The total stress obeys $|p_e|\le\Sigma$ since $V_*\ge0$ and $U>0$.

The actuator is idle during turn-on and satisfies $D_a/J<0.00254$ during steering. This uses $D_a=0.4\,t_a(a')^2$ with steering response time $t_a$ and $t_a|a'|\le0.005$. Since $V'=V_*'-\tau J'/2$ and $P\ge(1-3\tau L/2)J$,
$$
 \frac{V'+D_a}{P}\le\frac{0.036+L\tau/2+0.00254}{1-3\tau L/2}<0.04 .
$$
It suffices for the injection ports together to supply $Tj_{\rm loc}/P\ge1.04$ when $w\ge1/2$ and unity when $0<w<1/2$. At launch $P=0$ and all rates vanish.

## Required thermal power per angle

The temperature law uses $T/T_{\rm ref}=\sqrt{U/0.10278215}$. Let $\chi=K(g-8\Sigma)$, below 0.24 during launch and 0.336 throughout. Then
$$
 U/\Sigma=1-\chi(1-w+w\bar d)-\tau w(g-8\Sigma)>0.75.
$$
In units of the full continuum power $800(U/0.10278215)^{5/2}$ per $dq$, branch $i$ requires
$$
 \eta_i=\frac{w+\tau_i(w'+w^2Z)}
 {2(1.01)G'(u)(U/\Sigma)^{5/2}}.
$$
Use $G'(u)\ge G'(1/2)>1.1322$ and $(1-x)^{5/2}\ge1-2.5x$. With $r=1.01(1.1322)(0.8802)$, the full launch bound follows from
$$
 r[1-2.5(0.336\cdot0.0061+\tau L)]>1+0.70m .
$$
During turn-on put $v=\sqrt{1-w}$ and use $w'\le10\pi v$. The sufficient inequality becomes
$$
 (1-0.60r)v^2-10\pi m v+
 r[1-2.5(0.24\cdot0.0061+\tau L)]-1-0.70m>0 .
$$
Its leading coefficient is positive and its discriminant negative. Thus each branch requires **less than 0.4401** of the full power at every angle. Selecting actual ports to meet the two power demands and entropy bound is a [separate calculation](../spectral.md).

Run **python3 -IB budget.py**. It uses standard-library fractions, bounds exponentials on $[0,2]$ by a degree-20 Taylor sum with twice the first omitted term as upper remainder, and compares positive square and cube roots by powers. For the two angular integrals it uses monotone rectangles on 16,384 cells. Integer cube roots on a fixed-point grid of spacing $10^{-14}$ give directed bounds for all fractional powers. The inequalities concern the specified source model and are independent of error in numerical propagation.

## How close does the launch come to using the whole reserve?

[Optional numerical calculation](near.py) · Run **python3 -IB near.py** with NumPy and SciPy.

The bounds above suggest looking just before full launch. Search $s\in[0.09999,0.10]$ for a local minimum of $V-R_c$ at each trial residence time. The search gives a candidate zero at $\tau\simeq0.0001622080$, near $s=0.099998374$. At $\tau=0.00016$ this smallest sampled margin is still positive, about $2.1632\times10^{-7}$ per proper area. During this interval the direction command is idle. The calculation tests the chosen constant reserve even when the steering potential itself is zero.

For this check, convolve the feed directly. With $x$ the time spent in the reservoir divided by the residence time, take the feed to vanish for negative ages and compute
$$
 J\bar d=\sum_{i=1}^2\int_0^\infty e^{-x}P_i(s-\tau_i x)d(s-\tau_i x)\,dx .
$$
The program uses Gauss–Laguerre integration over $x$. All evaluation ages at the two chosen orders here are positive. It independently checks that replacing $d$ by unity yields $J/2$ per branch. For $d$ it uses Gauss–Legendre integration with $u=\sin^6\phi/(\sin^6\phi+\cos^6\phi)$ on $0\le\phi\le\pi/2$ to smooth the endpoints. A bounded scalar minimization in $10^6(0.10-s)$ is nested inside a scalar root search in $\tau$.

Increasing the order of both quadratures from 48 to 80 changed the candidate residence time by less than $10^{-12}$ and the minimizing age by less than $10^{-9}$ in the reference run. These are empirical comparisons. The search can miss a lower minimum, has no certified numerical error bound and does not establish a unique transition. The rigorous inclusion and exclusion bounds remain unchanged.
