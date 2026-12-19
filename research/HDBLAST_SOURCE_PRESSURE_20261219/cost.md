# What a limit on source pressure permits

[Study](README.md) · [Rate and feasibility checks](cost.py) · [Spherical equations](../HDBLAST_LATE_RECEPTION_20261219/radial.md) · [Earlier finite exposure](../HDBLAST_LATE_RECEPTION_20261219/exposure.md)

For the previous example with the arriving power fraction changing at a rate of two per unit wall time, the actual pressure rate reaches approximately **1.57438 per unit emitter time**. This is about **8.83 times** the smallest rate limit that permits continued maximum emission from the first return. The two rate constraints describe different physics.

## The varying pressure interval

Write $u$ for emitter proper time since launch, $t$ for wall proper age since first light, $e=1.8$ for the fixed source radius and $B=9/8$ for wall tension. Use unit anti-de Sitter length and light speed. The source density is $\Sigma$. Define
$$
 A=\sqrt{1+e^2},\qquad C=2A-1/A,\qquad g=3A/e-e/A,\qquad
 b=A-2e\Sigma,\qquad f(\Sigma)=\Sigma(g-8\Sigma).
$$
The [stationary junction](../HDBLAST_STATIC_EMITTER_20261218/source.md) allows the local pressure to lie between the zero-emission pressure $p_0$ and $\Sigma$. If $\alpha\in[0,1]$ is the fraction of allowed emission, then
$$
 p_0(\Sigma)=\frac{\Sigma}{3}(C/b-1),\qquad D(\Sigma)=\Sigma-p_0=\frac{ef}{3b},\qquad
 p_e=p_0+\alpha D,\qquad
 \Sigma'=-\alpha f=-\frac{3b}{e}(p_e-p_0).
$$
A prime is a derivative in $u$ and a dot a derivative in $t$. Set $h=dp_0/d\Sigma=(AC/b^2-1)/3$. At and after the first return $0<h<1$, so both $p_0$ and $D$ decrease when $\Sigma$ decreases. In the receiver notation of the [spherical study](../HDBLAST_LATE_RECEPTION_20261219/radial.md), $N=dt/du=x/(bz)$. Differentiation gives
$$
 \boxed{p_e'=-\alpha f[ h+(1-h)\alpha ] + D N\dot\alpha .}
$$
Even where $\dot\alpha=0$ the first term need not vanish. A finite pressure rate means an absolutely continuous $p_e$ with $|p_e'|\le P$ almost everywhere. An instantaneous shutoff or restart while $D>0$ is excluded.

## Sharp feasibility thresholds

The common history runs at maximum until the first return to the emitter, $u_*\simeq0.50490940702548$. Put
$$
 \Sigma_F(u)=\frac{g}{8+(g/\Sigma_0-8)\exp(gu)},\qquad
 \Sigma_0=\frac{A-\sqrt{A^2-8/e^2}}{2e},\qquad
 \Sigma_*=\Sigma_F(u_*) .
$$

* **If the rate limit starts at the return**, the exact minimum is $P_*=f(\Sigma_*)\simeq0.17837454171$. Indeed pressure continuity forces $\alpha(u_*)=1$ and hence $\Sigma'_+=-f(\Sigma_*)$. Since $p_e\le\Sigma$, starting at equality, the allowed lower line $p_e\ge\Sigma_*-P(u-u_*)$ must descend at least that fast. This argument also excludes all alternative continuations below threshold. On the saturated continuation $\Sigma_*<g/16$, so $f$ decreases and the bound is sufficient.
* **If the rate limit covers the prescribed early discharge as well**, the exact minimum is $g^2/32\simeq0.20443527254$. The parabola $f$ reaches this maximum at $\Sigma=g/16$, between launch and the return. The corresponding source age is $g^{-1}\log[8/(g/\Sigma_0-8)]\simeq0.21286181290$.

The second threshold assumes a saturated history starting at the specified launch state. A discontinuous jump into that state from a preceding quiescent source would require separate treatment. Neither threshold supplies a microscopic pressure law.

## Can the receiver ever see the source go dark?

The [ordering in retarded time](../HDBLAST_CAUSAL_REPLY_20261218/order.md) makes the saturated deadline the latest of the allowed histories. At each common retarded time the saturated mass is the smallest, so $b=\sqrt{A^2-\mu/e^2}$ and the rate of advance of emitter time in that coordinate are largest. Integrating $du=b\,dU$ gives an upper bound in emitter time as well. By the [clock enclosures](../HDBLAST_FIRST_ECHO_20261219/clock.md), all visible rays after first return satisfy
$$
 0\le v=u-u_* < T=0.7891000303-0.5049094069=0.2841906234 .
$$
The receiver's proper future is infinite. Only a finite interval of source proper time is visible.

| Upper bound on $P$ | Guaranteed fraction on every visible ray after first return |
|---:|---:|
| 0.178374542 | $\alpha>0.764$ |
| 0.204435273 | $\alpha>0.523$ |
| 0.271 | $\alpha>0.001$ |

Each statement concerns feasible histories. These are one-sided guarantees. The first two choices round the sharp thresholds upward.

Here is the rational test behind the table. Divide $[0,T]$ into 8192 equal steps of length $\delta$. Begin with $S=0.1027821520$, an upper bound on $\Sigma_*$. On a step ending at $v_j$ set $l=0.1027821517-Pv_j$. Throughout the step $\Sigma\le S$ and $p_e\ge l$. Evaluate an upper bound $p_+$ on $p_0(S)$ using the bracket on $A$ in [the program](cost.py). For the three choices the code checks $p_+<l\le S$. Since $(\Sigma-p_e)/(\Sigma-p_0)$ is the missing fraction,
$$
 \alpha\ge \frac{l-p_+}{S-p_+},\qquad
 S_{\rm next}=\operatorname{roundUp}\left[S-\delta\,\frac{3(A_{\rm low}-2eS)}e(l-p_+)\right] .
$$
The first inequality follows by replacing $\Sigma$ by its upper bound, $p_e$ by its lower bound and then $p_0$ by its upper bound in $(p_e-p_0)/(\Sigma-p_0)$. The update uses a uniform lower bound for $-\Sigma'$ throughout the step. It rounds up to a multiple of $10^{-14}$. No numerical ODE error estimate enters this test.

### A stronger obstruction to shutting off and returning to full power

**For $P\le0.407$ no visible shutoff can be followed by visible full power.** Use the enlarged limit $P=0.407$. Suppose a ray sees shutoff at density $S_o$. The time needed to descend from the common initial state is at least $[\Sigma_*-p_0(S_o)]/P$. At shutoff the pressure gap $d=\Sigma-p_e$ is $D_o=D(S_o)$. Thereafter $D\le D_o$ and $\alpha\le1-d/D_o$. With $F=0.178375$ bounding $f$ we have
$$
 d'\ge-P-F+(F/D_o)d .
$$
Starting at $d=D_o$, even the equality solution takes $(D_o/F)\log(1+F/P)$ to reach zero. Thus a completed cycle requires
$$
 PT\ge\Sigma_*-p_0(S_o)+\kappa D(S_o),\qquad
 \kappa=\log(1+F/P)/(F/P).
$$
The right side is concave in $S_o$ since $p_0$ is convex. Also $0.05958<S_o<0.1027821520$ by the saturated lower density at the limiting label and the common initial state. At **both endpoints** the right side exceeds $PT$. The program checks this using $\log(1+q)>2(r+r^3/3)$ for $q=F/P$ and $r=q/(2+q)$. This is a necessary-rate bound. It does not claim that any larger rate immediately permits the cycle.

## Actual cost of the earlier receiver schedule

For the [finite exposure](../HDBLAST_LATE_RECEPTION_20261219/exposure.md) let $s=t(u_*)$, $t_1=3.671418026706$ and $c=0.988496907515444$. The fraction falls linearly from one to zero over the first half-unit after $s$, stays zero, then rises at two per unit time from $t_1-c/2$ to $t_1+(1-c)/2$. Each row evaluates the derivative from **inside the ramp**.

| Event | Wall age | Emitter age | $N$ | Drift | $DN\dot\alpha$ | $p_e'$ |
|---|---:|---:|---:|---:|---:|---:|
| Fall begins | 2.237743 | 0.504909 | 7.18971 | −0.17837 | −0.91110 | −1.08948 |
| Fall ends | 2.737743 | 0.566798 | 9.16561 | 0 | −1.11278 | −1.11278 |
| Rise begins | 3.177170 | 0.609733 | 11.47791 | 0 | 1.39351 | 1.39351 |
| Rise ends | 3.677170 | 0.648240 | 14.73828 | −0.16970 | 1.74408 | 1.57438 |

The largest absolute rate is the left limit at the end of the rise. Its value $1.57437641625$ is numerical. The location follows from bounds on the whole ramps.

### Locating the maximum

Use $H=-\dot z/z$. The [background estimates](../HDBLAST_CAUSAL_REPLY_20261218/order.md) give $x<1.844$ and $\mu+2xY<10$. Before $s$, $\mu>4.48$ and $\dot Y=-\dot\mu/(2x)$ imply $\mu+2BY>6.62$. Thus $H^2\ge17/64-z^2+6.62z^4>0.477^2$. From the [first-light radius](../HDBLAST_EMITTER_LAUNCH_20261218/launch.md) above 2.46674 and [reply radius](../HDBLAST_CAUSAL_REPLY_20261218/checks.md) below 7.47206707 we obtain $s<2.34$.

From $s$ onward, $0.133<z(s)<0.134$ and $(x-B)^2=17/64-z^2+(\mu+2xY)z^4$ give $0.497<H<0.516$ and $1.622<x<1.641$. Through the end of both ramps, $\int_s^t \alpha\,dt\le1/2$ and $\dot b/b=2e\alpha f z/x$ give $1.689<b<1.736$. Consequently
$$
 N_-(w)=\frac{1.622e^{0.497w}}{1.736(0.134)}\le N\le
 \frac{1.641e^{0.516w}}{1.689(0.133)}=N_+(w),\qquad w=t-s .
$$
Here the exponentials use the natural base. Also $0.057<D<0.064$ and $0.165<f<0.179$. On the fall $|p_e'|\le2(0.064)N_+(w)+0.179(1-2w)$. Using separate upper bounds on each term over $[0,1/4]$ and $[1/4,1/2]$ puts this below 1.31. At the end of the rise $p_e'\ge2(0.057)N_-(1.331)-0.179>1.36$.

To prove monotonicity on the rise, put $R=2DN$. Then
$$
 \dot R/R=H+\dot x/x-\alpha(f_\Sigma+4ef/b)/N .
$$
Since $\dot x>0$ and both $f,h$ decrease or stay constant, $p_e'=R-\alpha f[h+(1-h)\alpha]$ is strictly increasing if
$$
 HN>\alpha(f_\Sigma+4ef/b)+(3b/e)[h+2(1-h)\alpha] .
$$
The quantities $f_\Sigma+4ef/b$ and $3b/e$ are below 1.886 and 2.894, respectively, and $h>0.493$. Split $\alpha$ into $[0,0.75]$ and $[0.75,1]$. For each interval $[l,r]$ the code checks
$$
 0.497 N_-(1.331-(1-l)/2)>1.886r+2.894[2r-(2r-1)0.493] .
$$
The lower bound uses the earliest possible rising ramp over $0\le c\le1$. Its right side maximizes the bound first in $\alpha$ and then in $h$. The rise starts with positive derivative. During the dark interval pressure is constant, and full power elsewhere already obeys the much smaller saturated bound.

Run **python3 -I -B cost.py** with the standard library. The inequalities use rational arithmetic and the cited clock enclosures. For the table the code evolves the exact source law at integrated duty $\int\alpha\,du$, solves for the return age, and compares fourth-order Runge–Kutta steps of at most $1/256$ and $1/512$. A one-sided difference of pressure divided by the corresponding emitter-clock difference independently checks the final derivative. These numerical checks assume the fixed spherical pressure law, full absorption and a symmetric receiver. They give no microscopic mechanism for controlling the pressure.
