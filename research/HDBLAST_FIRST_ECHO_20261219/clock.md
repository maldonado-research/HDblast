# Which part of the wall's history can affect further emission?

[Overview](README.md) · [Numerical clock](clock.py) · [Interval checks](clock_bounds.py) · [Earlier comparison theorem](../HDBLAST_CAUSAL_REPLY_20261218/order.md)

**The wall has about 0.32153 units of proper time to send information that can affect an emitter response it receives.** Time here starts at first light. The wall itself has infinite proper future. This cutoff concerns the saturated spherical background at emitter radius $e=1.8$, with anti-de Sitter length one. The wall can keep sending signals later, but even an immediate radial reply to those signals would miss it.

## First arrival and last useful departure

Use the emitter's proper time $u$ since launch as the label on each outgoing ray. At the wall the same label identifies that ray's arrival. Write $V(d)$ for the earliest time a signal sent inward from wall label $d$ can reach the emitter. The first outward answer can then reach the wall at label $V(d)$, provided this label is below the limiting value $u_\infty$. All speeds here are background characteristic speeds, as used for the linear perturbation equations.

| Event | Enclosure in emitter labels |
|---|---:|
| First possible return $V(0)$ | $(0.5049094069,0.5049094071)$ |
| Last wall input available at the emitter by $u=0.65$, $V^{-1}(0.65)$ | $(0.0494316890,0.0494316892)$ |
| Limiting wall departure $d_*=V^{-1}(u_\infty)$ | $(0.0985776947,0.0985776949)$ |
| Limiting outgoing label $u_\infty$ | $(0.7891000300,0.7891000303)$ |

At $u=0.65$ the outgoing ray reaches radius 15.45262 at wall age 3.67142. The emitter at that time has access only to wall history through radius 2.68789 and age 0.15777. For the entire future of the wall the limiting departure radius lies in $(2.92470936,2.92470937)$ and the corresponding age in $(0.32153261,0.32153262)$. The strict condition for a finite reception is $d<d_*$. Equality costs infinite wall time.

Consider the [comoving radiation yield](../HDBLAST_CAUSAL_REPLY_20261218/ceiling.md) $Y=a^4\mathscr R$, where $a$ is receiver radius and $\mathscr R$ is deposited radiation density. At $d_*$, $Y/Y_\infty$ is between 0.11405871 and 0.11405872. By the earliest possible answer $V(0)$, it is between 0.66488137 and 0.66488138. These are fractions of the **background yield**. They measure timing only. They give neither the size of a perturbation nor an energy transfer efficiency.

## Derivation

In the [stationary discharge](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md), $A=\sqrt{1+e^2}$, $g=3A/e-e/A$, $j=g-8\Sigma$, $b=A-2e\Sigma$ and $\mu=e^2(A^2-b^2)$. Use primes for $u$ derivatives. Then
$$
 \Sigma'=-j\Sigma,\qquad \Sigma(0)=\frac{A-\sqrt{A^2-8/e^2}}{2e},\qquad
 \frac{dU}{du}=\frac1b,
$$
where $U$ is the retarded Vaidya coordinate in the earlier comparison. Define $F(y,u)=1+y^2-\mu(u)y^4$, $z=1/a$, $\sigma=9/8+Yz^4$, $H=\sqrt{\sigma^2-F(z,u)}$ and $x=\sigma+H$. In this note $H$ is the wall expansion rate and $x$ is a background combination. The [receiver equations](../HDBLAST_CAUSAL_REPLY_20261218/order.md) become
$$
 z'=-xH/b,\qquad Y'=2e^3 b\Sigma j/x,\qquad \tau'=x/(zb).
$$
First light has $z(0)\simeq0.40539201703575862$, $Y(0)=\tau(0)=0$. The regular equations for $(z,Y)$ reach $z=0$ at $u_\infty$ with $z'<0$. Since $d\tau=-dz/(Hz)$ and $H\to\sqrt{17/64}$, proper time diverges there.

An inward radial null ray has inverse radius $y$ satisfying
$$
 y'=f(y,u)=F(y,u)/(2b),\qquad y(d)=z(d),\qquad y(V(d))=1/e.
$$
No future causal path can beat this ray in the given gap metric. For $0\le y\le1/e$, $F\ge\min(1,1+1/e^2-8/e^4)>0$. Differentiation with respect to the moving initial time gives
$$
 V'(d)=\frac{f(z(d),d)-z'(d)}{f(1/e,V(d))}
 \exp\!\left[\int_d^{V(d)} f_y(y(u),u)\,du\right]>0 .
$$
Thus each accessible label has a unique inverse. Since $V(0)<u_\infty$ and $V(d)>u_\infty$ for $d$ sufficiently close to $u_\infty$, there is one cutoff $d_*$. Taylor expansion for an immediate reply gives
$$
 a(V(d))=\frac{K}{d_*-d}+O(1),\qquad K=\frac{-1}{z'(u_\infty)V'(d_*)},\qquad
 \tau(V(d))=-\frac{\log(d_*-d)}{\sqrt{17/64}}+O(1).
$$
Numerically $V'(d_*)\simeq2.80486009$ and $K\simeq0.77788935$. At separations $10^{-3}$ and $10^{-5}$, the scaled radius $(d_*-d)a(V(d))$ is 0.777537 and 0.777886 respectively.

## Why a second complete circuit is impossible

At $e=1.8$ this exclusion also applies to **every allowed static power schedule** of the [comparison theorem](../HDBLAST_CAUSAL_REPLY_20261218/order.md), starting with first reception on the common launch slice. Use $U$ for this argument. The wall has $-dz/dU=xH>1.588\cdot0.463$. Its remaining coordinate time from inverse radius $z_d$ is less than $z_d/(1.588\cdot0.463)$. Meanwhile the inward speed $dy/dU\le(1+1/e^2)/2$ until the emitter. For a round trip, even with instantaneous response, it is necessary that
$$
 1/e-z_d < \frac{1+1/e^2}{2}\frac{z_d}{1.588\cdot0.463},
 \qquad
 a_d< e\left(1+\frac{1+1/e^2}{2\cdot1.588\cdot0.463}\right)<3.40189 .
$$
The [earliest possible answer across schedules](../HDBLAST_CAUSAL_REPLY_20261218/checks.md) reaches the wall at $a>7.47206705$. By then another complete wall–emitter–wall circuit is impossible. Many separate signals sent early enough can still receive answers. Scattering within the gap, forces local to the wall and finite changes of the assumed spacetime are outside this argument.

## Examples from wall tides

Take the numerical reversal labels of the intrinsic electric Weyl tide $\mathcal E_4$ in the [receiver study](../HDBLAST_RECEIVER_TIDES_20261219/cases.csv). The following arrival estimates assume that the same outgoing background continues near the emitter after $u_\infty$.

| Wall event | $d$ | Earliest emitter arrival $V(d)$ |
|---|---:|---:|
| Degree 2, fluid, source rate 4 | 0.274827282 | 1.286033 |
| Degree 2, gas, unit source rate, $\Gamma=3$ | 0.310512369 | 1.389264 |
| Degree 2, gas, unit source rate, $\Gamma=0$ | 0.312236860 | 1.394282 |
| Degree 2, fluid, unit source rate | 0.313265230 | 1.397276 |
| Degree 4, fluid, unit source rate | 0.341034743 | 1.478469 |
| Wall reaches radius 6 | 0.436969435 | 1.763782 |

All of these events are too late to influence subsequent emission that the wall can receive. The much earlier response of the wall material can matter. Under the same continuation the earliest second inward arrival $V(V(0))$ is about 1.969289, and $V(d)$ tends to 2.831957 as $d\uparrow u_\infty$. The exclusion of further complete circuits needs no continuation past $u_\infty$.

## Reproduction

Run from this study with Python 3.12 or later, standard library, assertions enabled.

    python3 -I -B clock.py
    python3 -I -B clock_bounds.py

The first calculation uses the exact discharge $\Sigma=g/[8+(g/\Sigma(0)-8)\exp(gu)]$ and fourth-order Runge–Kutta steps of $1/1024$ and $1/2048$. It traces rays backwards to find departures and forwards to check them, bisecting the final step. The derivative uses the variational equation above. Refinement changed the quoted event labels by less than $10^{-10}$. The numerical estimates and the input reversal labels carry no interval guarantee.

The second calculation independently evolves $\Sigma$ with the other variables. Keep the sibling studies HDBLAST_CAUSAL_REPLY_20261218, HDBLAST_EMITTER_LAUNCH_20261218 and HDBLAST_STATIC_EMITTER_20261218 in place for the [outward-rounded arithmetic and first-light enclosure](../HDBLAST_CAUSAL_REPLY_20261218/checks.md). At steps of at most 0.01, it checks that speed bounds $(1,2,6,7)$ for $(\Sigma,z,Y,\tau)$ or $(1,1)$ for $(\Sigma,y)$ hold throughout the corresponding trial box about the incoming state. This excludes a first exit. The degree-nine series at the incoming state plus the degree-ten remainder enclosed over that box bounds the endpoint. The proper clock is dropped before the singular limit. Opposite signs of $z$ and of the ray residual $y-1/e$ bound the events in the first table, with formal continuation only to test signs. Monotonicity of $a,\tau,Y$ gives the stated limiting radius, age and yield enclosures.
