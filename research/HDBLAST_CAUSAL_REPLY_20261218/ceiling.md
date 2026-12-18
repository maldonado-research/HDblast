# How much can reach the receiver over its entire future?

[Overview](README.md) · [Causal ordering](order.md) · [Reproduction](checks.md)

In the fixed-source family, **maximum allowed power from launch uniquely maximizes the lifetime comoving radiation yield** at each admissible radius. With distinct initial radii its sharp supremum satisfies

$$
 2.18185118263 < \sup_{e<2}Y_\infty < 2.18185118266 .
$$

This is between 87.771668556% and 87.771668558% of the [unrestricted timing bound](../HDBLAST_SHELL_TIMING_20261218/timing.md) $4/(9/8+\sqrt{15}/8)$ for the same initial mass. That comparison allows unbounded peak power. The fraction compares two yields, each defined by $Y=a^4R$. The local receiver density $R$ tends to zero in both cases.

## The last usable emission

Adopt the units, expanding solution, common start and outward flux of the [ordering proof](order.md). The emitting layer surrounds pure AdS. With $A=\sqrt{1+e^2}$ and $D=\sqrt{A^2-\mu/e^2}$, the [source junction](../HDBLAST_STATIC_EMITTER_20261218/source.md) gives

$$
 E_e=e^3\Sigma=\frac{e^2}2(A-D),\qquad
 0\le\mathcal P=-\mu_u\le L_e(\mu)=2eD^2(A-D)(4D-2A+1/A).
$$

Here $E_e$ is proper energy per unit solid angle on **one** static source. $\mu$ is the mass parameter in that copy of the gap. The comoving yield counts absorption from both copies through $dY=-d\mu/(2x)$. These three quantities need different conversions.

The receiver has infinite proper future but finite retarded-time endpoint $u_\infty$. An outgoing ray with exactly this label has no finite reception. Values below are limits from the contributing side, with $\Delta u=u_\infty-d(e)$. The [interval checks](bounds.py) give the following rounded values at saturation.

| Initial emitter radius | $\Delta u$ | $\mu_\infty$ | $E_e(u_\infty)/E_e(d)$ | $Y_\infty$ |
|---|---:|---:|---:|---:|
| 1.8 | 0.496128 | 2.712938 | 0.29447545 | 1.62516429 |
| $2^-$ | 0.587001 | 0.788834 | 0.08837153 | 2.18185118 |

For a given $e$, full power gives the least $\mu$ at each common $u$ and the latest endpoint. Since its mass decreases, this also minimizes the mass at the endpoint, and hence the proper energy remaining there. At 1.8 at least **29.4475%** of the original proper energy therefore remains when the opportunity to influence the receiver closes. It may be radiated later. The two rows have different initial proper energies. The second row is a formal limit, with no claim here of a uniform optimum for the proper fraction over radii.

## Why full power still wins at infinity

The [finite-radius optimization](../HDBLAST_EMITTER_LAUNCH_20261218/radii.md) used an upper bound on exposure time that no longer applies. Simply minimizing the final mass would also be insufficient since the weight $1/(2x)$ varies. The new ingredient is a uniform lower bound on mass. Continue schedules for comparison and take the saturated limit $e\uparrow2$. Its mass is no larger at any common time and its receiver deadline is no earlier than for any smaller emitter. Thus at every contributing event

$$
 \mu(u)\ge\mu_{2,\mathrm{full}}(u)\ge\mu_{2,\mathrm{full}}(u_{\infty,2,\mathrm{full}})>.788 .
$$

The first inequality follows from the cap and common start, the second from [deadline ordering](order.md), and the last from interval integration of a single limiting trajectory. This argument uses no yield optimization.

Write $s=1/2-z$, $s_f=1/2$, $s_e=1/2-z_1$, $C=1/(xH)$ and $w=1/(2x)$. Primes here mean $d/ds$. For a fixed $e>e_{\rm DEC}$ let $L=L_e(\mu)$, $L_f=L(s_f)$ and $L_{\max}=\max_{[s_e,s_f]}L$. The [cap estimates](../HDBLAST_EMITTER_LAUNCH_20261218/radii.md) give $L_{\max}<18.1$ and $L_e/\mu$ decreasing in mass. If $\mu_f\ge1.4$ then $L_f/L_{\max}\ge1.4/8$. Below 1.4 the cap increases with mass as well as radius, so $L_f>L_{1.635}(.72)>3.24$. This auxiliary small-mass evaluation requires no admissible launch at 1.635. In both cases $L_f/L_{\max}>.174$.

For $W=x-B$ put $Q=2(\delta-W^2)-z^2$. As in the finite-radius proof,

$$
 W'=\frac{Q}{zH}=\frac{z-2(\mu+2xY)z^3}{H},\qquad
 Q'+4WQ/(zH)=2z .
$$

Hence $w$ can first increase and then decrease, with at most one turn. Apply the sign argument on $z>0$ and extend by continuity, since $W'=O(z)$. From $1.588<x<1.844$, $.271<w<.317$. Its total variation is below .092 and its positive variation below .046.

Let $\alpha=\mathcal P/L\in[0,1]$ be measurable and set $\xi=\int_\mu^8 dm/L_e(m)$. Then $\xi'=\alpha C$ and $Y'=\alpha CLw$. Use [the adjoint calculation](../HDBLAST_STATIC_EMITTER_20261218/optimum.md) with terminal values $(\lambda_\xi,\lambda_Y)=(0,1)$. With $S=\lambda_\xi+Lw\lambda_Y$ and $j=\alpha CLwz^4/H$ it gives

$$
 \delta Y_f=\int_{s_e}^{s_f}CS\,\delta\alpha\,ds,\quad
 S'=-jS+Lw'\lambda_Y,\quad
 \lambda_Y'=j\lambda_Y+\alpha z^4S/H^3,\quad S_f=L_fw_f .
$$

The state coefficients are regular up to $z=0$ for each fixed admissible emitter. With $I=\exp(\int_{s_e}^s j\,ds)$, use $H>.463$ and $\int_0^{1/2}(1/2-s)^4ds=1/160$ to get $1\le I<1.13$ and $\int z^4/H^3\,ds<.066$. Integrating $IS$ and $\lambda_Y/I$ backward gives

$$
 \|S\|_\infty\le1.13(18.1)(.317+.092\|\lambda_Y\|_\infty),\qquad
 \|\lambda_Y\|_\infty\le1+.066\|S\|_\infty.
$$

So $\|S\|_\infty<10$ and $\lambda_Y/I\ge1/1.13-.066(10)>0$. After a hypothetical last zero of $S$ the backward integral also gives $\lambda_Y\le1$. At that zero one would have

$$
 IS\ge I_f(L_fw_f-.046L_{\max})> I_fL_{\max}(.174\cdot.271-.046)>0,
$$

a contradiction. Interpolating toward $\alpha=1$ therefore increases the yield strictly unless already saturated almost everywhere on the contributing interval. Later emissions are immaterial.

A larger emitter can wait and reproduce any smaller emitter's history at lower fractional power, since its cap is higher and launch earlier. Saturation then strictly improves the yield. Continuity in the original variables up to $e=2$ gives the stated strict supremum.

## A design constraint at finite radius

Suppose the emitter radius alone must exclude **every** first-light round trip through receiver radius 6 for every allowed schedule, counting an arrival exactly at 6. This means $e<e_{\rm full}(6)$. The finite-radius optimization increases strictly up to this open boundary. Evaluating its two certified bracket endpoints gives

$$
 1.0415891505<\sup_{e<e_{\rm full}(6)}Y(6)<1.0415891507 .
$$

This condition is stronger than choosing a particular delayed schedule that happens to miss at a larger radius. That constrained optimization remains open.
