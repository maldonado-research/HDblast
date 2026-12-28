# The initial expansion separates two nearly matched histories

[Exact bounds for the calibration](onset.py) · [Previous angular equations](../HDBLAST_ANGULAR_RESPONSE_20261228/model.md)

Consider the two degree-five preparations with coefficients, reflection amplitudes and angles
$$
 (\kappa,\eta,\epsilon)_A=(0,0.00175,3.16\times10^{-9}),\qquad
 (\kappa,\eta,\epsilon)_B=(200,0.05,10^{-12}).
$$
Even if a receiver erases all the differences in **normalized radiation density**, it cannot make these two **expansion histories** identical near launch within the stated receiver family. The distinguishing term is cubic and extremely small. This is a local statement about regular model solutions, without any assertion that the expansion is measurable.

## An invariant of the launch

Write $T=9/8$, $R_0=2$, $m_0=8$, and let $t$ be receiver proper age. The reference expansion in vacuum at the **same radius** is
$$
 k_v(R)=\sqrt{T^2-1-R^{-2}+m_0/R^4},\qquad k_0=k_v(R_0)=\sqrt{33}/8.
$$
Assume the two faces have identical stresses. Per face write $A,B$ for area-normalized incoming and reflected characteristic vectors. Assume an initially empty receiver, a finite-rate filter $\dot X=-\gamma X+\sqrt{2\gamma} A$, $B=\eta(A-\sqrt{2\gamma}X)$, and a pressureless reserve that receives some or all of the dissipated power. Let $\delta$ include both the filter energy and reserve energy per area. The release rate may be capped. We require nonnegative radiation and stored energies with $p_{\rm matter}=\rho/3$ and zero initial scalar field.

If $A=a t^p+o(t^p)$ with $p\ge0$ and $a\ne0$, then
$$
 k_v(R(t))-k(t)=\frac{2(1+\eta^2)|a|^2}{(2p+1)R_0^3}\,t^{2p+1}+o(t^{2p+1}).
$$
In particular the initial difference depends on the sum of the incident and reflected powers, whereas the net power depends on their difference.

To prove this, $X=O(t^{p+1})$ by causal integration. Thus $B=\eta a t^p+o(t^p)$ and $\dot\phi=(A+B)/R^{3/2}$ gives $\phi=O(t^{p+1})$ for the field at the receiver. Write $D_\Omega=\sum_j\nu_j|\phi_j|^2$. The normal stress and energy current obey
$$
 P=(|A|^2+|B|^2)/R^3-D_\Omega/(2R^2),\qquad J=(|A|^2-|B|^2)/R^3.
$$
The integrated energy balance and positivity give $\rho+\delta=O(t^{2p+1})$. With $\sigma=T+\rho+\delta$, use
$$
 k^2=\sigma^2-1-R^{-2}+m/R^4,\quad
 \dot\sigma=2J-k(4\rho+3\delta),\quad \dot m=-4R^4(\sigma J+kP).
$$
Subtracting the evolving constraint from the vacuum one, differentiating and eliminating $m$ gives the exact identity
$$
 \frac{d}{dt}(k_v^2-k^2)+4k(k_v^2-k^2)=
 2k\left[2P+2\rho^2+\delta(3\rho+\delta-T)\right].
$$
The terms in $J$ cancel. The leading term on the right is $4k_0(1+\eta^2)|a|^2t^{2p}/R_0^3$. Integration and division by $k_v+k$ prove the result. The identity holds for all times on this branch, including when memory returns energy to the field. An initially charged or stressed store, direct storage pressure at leading order, a changed instantaneous reflection, unequal faces or an independent incoming disturbance can change the conclusion.

## The first incoming coefficient in the prepared model

Assume a regular one-sided characteristic launch from zero bulk data. With source proper age $u$, the traces and first radial derivatives at the resting source start at zero. The scalar wave equation gives $d(\phi_r|_s)/du=0$ initially. The source acceleration is finite. Its unit pattern has coefficient vector $n=(\cos\epsilon,\sin\epsilon)$ in degrees seven and five. At the initial clock value the fitted displacement and force vanish. Thus the leading outgoing trace velocity is
$$
 v=u\,n\otimes \chi'_0[B_\chi(0)+\kappa D_\chi(0)]+o(u)
$$
where $B_\chi,D_\chi$ denote derivatives of the fitted source functions, distinct from the reflected characteristic. The term in $\kappa$ comes from differentiating the fitted displacement at fixed zero trace.

Indeed the outward characteristic $G=r^{3/2}(2\phi_u-H\phi_r)$ obeys
$$
 \partial_r G=(3rH\phi_r/2-a_{\rm metric}\nu\phi)/\sqrt r,\quad
 G_s=s^{3/2}(2v-(b+s')\phi_r|_s).
$$
The first-order bulk correction to $G$ vanishes. Specifically, away from the returning front, $\phi_r=O(u^2)$ by the transport equation with zero data and $\phi_u=O(u)$. The incoming disturbance from the receiver occupies width $O(u)$ on a slice and can have $\phi_r=O(u)$ there. Either contribution to the radial integral is $O(u^2)$. This uses bounded characteristic speeds, bounded coefficients and piecewise regular traces up to the launch corner. It does not assume a smooth derivative across the reflected front.

With $e=1.8$, $b_0=\sqrt{1+e^2-8/e^2}$ and $C_0=R_0(T+k_0)/b_0$, the relations $t=C_0u+o(u)$ and $A=G_R/(2C)$ give $p=1$ and
$$
 |a|^2=\frac{e^3(\chi'_0)^2}{C_0^4}|B_\chi(0)+\kappa D_\chi(0)|^2,\qquad
 (\chi'_0)^2=2\left[\frac{\sqrt{1+e^2}-b_0}{2e}-V(0)-G_0(1-28\sin^2\epsilon/63)\right].
$$
Here $G_0=3\times10^{-6}$. The resulting cubic coefficient $K=(1+\eta^2)|a|^2/12$ obeys

| Model | Lower bound | Upper bound |
|---|---:|---:|
| A | 0.3870219872 | 0.3870219873 |
| B | 0.3876747108 | 0.3876747109 |

At a common $R$ the limit of $(k_v^2-k^2)/(R-2)^3$ is $K/(4k_0^2)$. Matching B's cubic coefficient with A's preparation would require $|\eta_A|\simeq0.04110469907$. This necessary condition is insufficient to match the later histories.

Run `python3 -IB onset.py`. The bounds refer to the decimal values in the [stored material table](../HDBLAST_AUTONOMOUS_SOURCE_20261228/material.csv) and its exact not-a-knot cubic spline. The check eliminates the endpoint second derivatives, proposes a floating solution and bounds its error by the exact rational infinity norm of the residual divided by the minimum row diagonal dominance gap. This bound follows by using a component of maximum absolute error in the matrix equation. Rational square-root brackets and $0\le\sin^2\epsilon\le\epsilon^2$ enclose the other factors. This verifies the coefficient calculation conditional on the local expansion. It does not certify existence of a global solution.

The spline gives a small nonzero $D_\chi(0)$ even though the intended displacement starts quadratically. This shifts the necessary matching amplitude. Imposing exactly zero initial displacement slope would remove that contribution and move the required amplitude close to 0.05. The quoted digits characterize the calibration only. Neither case makes the original 0.00175 and 0.05 preparations coincide at onset.

## A separate charge and stress check

For the two rotating copies let $q=R^{3/2}\sum_j\phi_j\times(A_j-B_j)$ be the received rotation current per solid angle on one face. Define $G_\Omega=D_\Omega/(2R^2)$, $L=P+G_\Omega$ and $\nu_{\min}=35$. Then at every time
$$
 L\ge|J|,\qquad
 q^2\le \frac{2R^8G_\Omega}{\nu_{\min}}\left(L+\sqrt{L^2-J^2}\right).
$$
Indeed $|\phi|^2\le2R^2G_\Omega/\nu_{\min}$ and $|A-B|^2\le(|A|+|B|)^2=R^3(L+\sqrt{L^2-J^2})$. Cauchy gives the displayed bound. It is sharp as a local algebraic inequality if a single lowest-degree field is perpendicular in copy space to antiparallel characteristics. Use 24 in place of 35 for a degree-four partner. The bound applies before any opposite-charge cancellation between faces. It supplies no microscopic charge carrier.

## Numerical cross-check

Run `OPENBLAS_NUM_THREADS=1 python3 -IB onset_numeric.py`. Using [the moving-shell solver](delay.py) at 160, 320 and 640 cells, compare instant absorption of the usable power with a memory rate of 15, full diversion into the reserve, release rate 3 and cap parameter 0.5. At the first four, five or six positive source ages spaced by 0.00025, form the expansion deficit divided by the **receiver** age cubed and extrapolate to zero using interpolating polynomials. Use both the separately integrated acceleration equation and the algebraic constraint in the same run.

The temporal estimates agree with the coefficient to within 0.00002 in these runs. The algebraic estimates are less reliable. For example, the 320-cell constraint in B can miss by almost 0.0004. The nearby reflected front is poorly resolved at the earliest samples and dividing a small difference by age cubed amplifies errors. Coarser age sampling at 0.001 also gave biases over 0.0001 in B. Neither extrapolation is an error certificate. The expansion difference is much smaller than the coefficient difference, about $6.5\times 10^{-13}$ at age 0.001 at leading order.

## Can a different reflection amplitude hide the expansion difference?

There is a second coefficient available **if total uptake is independently known**. For the prepared $p=1$ launches, define
$$
 K=\lim_{t\downarrow0}(k_v-k)/t^3,\quad
 S=\lim_{t\downarrow0}(\rho+\delta)/t^3,\quad C_a=|a|^2/12 .
$$
The conservation equation for $\dot\sigma$ gives $S=C_a(1-\eta^2)$ since the expansion work term is one order higher than the flux. Together with $K=C_a(1+\eta^2)$ this gives
$$
 C_a=(K+S)/2,\qquad \eta^2=(K-S)/(K+S),\qquad 0\le S\le K.
$$
Thus a negative $S$ or $S>K$ would reject this passive launch model in its stated units and regime. This test recovers neither the sign of $\eta$ nor an entire response function.

For two preparations use $\Delta$ for A minus B. The algebraic identity $\max(|x+y|,|x-y|)=|x|+|y|$ implies
$$
 \max(|\Delta K|,|\Delta S|)=|\Delta C_a|+|\Delta(C_a\eta^2)|\ge|\Delta C_a|.
$$
This uses unweighted coefficients in AdS units. For fixed B the bound is attained here at $|\eta_A|=|\eta_B|\sqrt{C_{a,B}/C_{a,A}}\simeq0.04997978635$. If $\Delta K=0$ is required instead, $\Delta S=2\Delta C_a$. The rational check gives $0.00031286094<\Delta C_a<0.00031286095$, so no tuning of reflection can make **both coefficients** match for this calibration. In 12 numerical launch tests the six-point extrapolation of total uptake differs from its predicted coefficient by less than $2.3\times10^{-6}$.

There are two important limitations.

1. This gap depends on the small spline displacement slope above. With the intended zero slope, most of the gap disappears. Any remaining clock adjustment due to the specified seeds is extremely small. The bound cannot be transferred to another calibration.
2. Total uptake includes hidden energy. One could infer it from the positive junction root with independently measured bulk mass and expansion, or from a calibrated matter measurement. Radiation alone only gives $(1-f)S$ at cubic order for a fixed fraction and a finite release rate because $W=O(t^4)$ and $hY=O(t^3)$. If $f=1$ and there is no ceiling, the leading radiation coefficient at order four is $hS/4$. With the fitted ceiling and full routing even this term vanishes. The measurement needed to use the bound may therefore be inaccessible.
