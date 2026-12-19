# A force constraint at the emitting shell

[Overview](README.md) · [Independent derivation](junction_check.md) · [Cooling calculation](cooling.md) · [Verifier](certificate.py) · [Weights](prices.csv)

**For the specified preparation task, a stationary emitter with only the outgoing thermal ports described below requires $\epsilon X^2>16{,}000$.** This is a one-sided exclusion. It is substantially stronger than the unconstrained local cooling estimate near 8,023. The extra condition comes from Einstein gravity at the surface. Losing energy in a beam is insufficient unless the beam also supplies the normal stress required by the junction.

The claim concerns a continuum port model with a fixed emitter radius, regular vacuum core, spherical symmetry, no incoming flux and no other exterior matter stress at the surface. The material and the kinematic model for the emitted gas are assumptions. **Duration, loss and storage targets are stipulated here.** Their motivation comes from a [radial exposure calculation](../HDBLAST_SOURCE_PRESSURE_20261219/material.md). Transport with tangential momentum could change all three targets for the same observation. This is a local obstruction, independent of how the outgoing matter subsequently propagates provided nothing returns to the source.

## Which stress does gravity require?

Use the [static source conventions](../HDBLAST_STATIC_EMITTER_20261218/source.md), $e=9/5$, $A_e=\sqrt{1+e^2}$, $b=A_e-2e\Sigma>0$ and $g=3A_e/e-e/A_e$. Write $u$ for proper time, $n$ for the normal toward increasing radius and $J=-T_{un}$ for the energy flux on the outer face in the orthonormal rest frame. The exterior may be time dependent. The jump of angular curvature is $-2\Sigma$, the jump of mixed temporal curvature is $6p_e+4\Sigma$. On the core side the corresponding curvatures are $A_e/e$ and $e/A_e$. The normal stress jump equals the contraction of the surface stress with the mean extrinsic curvature. The intrinsic energy equation has zero area work. Hence
$$
 \begin{aligned}
 T_{nn}&=-\Sigma(e/A_e+3p_e+2\Sigma)
         +3p_e(A_e/e-\Sigma)\\
        &=\Sigma(g-8\Sigma)-6bV/e,\qquad
 J=-\Sigma',\qquad p_e=\Sigma-2V .
 \end{aligned}
$$
The cosmological term is common to both sides. A [direct tensor calculation](junction_check.md) checks the result from a general local polar metric. This step uses no Vaidya assumption. For exclusively outgoing, massless kinetic radiation one has $T_{nn}=J-M_D$, where $M_D$ is the energy current weighted by $D=1-\cos\theta$. Only strictly radial rays have $D=0$.

For instance, at the end of the [relaxed solution](cooling_check.md) $J/J_*\simeq0.91360$ with shortfall about 1.015%, giving $T_{nn}/J_*\simeq0.9043$. The layer requires about **0.19457**. Agreement of the relaxed primal and dual calculations therefore leaves a large mechanical discrepancy.

## Conditions tested

Take the following decimals as exact inputs defining a test. Use model units per emitter area, the [local entropy balance](modes.md), and the [four-space continuum](cone.md). Start with $V=0$, $\Sigma_*=0.10278215185262488$, $U=\Sigma-V\ge0$, $V\ge0$, and $T/T_*=\sqrt{U/\Sigma_*}$. Use absolutely continuous energy histories. From this start require at some final time

* elapsed proper time at most $0.145090593$,
* emitted energy $q_f\le Q=0.024014565043684$,
* stored energy $V_f\ge V_0=0.03957850769/2$,
* integrated missing normal momentum $d_f\le 0.01 q_f$.

No upper rate on pressure changes is needed here. Put $y=\Sigma_*-U=q+V$ and $L=Q+V_0$. At fixed $y$, $0\le q\le\min(y,Q)$, $\Sigma=\Sigma_*-q$ and $V=y-q$. The required normal stress increases with $q$ because its derivative is $6A_e/e-g+4\Sigma-12V>0$ over this range. Denote its value at $q=\min(y,Q)$ by $G(y)$. It decreases with $y$, since below $Q$ the derivative is $16\Sigma-g<0$ and above $Q$ it is $-6b/e$. Thus $T_{nn}\le G(y)$ along every candidate.

## Excluding a range of thermal capacities

Suppose $\epsilon X^2\le16000$ where $\epsilon=NG_5T_*^3$, $X=RT_*$. Then the initial dimensionless hemispheric current $8\zeta(5)\epsilon X^2/(3\pi^2)$ is below $J_0=4484$. Use the fixed clock $d\tau=J_0\,du$. Fold the ratio of the actual starting capacity to $J_0$ into a transmission $0\le h\le1$. The [linear upper estimate](cone.md) for local entropy removal still applies. With $A=(1-y/\Sigma_*)^{5/2}$, normalized energy measure $dW$ and full-port entropy ratio $r(x)$, the equations become
$$
 q_\tau=A\int h\,dW,\quad d_\tau=A\int hD\,dW,\quad
 y_\tau\le A\int hr\,dW,\quad
 q_\tau-d_\tau\le G(y)/J_0 .
$$

Choose any piecewise constant prices $0<w<1$, $0\le m<1$ satisfying
$$
 A(y)\int [wr-0.82-m-(18-m)D]_+\,dW
   +m G(y)/J_0 \le H=13\times10^{-6}.
$$
Indeed, adding back $m(q_\tau-d_\tau)$ to the integral with transmission gives
$$
 H\ge w(y)y_\tau-q_\tau+18(0.01 q_\tau-d_\tau).
$$
The [table](prices.csv) contains 512 pairs $(w,m)$ on equal cells of $[0,L]$. Continue the last pair for $y>L$. Both $A$ and $G$ decrease, so evaluating each left endpoint suffices. The prices are simply witnesses. No optimality of the table is needed.

Integration works even with reheating, using the continuous piecewise linear primitive of $w$. On time sets where the state stays at a breakpoint its derivative vanishes almost everywhere. Since $w\le1$ and $y_f\ge q_f+V_0$, any price integral missing between $y_f$ and $L$ is at most $Q-q_f$. The integrated deficit term is nonnegative. Thus
$$
 \tau_f\ \ge\ \frac{\int_0^L w(y)\,dy-Q}{H}
 \ >\ 678.28,\qquad
 \tau_f\ \le\ 4484(0.145090593)<650.59 .
$$
This contradiction proves the conditional exclusion. The chosen constants leave slack. We make no claim that 16,000 is the largest excluded value.

## Checking the inequalities without an ODE solver

Run **python3 -IB certificate.py** with the standard library. The script treats the table as input and checks each inequality from above. The searches used to choose weights are irrelevant to the proof.

1. Write $v=\sin\theta$, $D=1-\sqrt{1-v^2}\ge v^2/2$, $Z=wr-0.82-m$. Integrating the positive part against $3v^2dv$ and extending the quadratic bound past $v=1$ gives at most $\tfrac25 [2/(18-m)]^{3/2}[Z]_+^{5/2}$.
2. Use the frequency measure $x^4 dx/[(e^x-1)24\zeta(5)]$. For $x\ge4$, $r(x)<1+1/x\le1.25$ by $\log(1+t)<t$. The table satisfies $0.82+m>1.25w$. From $1/512$ to 4 take cells of width $1/512$. In each cell $[u,v]$ bound $r$ by $r(u)$ and $x/(e^x-1)$ by its value at $u$, then integrate $x^3$ exactly.
3. For $0<x<z=1/512$, use $1-e^{-x}\ge xe^{-x}$ and $(e^x-1)/x\le e^z<1.01$. Thus $r\le1+1.01(x+\log512+\log(z/x))<10z/x$ by $\log512<7$ and $\log(z/x)\le z/x$. This part of the unnormalized integral of $[Z]_+^{5/2}$ is below $2000z^4/3$, using $10^{5/2}<1000$.
4. The script uses rational arithmetic and integer square roots with upward rounding. At the exact dyadic endpoints it brackets correctly rounded Decimal exponentials by both neighbors and rounds the logarithm upward with its next neighbor. Positive sums use a $10^{-12}$ grid for upper rounding of individual factors. A partial sum and integral remainder bracket $\zeta(5)$, and Machin's formula with alternating remainders gives a lower bound for $\pi$. The assertions use exact rational comparisons. Printed decimals summarize the bounds.

The rounding bounds apply to this independent local inequality. The radial calculation motivating the inputs and the continuum approximation retain their own uncertainties. Additional matter at the surface, a moving source, feedback from returning rays, other channels, chemical potentials or a different thermal law require a new test.
