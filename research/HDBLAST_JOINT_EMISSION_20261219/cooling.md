# A minimum preparation time with a cooling source

[Overview](README.md) · [Angular selection](cone.md) · [Fixed-temperature bound](aggregate.md) · [Calculation](cooling.py) · [Independent check](cooling_check.md)

Can a large thermal surface send enough entropy away, keep enough energy in an internal store and still deliver almost radial momentum? Cooling matters twice. It lowers the energy available in a given band, and it reduces the number of thermally populated directions at a fixed physical radius. The ideal continuum power scales as $T^5$.

For the [illustrative preparation targets](aggregate.md), including cooling raises the necessary $\epsilon X^2$ from about **4,237 to 8,023**. We give a time bound for *every* allowed history and a filter schedule that matches it numerically in a local relaxation. This test uses three targets imported from a radial model. It intentionally leaves the junction dynamics and pressure rate free. The new schedule would have to pass those additional tests in a spacetime that transports oblique radiation.

## Problem and normalization

Use the [local entropy rule](modes.md) for passive, independent thermal ports, vacuum outside, no extra currents, and an ideal cyclic mechanism that can use the entire entropy allowance. The source starts with thermal density $U_*=\Sigma_*\simeq0.10278215$ and empty energy store $V$. Measure time by $d\tau=J_{\rm all}(T_*)du$, with $u$ proper age in model units. Write $q$ for cumulative energy lost per area and $y=\Sigma_*-U=q+V$ for energy removed from the thermal component. Use $V\ge0$, $U\ge0$ and $T/T_*=\sqrt{U/\Sigma_*}$. The available power relative to its initial value is
$$
 A(y)=(1-y/\Sigma_*)^{5/2}.
$$
Use the normalized hemispheric power measure $dW$, port entropy ratio $r(x)>1$ and normal momentum shortfall $D=1-\cos\theta$ of the [continuum calculation](cone.md). At each time take transmission $0\le h(x,\theta)\le1$ and define
$$
 (F,S,M)=\int h(1,r,D)\,dW .
$$
Here $S$ is a normalized upper allowance for thermal energy removal. By the entropy inequality at the source, and writing $d$ for cumulative missing normal momentum in energy units,
$$
 \frac{dq}{d\tau}=AF,\qquad
 \frac{dy}{d\tau}\le AS,\qquad
 \frac{dd}{d\tau}=AM.
$$
The upper allowance is sharp at the level of local entropy accounting for a port that is fully open or closed. Turning this into a physical conversion law would require additional microscopic dynamics.

Minimize $\tau_f$ over absolutely continuous histories with
$$
 q_f\le Q=0.024014565043684,\qquad V_f\ge V_0=0.03957850769/2,\qquad d_f\le\delta q_f,\qquad\delta=0.01 .
$$
These rounded targets define the local problem. The final time can be a chosen time of peak storage. Only the **integrated** deficit is capped. Define $L=Q+V_0<\Sigma_*$.

## A bound independent of the path

Choose nonnegative constants $a,b$. At each $0\le y\le L$ define $p(y)>0$ by
$$
 A(y)\int [p(y)r-a+b(\delta-D)]_+\,dW=1 .
$$
Use choices for which the left side at zero price is below one and $p(L)<a$. The positive part has finite integral since $r$ is integrable. As a function of price this integral is continuous, strictly increasing once positive and unbounded, so the solution exists, is unique and increases with $y$. Extend $p$ as the constant $p(L)$ above $L$. The left side then stays at most one.

Since a transmission cannot improve on selecting the positive part, every admissible path satisfies
$$
 1\ge p(y)\frac{dy}{d\tau}-a\frac{dq}{d\tau}
             + b\left(\delta\frac{dq}{d\tau}-\frac{dd}{d\tau}\right).
$$
Integration gives
$$
 \tau_f \ \ge\ \int_0^{y_f}p(y)\,dy-a q_f+b(\delta q_f-d_f)
 \ \ge\ \boxed{\int_0^L p(y)\,dy-aQ}.
$$
The chain rule for an antiderivative of $p$ holds even with temporary reheating. For the second inequality, $y_f\ge q_f+V_0$, so any missing price integral is at most $p(L)(Q-q_f)$. The term $a(Q-q_f)$ covers it. This proof uses no pointwise assumption on the deficit and no monotonicity of $V$ along a competing path.

## How to meet the bound in the relaxation

At state $y$ pass precisely the modes with $p(y)r>a+b(D-\delta)$. Use equality in thermal removal, so $dy/d\tau=AS>0$. Since $S>F$, storage increases. Stop at $L$. If
$$
 \int_0^L \frac{F}{S}\,dy=Q,\qquad
 \int_0^L \frac{M}{S}\,dy=\delta Q ,
$$
the terminal conditions hold with equality, and every inequality in the time bound is saturated. These are sufficient conditions for optimality, independent of how the multipliers were found.

To solve them let $w=p/a$, $B=b/a$ and
$$
 H(w)=\int [w r-1+B(\delta-D)]_+\,dW .
$$
The switching set has zero measure, so $H'=S$. Then $1/a=H(w_0)$ at the initial price and
$$
 U=\Sigma_*[H(w_0)/H(w)]^{2/5},\qquad
 \frac{dy}{dw}=\frac{2US}{5H(w)} .
$$
Solve the two integral conditions and $U(w_1)=\Sigma_*-L$ for $w_0,w_1,B$. The [price calculation](cooling.py) integrates frequency at fixed angle and uses $w$ as the outer variable. The [second calculation](cooling_check.md) integrates angles first and follows the upper frequency at normal incidence.

| Quantity | Numerical value |
|---|---:|
| $w_0,\ w_1$ | 0.567429, 0.637710 |
| $B$ | 13.63343 |
| $1/a$ | $6.75446\times10^{-6}$ |
| Integrated lower estimate $\int_0^L p\,dy-aQ$ | 326.11375 |
| Constructed duration $\int_0^L dy/(AS)$ | 326.11375 |
| Initial and final $S/F$ | 1.91826, 1.71750 |
| Initial and final $M/F$ | 0.98584%, 1.01545% |

Here $B\delta<1$ and $w_1<1$, so the conditions on the price hold with margin. The final instantaneous deficit exceeds 1%. A bound of 1% at every instant would still inherit the lower bound and might require more time. The numerical agreement supports sharpness for the integrated problem. We have no interval enclosure of the multiplier roots or quadrature.

## Restoring the physical scale

Use $X=RT_*$ and $\epsilon=NG_5 T_*^3$ in natural units. From [the flux conversion](radial.md), $J_{\rm all}(T_*)=8\zeta(5)\epsilon X^2/(3\pi^2)$ in model units. Allowing a source duration at most $v_F\simeq0.145090593$ gives
$$
 \epsilon X^2\ \gtrsim\ \frac{3\pi^2(326.11375)}{8\zeta(5)v_F}\simeq 8022.55 .
$$
For example, $\epsilon=0.01$ would require $X$ of at least about 896. This is a necessary scale for the specified continuum task. Neither $T_*$ nor the number of species has been measured for HDblast. A finite spectrum, angular scattering, a pressure limit or irreversible conversion can invalidate attainability. A dynamical nonradial wall may also change the targets themselves.
