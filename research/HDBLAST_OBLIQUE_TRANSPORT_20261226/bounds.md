# A checked bracket for the matched pulse

[Overview](README.md) · [Equations](solution.md) · [Interval program](bounds.cpp) · [Run all table and interval checks](verify.py)

Does any angle reproduce the specified mean at fixed emitted power? Can we also tell whether cumulative heat increases? A floating-point fit alone leaves both questions exposed to integration error. Here a separate interval calculation gives opposite signs at two chosen amplitudes and bounds the other observables on the **entire interval** between them.

## Statement

Adopt the geometry, absorption rule, initial data and prescribed schedule of [the model](solution.md). All decimal targets here are exact. Allow $0.40539201703575\le z_0\le0.40539201703577$, which also covers the reciprocal of the [launch radius bracket](../HDBLAST_EMITTER_LAUNCH_20261218/launch.md). Measure the two adjacent unit exposures ending at $t_1=3.671418026706$ and $t_2=t_1+1$. Compare with radial emission from the same initial data. The late mean is $M=\int_{t_1}^{t_2}2J_U\,dt$.

| Peak deficit $\delta$ | Verified open interval for $M/M_0$ |
|---:|---:|
| 0.0027877 | (1.056818, 1.056822) |
| 0.0027881 | (1.056827, 1.056831) |
| 0.01 | (1.240090, 1.240095) |

The radial mean lies in $(8.39787,8.39790)\times10^{-7}$ and the radial closing density in $(3.33926,3.33927)\times10^{-6}$. The [strict regularity margins](steer.md) and continuous dependence on $\delta$ give **at least one** $\delta$ in $(0.0027877,0.0027881)$ attaining the exact ratio **1.0568242627433** by the intermediate value theorem. No monotonicity, uniqueness or optimality is required. The checker also evolves this whole amplitude bracket as a single uncertain parameter.

| Quantity divided by radial value | Verified open interval throughout that bracket |
|---|---:|
| Previous mean on $[t_1-1,t_1]$ | (0.97110, 0.97112) |
| Radiation density $R$ at $t_2$ | (1.000236, 1.000317) |
| Heat input $\mathcal H$ from first light through $t_2$ | (0.999455, 0.999457) |
| Expansion work $\mathcal W$ over that same history | (0.999269, 0.999275) |
| Stored radiation energy $E$ at $t_2$ | (1.000266, 1.000288) |

Heat, work and energy refer to a unit solid angle on the expanding three-sphere. The earlier exposure has a much larger reference flux. Percentage changes in disjoint windows cannot be added. The comparison is specific to this chosen exposure and this angular schedule.

## Verification method

The program uses binary64 interval arithmetic and total derivatives. It integrates in emitter time $s$ with $h=1/160000$, so the four joins are exact mesh points. For the reference and pulse, initial values are $z=z_0$, $Y=t=\mathcal H=0$. The regularity bounds also ensure that the closure is reached with finite derivatives. The code requires the lower time bound to exceed $t_2$ before the loop ends.

### Radial quadrature

Write $F(x)=1+x^2-\mu x^4$ with $x=1/r$. The lapse needs
$$
 U_j=\int_z^{1/e} x^j(1-LF(x))^{-3/2}\,dx,\qquad j=0,4.
$$
Here $0\le F\le1.31$ and $x^4\le0.096$ for $0\le x\le 5/9$ and $0\le\mu\le8$. The checker bounds $r_*=\sup|LF|<0.03$ on every tilted step. It integrates terms through $n=4$ of the binomial series with coefficients $a_0=1$, $a_n/a_{n-1}=(2n+1)/(2n)$. Start with moments of $x^{2j}$ for $j=0,\ldots,10$. Replacing each moment $M_j$ by $M_j+M_{j+1}-\mu M_{j+2}$ introduces one factor of $F$. Lower indices are updated first, before the higher moments they use.

Induction gives $a_n\le n+1$. Summing the geometric majorants from $n=5$ gives
$$
 \sum a_n r_*^n\le7 r_*^5,\qquad
 \sum n a_n r_*^{n-1}\le34 r_*^4.
$$
For example, the first majorizing series is $r_*^5(6-5r_*)/(1-r_*)^2$. Its derivative bounds the second. The integration length and $x^j$ are at most one. Bound the differentiated tail by $34 r_*^4 |L'F-L\mu' x^4|$ plus $7r_*^5|z'|$ for the moving endpoint. All five retained terms include the endpoint derivative directly.

### Time integration and exposure cuts

At each mesh point let $Z,U$ enclose $z,Y$. On the full step test the tube
$$
 [\inf Z-4h,\sup Z]\times[\inf U,\sup U+12h].
$$
The code requires $-4<z'<0$ and $0<Y'<12$ there. A first exit is impossible by integrating these speed bounds. The remaining quadratures have no feedback. Insert the interval velocities as derivatives into the equations on the tube. For each trajectory quantity $w$ use the enclosure
$$
 w(s+h)\in w(s)+h\,w'(s)+\tfrac12 h^2 [w''(\text{step})].
$$
Derivatives at joins use the smooth expression on the current side. This needs only piecewise regularity. The integral of flux uses $z^4Y'$ and that of heat uses $zY'$.

At a possible cut $T$, the mean value theorem bounds the step fraction in units of time $s$ by clipping $(T-t(s))/[t'(\text{step})]$ to $[0,h]$. Use the difference of clipped offsets for the overlap length and multiply by the full-step flux range. Use the closing offset alone for the final heat increment. At **every** possible closing step evaluate $z,Y$ by the bounded offset times the velocity ranges plus the initial enclosures, and take the hull of $z^4Y$ and $zY$ separately over these possibilities. Finally $\mathcal W=\mathcal H-E$ by the wall equation. An independent RK4 integration uses the work rate directly.

### Arithmetic assumptions

Use IEEE 754 binary64 with round-to-nearest, gradual underflow, correctly rounded basic operations and square root, no reassociation, no excess precision and no fused contractions. The checked build uses g++ on x86-64 with **-std=c++17 -O3 -fno-fast-math -ffp-contract=off**. Each basic endpoint operation expands by one adjacent representable number. Decimal inputs use neighboring floats or rational operations. The decimal digits of $\pi$ in the code enclose it after expansion. The exponential uses degree 26 on $[-0.001,2]$ with error at most $8\cdot2^{27}/27!<10^{-17}$. Sine and cosine through degree 25 on $[-1.6,1.6]$ use $1.6^{26}/26!<10^{-18}$. Derivatives use the analytical functions enclosed by those series. Internal comparisons have slack relative to the outward-rounded table. Diagnostic printouts are rounded for display.

This is a computer-assisted result conditional on the equations and arithmetic assumptions. The code checks no finite angular width, conversion process, measurement or microscopic source of the beam.
