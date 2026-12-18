# How the emission calculation was checked

[Overview](README.md) · [Source](source.md) · [Optimal schedule](optimum.md)

## The maximum-total trajectory

These bounds apply to the solution with $p_e=\Sigma$ throughout the initial-to-final light cones. The initial wall has no radiation. The control is fixed by the [analytic proof](optimum.md). The last two rows also use a particular two-label model.

| Variable | Strict lower bound | Strict upper bound |
|---|---:|---:|
| Final mass per side | 3.9418175073553 | 3.9418175073554 |
| Final total $Y$ | 1.2335324340157 | 1.2335324340158 |
| Retarded time since start | 0.3825552618271 | 0.3825552618272 |
| Conformal time since start | 0.6326182342340 | 0.6326182342341 |
| Fraction of the unrestricted total | 0.4962263275028 | 0.4962263275029 |
| Visible $Y$ | 0.4273753247661 | 0.4273753247662 |
| Visible density $Y_{\rm vis}/1296$ | 0.00032976491108 | 0.00032976491109 |

The unrestricted total is $4/(9/8+\sqrt{15}/8)$. The number of digits distinguishes numerical methods. The assumed parameters have no such experimental precision.

## Distributed conversion

Use the [earlier illustrative two-state model](../HDBLAST_SHELL_TIMING_20261218/visible.md). Each deposit enters the hidden state independently. Both labels have the same massless kinematics. There is coherent mixing at angular rate 4, forward and reverse jumps at rate 1 and additional dephasing at rate 1, all per unit conformal time $\eta$. Writing $b$ for comoving hidden minus visible energy and $v$ for the comoving second Bloch component, initialize both at zero and evolve
$$
 \eta'=1/H,\qquad b'=Y'+(4v-2b)/H,\qquad v'=(-4b-2v)/H,
 \qquad Y_{\rm vis}=(Y-b)/2
$$
in $s=1/2-1/a$. Equivalently $b+iv$ is the integral of $\exp[-(2+4i)(\eta_f-\eta)]\,dY$ at the final time. The same identity at any endpoint gives $\sqrt{b^2+v^2}\le Y$.

On this trajectory the forward contribution is 0.26448965, the inverse subtraction is 0.08736207 and the signed mixing contribution is 0.25024774. They come respectively from integrating $(Y+b)/2$, $(Y-b)/2$ and $-2v$ against $d\eta$. The resulting visible share is approximately 34.65%. Phase damping leaves the comoving spectrum unchanged. These equations do not test kinetic or chemical equilibration with a plasma.

## Outward-rounded Taylor calculation

[certificate.py](certificate.py) uses only Python integers and rational numbers. It evolves $\mu,Y,u,\eta,b,v$ in $s$ using the source power at equality and $u'=1/(xH)$. An interval has endpoints on a $10^{-26}$ grid. Every multiplication, positive reciprocal and square root rounds outwards. A square root uses integer square root on the scaled radicand. The code rejects an unproved positive denominator or radicand.

The step size is $1/384$, with 128 steps. At each step a truncated series for the differential equation gives coefficients through degree eight at the left endpoint. If the coefficient at degree $j$ of the right side is $f_j$, the next solution coefficient is $f_j/(j+1)$. Series division and square roots follow from multiplying the defining identities. The order-nine remainder uses the same recursion with the independent variable and state enclosed over the **whole** step. Taylor's theorem applied componentwise then bounds the true endpoint. Each endpoint enclosure starts the next step.

For the remainder, the uniform bounds in the proof give absolute derivative limits $(19,6,2,3,40,40)$ in the order stated above. The first four follow from $L<13$, $x>1.582$, $H>.457$. For the last two use the Bloch norm bound and $Y\le6/3=2<2.486$ over this interval. Enlarging each left enclosure by the corresponding derivative limit times the step covers all intermediate states. This argument uses the smooth saturated right side, including its one-sided extension at the initial point. It is not a convergence estimate inferred from step doubling.

## Two independent numerical methods

[The Runge–Kutta calculation](independent.py) uses $\log(a/2)$ as clock. It evaluates the original surface pressure, both local energy accounts, the mass balance and the three conversion terms. At 1,024 steps the wall receives 0.37955009 units of heat per unit solid angle. Expansion consumes 0.17396135 in radiation pressure work, leaving 0.20558874. The two static emitters lose 1.32208685 in their local frames combined. These energies are measured at different locations. The largest component change from 512 to 1,024 steps is below $2\times10^{-12}$. Roundoff at the last digits of the binary floating-point run can exceed the width of the integer intervals.

[The Gauss calculation](gauss.py) uses 70 working decimal digits, evolves $D$ in place of $\mu$ and integrates the complex response kernel in place of the Bloch differential equations. It uses $dD/du=D(A-D)(4D-C_e)/e$ and $dY=e^2D\,dD/x$. Comparing 7 panels with 10 nodes to 10 panels with 16 nodes changed the six computed quantities by less than $1.5\times10^{-24}$. This is a cross-check. The interval bounds come from the first calculation.
