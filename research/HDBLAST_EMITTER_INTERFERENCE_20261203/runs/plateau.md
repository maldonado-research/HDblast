# How far can the shell field travel during continued expansion?

Consider an expanding state after the scalar has left the neutral drive and before its next encounter with a change in electromagnetic coupling. On the open interval $0.03+6\times10^{-14}<\phi<0.36$, the scalar potential is $V=0.111$, the electromagnetic coupling, neutral mass and neutral equilibrium position are constant, and the drag and decay rates vanish. The homogeneous scalar has $P=a^3\dot\phi$ constant. The other fields and radiation can still affect the geometry. [Coupled equations](../../HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/prior/coupled/joined_forward.cpp)

Let $e$ denote total non-tension energy density on the shell and $\mu$ the mass parameter on its bulk side. The positive-energy sectors give $e\ge V$ on this plateau. For any regular continuation retaining $\mu\ge0$, the closed-shell constraint gives

$$
 H^2=e(2+e)+\mu/a^4-1/a^2\ \ge\ s-1/a^2,\qquad s=V(2+V).
$$

Take an expanding initial state at $a_0>1/\sqrt{s}$. While the field stays on the plateau, $H$ cannot reach zero. A first zero would require $H^2$ to fall to zero while $s-1/a^2$ remains strictly positive and increases along the expanding interval. Because the sign of $P$ fixes the direction of field motion, its remaining excursion through any larger radius is bounded by

$$
 \begin{aligned}
 |\Delta\phi| &\le |P|\int_{a_0}^\infty\frac{da}{a^4\sqrt{s-a^{-2}}} \\
 &= \frac{|P|}{2}\left[s\sin^{-1}\!\left(\frac{x}{\sqrt{s}}\right)-x\sqrt{s-x^2}\right],
 \qquad x=1/a_0 .
 \end{aligned}
$$

If the field plus this excursion in its direction of motion lies strictly inside the plateau, no first exit is possible under those assumptions. The integral to infinite radius covers every finite later radius as well. The physical conditions matter. The proof requires the model's source-free scalar equation on the plateau and its bound on the total expansion rate throughout the future interval. The simulated sector has positive mass and a regular collar over the measured trajectory. Global continuation of that sector beyond the simulation remains an assumption.

For numerical evaluation put $z=(s a_0^2)^{-1}$. The bound is $|\dot\phi_0|/\sqrt{s}$ times $\int_0^1 y^2(1-z y^2)^{-1/2}\,dy$. Expanding the latter integrand gives a positive series with term $\binom{2n}{n}4^{-n}z^n/(2n+3)$. After summing $N$ terms, $z^N/[(2N+3)(1-z)]$ bounds the remaining dimensionless tail. This expression avoids subtracting nearly equal numbers at large $a_0$. Independent quadrature verifies the integral, and direct evaluation of the inverse-sine form checks the transformation. Keeping $H$ fixed at its minimum gives the simpler upper bound $|\dot\phi_0|/[3\sqrt{s-a_0^{-2}}]$.

For any proposed weaker future law $H\ge f\sqrt{s-a^{-2}}$ with $f>0$, divide the integrated excursion bound by $f$. Let $d$ be the distance to the plateau edge along the current direction of motion. A sufficient condition for staying in the interval is $f>|\Delta\phi|_{\rm bound}/d$. The output records this threshold. It is a sufficient bound at that state and makes no claim about the dynamics of a different source placed on the shell.

The calculation uses the first expanding saved sample at or beyond each common radius of three and six, and the actual terminal state. At each applicable sample, it checks force coefficients, signs and the conservation of $P$ through the subsequent recorded trajectory. The upper and lower limits in the record concern the stated model and numerical entry state. They exclude uncertainty in that state or in the underlying theory. [Numerical implementation](plateau.py) · [All anchors and direct solver comparisons](plateau.json)

In the averaged neutral sector the oscillator energy density is $\rho_\chi=mJ/a^3$. Its mass $m$ and comoving action $J$ are constant on the plateau. The replay verifies these conditions and records the density at each anchor and at the terminal radius. Expansion dilutes this excitation even while the scalar potential continues to supply a positive energy floor.

The archived anchors also report the shell's non-tension pressure $p$, energy density $e$, ratio $p/e$ and fraction $V/e$ carried by the constant potential. These quantities distinguish potential-dominated expansion ($p/e$ close to $-1$) from the pressure of an isotropic relativistic radiation fluid ($p/e=1/3$). They describe matter on this shell. The bulk mass and quadratic-density terms still enter the five-dimensional expansion constraint.

## Comparison with the two expanding holdouts

On the eightfold grid, at the first expanding sample with radius at least three, the field in the positive half-angle run was 0.328663 and still rising. The integral gives an upper limit of 0.345426 (rounded upward), below the next coupling change at 0.36. The radius-120 simulation reached 0.345213. The center-angle run was already moving down at field 0.275237. Its lower limit from the same radius was 0.256264 (rounded downward), comfortably above the neutral drive at 0.03. It reached 0.256499 at radius 120. The fourfold grid gives the same bounds to within 0.000031 in absolute field value. From the recorded radius-120 states, the respective additional excursions are at most $2.20\times10^{-7}$ and $2.49\times10^{-7}$ under the same assumptions.

Between the radius-three samples and radius 120, neutral energy density fell by about 64,000 in both runs. The terminal density ratio $\rho_\chi/V$ was $1.34\times10^{-8}$ in the positive half-angle case and $1.32\times10^{-8}$ in the center case. For both, the non-tension pressure-to-energy ratio was about $-0.999999987$. Thus the shell underwent sustained expansion dominated by the scalar potential over the tested interval. The proposed transition to charged matter and a hot radiation era still calls for a physical mechanism. [Holdout trajectories](holdout.json) · [Numerical bounds](plateau.json)
