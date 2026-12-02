# Can a returning wave overcome the local energy deficit?

On the finest stronger-launch shell history, the local kinetic energy density of the charged particles stays below **0.003353 throughout the simulated interval** even when their electric field induces a returning wave. The original launch reached 0.019018 in the earlier prescribed-inflow run, about 5.67 times this stronger-launch ceiling. The limit applies to any energy-conserving elastic redistribution at the given birth rate, radius and transferred-wave gain. It includes the change in incident energy that a different particle current could itself induce. The two source amplitudes differ by 0.1%. Both are followed for 0.798375 units of wall proper time from their respective first births. [Numerical bounds](results.json) · [Earlier fixed-inflow energy argument](../../HDBLAST_POSTBIRTH_LAUNCH_20261202/budget/)

| Stronger-launch radial grid | Curved-bulk upper gain in physical field amplitude | Upper local density anywhere in interval | Original simulated endpoint / stronger ceiling | Gain through which the ceiling still excludes that endpoint |
|---|---:|---:|---:|---:|
| Native | 0.000831 | 0.004855 | 3.895 | 0.37419 |
| Doubled | 0.000832 | 0.003498 | 5.432 | 0.43256 |
| Quadrupled | 0.000832 | 0.003353 | 5.673 | 0.43995 |

Bounds in the first two numeric columns are rounded upward. In each row the original endpoint comes from the matching radial grid. The last column changes just the allowed gain, with the same launch, birth supply and background geometry. For example, on the finest history even a linear causal return operator with physical peak-amplitude gain up to 0.43995 would still fall short of the original endpoint. That gain is more than 529 times the actual operator's upper bound. Crossing this threshold means the inequality no longer decides the question. It supplies no example that attains the density. [Bulk gain calculation](../bulk/) · [Kinetic runs with returning waves](../particles/)

## Bounding the total incident energy

Use wall proper time and comoving energy normalization. Let $I_0$ and $E_0$ be the original physical incoming and wall electric fields from the fluid history. The new incident field is $I=I_0+T(E-E_0)$, where $T$ propagates a wave through the collar with zero initial perturbation and zero extra incident wave at the outer tube. Each of the three components feels the same linear radial operator. A scalar bound with gain $\eta$ then bounds the Euclidean vector norm. At any evaluation time, project the output onto its own unit direction and use the scalar inequality for the projected input. The full-window gain bounds every earlier prefix because later input can be set to zero without changing the earlier solution.

On a prefix from birth to time $t$, let $y=\sqrt{2\int a^4|I|^2d\tau}$, $p_0=\sqrt{2\int a^4|I_0|^2d\tau}$, and $A=\sqrt{2\int a^4d\tau}$. Each $I$ is a physical field. The shell energy is expressed with the conformal field $a^2E$, which accounts for the fourth power of radius in the incident energy. Write $s=U_0+B+H$, where $U_0$ is the initial comoving field energy, $B$ the injected kinetic energy at birth and $H$ an upper allowance for contraction work. The measured histories expand throughout the interval so $H=0$ for this study. Let $a_{\min}$ be the smallest radius reached on the prefix and $k=\sqrt{2/K}/a_{\min}^2$ for constant $K=2.54$.

Energy conservation, nonnegative particle kinetic energy and nonnegative outgoing wave energy imply $U(\tau)\leq s+y^2$ everywhere on the prefix. Hence $\sup|E|\leq k\sqrt{s+y^2}$. Minkowski's inequality for the weighted incident-field norm and the bulk gain give

$$
y\leq p_0+\eta A\big(\sup|E_0|+k\sqrt{s+y^2}\big)
=h+b\sqrt{s+y^2}.
$$

Here $h=p_0+\eta A\sup|E_0|$ and $b=\eta Ak$. For $b<1$, solving the quadratic gives the upper limit

$$
y\leq \frac{h+b\sqrt{h^2+(1-b^2)s}}{1-b^2}.
$$

For all six actual histories $b<0.00123$. The code evaluates the upper limit on every time prefix. It allows fully constructive interference between the original and returning waves. The reported return-only bound is on $2\int a^4|I-I_0|^2d\tau$. Returning energy can interfere with the original signal in the total incoming flux. [Implementation](run.py)

## From incident energy to charged-particle kinetic density

Let $C$ be the comoving particle kinetic energy, so the local density is $C/a^4$. Set $S=s+y^2$, let $L$ be gross outgoing energy and let $j=|Q|D/a$ be the maximum magnitude of the charge current in the wall work term, with $D$ the cumulative daughter rest weight. Because $|v|\leq 1$, $|\dot W|\leq j|a^2E|$. Energy conservation gives $C+U+L\leq S$. It follows that

$$
C\leq S-\left[\sqrt{U_0}-\tfrac12\sqrt{2/K}\int j\,d\tau\right]_+^2.
$$

The outgoing characteristic is $E-I$, hence $L=2\int a^4|E-I|^2d\tau$. Splitting the field that does work into incoming and outgoing components gives a second bound, with $Z=\tfrac12\int j^2d\tau$,

$$
C\leq B+H+\sqrt Z\,y+\sqrt{Z(S-C)}.
$$

Both upper limits increase with the prefix's incoming energy and the other nonnegative cumulative inputs. The code substitutes the closed upper bound for $y$, solves the last scalar inequality and takes the smaller of the two resulting kinetic limits. The gain sensitivity calculation inverts that ceiling against the original launch's endpoint density.

The numerical evaluation uses upper endpoint extrema of the positive factors on each cell of the linear time interpolants. For example, the norm of the linearly interpolated vector $I_0$ is bounded by the larger endpoint norm. All accumulated energy, current and field envelopes can therefore be conservatively bounded at the cell's right edge. Dividing by the minimum of $a^4$ in that cell covers every time between knots. This independently reproduces the archived zero-return ceilings within six parts per million, using rectangular upper sums. A second gain computed without the signed-diagonal refinement yields 0.003354 as a rounded-up stronger-launch ceiling on the finest grid. These are numerical evaluations of analytic inequalities on prescribed interpolated backgrounds. The certified inputs use the continuous interpolated birth weight. Each finite simulation samples that production curve with discrete tracks, and its measured endpoint serves as a numerical comparison. Changes to the shell geometry or its particle-production law would require a new calculation. [Independent gain comparison and all checks](results.json)
