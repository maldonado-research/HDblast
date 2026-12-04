# Can the original emitting tube carry its own gravity?

The calibrated oscillator energy per emitting tube is $U_0=0.9781151496823585$ per unit solid angle. Assigning this energy to a massive tube on the original launch slice would require a negative interior mass parameter. With a nonnegative interior mass, the same radius and gap geometry permit at most **0.47309324**. This is a local initial-constraint test for a specified gravitating realization of the source. The earlier finite-collar calculation calibrated the oscillator energy through emitted and returned radiation and represented the tube as a boundary. [Inherited calibration and radius](../../HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json) · [Energy normalization](README.md)

## Ordinary angular junction

Consider **one** timelike spherical tube. Its interior is toward smaller areal radius, and its exterior is the vacuum gap toward the receiver at larger radius. Both regions have the same AdS scale $L$, neutral Schwarzschild mass parameters and the ordinary orientation with areal radius increasing along the normal on both sides. The positive jump of square roots is the angular Israel equation in five dimensions. Measuring lengths and proper times in $L$, define

$$
f_j=1+R^2-\mu_j/R^2,\qquad
v=dR/d\sigma,\qquad
\beta_j=\epsilon_j\sqrt{v^2+f_j},\qquad
E=R^3\Sigma/\lambda=\gamma U_0 .
$$

Here $\Sigma$ is the tube's total proper surface energy density and $\lambda$ is the receiver's tuned tension. The dimensionless angular junction reads $\beta_{\rm in}-\beta_{\rm gap}=2E/R^2$ since $\kappa_5^2\lambda L=6$. Both $\epsilon_j=+1$ on this orientation. The original radial grid goes from the receiver toward decreasing radius. The normal chosen here points in the opposite direction. Each mirror copy has its own emitting tube and obeys the same equation with its own $E$. The copy count does not multiply the density in a single tube's junction. The factor $\gamma$ specifies the identification between the local canonical oscillator energy and the tube's gravitating proper energy. The simplest common-unit test sets $\gamma=1$. A different physical identification would need a specified source stress tensor. [Inherited radial geometry and source equations](../../HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/native/parent.cpp.gz)

For $\mu_{\rm in}\ge0$, real ordinary roots and $\mu_{\rm gap}\ge0$, the inequality becomes

$$
E\le\frac{R^2}{2}\left(\sqrt{v^2+1+R^2}-\sqrt{v^2+f_{\rm gap}}\right)
=\frac{\mu_{\rm gap}}{2\left(\sqrt{v^2+1+R^2}+\sqrt{v^2+f_{\rm gap}}\right)} .
$$

Equality requires $\mu_{\rm in}=0$. On the untrapped exterior the upper bound decreases with $|v|$. Equivalently the angular equation requires

$$
\mu_{\rm in}=\mu_{\rm gap}-4E\sqrt{v^2+f_{\rm gap}}-4E^2/R^2 .
$$

The unsquared sign condition for an allowed speed is $\mu_{\rm gap}/(4E)-E/R^2\ge\sqrt{v^2+f_{\rm gap}}$ for $E>0$. The code checks the signs before squaring.

## Numbers at the calibrated source

The inherited launch has $R=1.9960049993377535$, $v=0$, $\mu_{\rm gap}=4$ and $f_{\rm gap}=3.98002895$. The maximum allowed conversion is $\gamma=0.48367847$. Assigning half of $U_0$ already exceeds the local bound. With $\gamma=1$ the required $\mu_{\rm in}=-4.76590555$ is its largest value over all speeds. Even using only the fast energy left after charging the slow mode in the fixed-radius study gives $-4.75937264$ and $-4.75943610$ for its two preparations.

There are two exact geometric ways to see how far the calibrated configuration is from the constraint.

1. **At fixed tube radius**, the smallest allowed gap mass for $E=U_0$ occurs at $v=0$, $\mu_{\rm in}=0$. It is $4E(\sqrt{1+R^2}-E/R^2)=7.77400772$. The exterior root $\sqrt{1+R^2}-2E/R^2$ is positive. A *bare* receiver at $a=2$ bordering a gap with at least this mass must have $|H|\ge0.48567014$. The inherited receiver started at rest.
2. **At fixed gap mass 4 and fixed stored energy** the capacity at $v=0$ decreases with $R$ outside the horizon because each term of the rationalized denominator increases. The allowed untrapped interval is $1.24962107<R\le1.27713013$ using rounded endpoints. The exact lower endpoint solves $f_{\rm gap}=0$ and is excluded. The largest radius saturates the energy inequality. The initial static-slice proper gap from this radius to $a=2$ is $0.57882588$, about 289.4 times the inherited $0.002$. This uses $\int_R^2 dr/\sqrt{1+r^2-4/r^2}$ and compares spatial distances on the initial slice. Recalibrating the oscillator energy or pulse as radius changes would define a different test. [Numerical results](results.json) · [Signed-root and distance checks](check.py)

These conditions constrain the original neutral, same-AdS, ordinary-orientation geometry under the stated source energy identification. A finite interior region with further matching data, additional bulk fields, a different embedding, or a different launch geometry raises a separate boundary-value problem. Solving the angular junction at one instant still leaves the tube pressure, its subsequent motion and energy transfer to the receiver to determine.
