# How a rotating field can amplify a lag

The angular gradient term alone is too small to explain rapid growth in the low-curvature material. A reduced calculation separates one possible feedback mechanism. It also explains why slow growth in a short run can coexist with a growing mode.

## Start with the linear boundary equations

Write the background scalar trace as $W$, its force as $F$, the perturbed angular amplitude as $z$ and the perturbed trace as $h$. Put $L=F+\kappa W$ where $\kappa$ is the extra quadratic coefficient. Let $q$ and $q_h$ denote the background and perturbed radial derivatives at the source, and $d=h-zW$. The exact transverse equations give
$$
 d'=-\kappa d-Wz'+(b+s')(q_h-zq),\qquad
 z''+3\frac{s'}s z'=\frac{63-\lambda_p}{s^2}z+\frac{L\cdot d}{c_N}.
$$
Even a small lag $d$ can matter when the angular inertia $c_N$ is small.

## A constant-radius diagnostic

Hold $s$ fixed. Drop both radial derivatives and prescribe $W=w e_1$ in a frame with $e_1'=\omega e_2$ and $e_2'=-\omega e_1$, with $w,\omega>0$. Then $F=W'=w\omega e_2$. This idealized circle imposes a constant rate of rotation of the **trace**. The actual numerical design rotates the direction of its **velocity** and evolves the trace dynamically. The diagnostic discards the ramp, propagation and gravitational response. It is a local model of the boundary, with no claim that the assumed circular motion solves the other equations.

Write $d=w(xe_1+ye_2)$, $\beta=w^2/c_N$ and $\mu=(63-\lambda_p)/s^2>0$. The resulting system is
$$
 z''=\mu z+\beta(\kappa x+\omega y),\qquad
 x'=-\kappa x+\omega y-z',\qquad y'=-\omega x-\kappa y .
$$
For a mode proportional to $\exp(pt)$ its characteristic polynomial is
$$
 P(p)=(p^2-\mu)[(p+\kappa)^2+\omega^2]
       +\beta p[\kappa(p+\kappa)-\omega^2].
$$

**There is exactly one root with positive real part, and it is real.** At $\kappa>0$, $\beta=0$ the four roots are $\pm\sqrt\mu$ and $-\kappa\pm i\omega$. Increase $\beta$ continuously at fixed $\kappa$. A root at zero is impossible. A nonzero imaginary root $p=i\xi$ would have to obey
$$
 p^2-\mu+\beta p f(p)=0,\qquad
 f(p)=\frac{\kappa(p+\kappa)-\omega^2}{(p+\kappa)^2+\omega^2}.
$$
For $\beta>0$ the imaginary part requires $\Re f(i\xi)=0$. Multiplying that real part by the squared magnitude of the denominator gives $(\kappa^2+\omega^2)(\kappa^2-\omega^2+\xi^2)$. When it vanishes, $f(i\xi)=i\xi/(2\kappa)$ and the real part of the mode equation is strictly negative. No root can cross the imaginary axis. For $\kappa=0$ and $\beta>0$, $\Im P(i\xi)=-\beta\xi\omega^2$ rules out every nonzero imaginary root directly, so the count extends to zero curvature by continuity. Real coefficients force the lone growing root to be real.

Because $P(0)<0$, evaluation at $p=\sqrt\mu$ gives the dividing line
$$
 p_+>\sqrt\mu \quad\Longleftrightarrow\quad
 \kappa(\kappa+\sqrt\mu)<\omega^2 .
$$
Equality gives the uncoupled rate. Above that curvature threshold the rate is reduced but stays positive.

For an illustration choose $w=0.007$, $\omega=60$, $s=1.8$, $c_N=2(3\times10^{-6})s^2/63$ and $\lambda_p=15$. The gradient-only rate is about 3.849 per unit source age. The [rational checks](lag.py) place the positive rate between 68.80676 and 68.80677 at $\kappa=0$, and between 0.11170 and 0.11171 at $\kappa=200$. These rates describe only the reduced system. They are neither exponents measured in the two-shell runs nor a criterion for their long-time stability.
