# Does every positive constant decay rate eventually end expansion?

For the uniform energy-transfer model in this study, **every positive finite constant proper-time rate produces a turnaround in finite shell time**. This statement assumes an initially expanding closed shell, positive vacuum energy, complete decay of this component, nonnegative component densities and a fixed nonnegative bulk mass. The duration of expansion need not be bounded independently of the rate. Holding the exterior mass and the fluid laws fixed is part of extrapolating this effective model. [Equations and numerical examples](README.md)

Let $a$ be the radius and $H=\dot a/a$. Write $V=V_0e^{-\Gamma(t-t_0)}$, $R$ for radiation (including pre-existing radiation), $D$ for dust and $K$ for stiff scalar kinetic energy. Set $e=V+R+D+K$ and $p=-V+R/3+K$. Density and shell time use the units of the inherited model. The expanding solutions satisfy

$$
 H^2=e(2+e)+\mu/a^4-1/a^2,\qquad
 \dot e=-3H(e+p),\qquad
 \frac{d(a^4R)}{dt}=\Gamma Va^4 .
$$

The products $a^3D$ and $a^6K$ are constant. The smooth acceleration equation, including at a zero of $H$, reads

$$
 F=\frac{\ddot a}{a}=-e-2e^2-3(1+e)p-\mu/a^4,\qquad
 \dot H=F-H^2 .
$$

Suppose $H>0$ persists. Then $e+p=4R/3+D+2K$ is nonnegative and $e$ is nonincreasing. The radius is bounded below by its positive initial value, all densities and $H$ are bounded, and $a$ grows at most exponentially on any finite time interval. The smooth effective equations therefore extend the assumed expansion to arbitrarily large proper time. There are two possibilities for its radius.

1. **A bounded radius.** If $a$ approaches a finite $A$, the source in $d(a^4R)/dt$ is integrable and has a positive integral. Radiation thus approaches a strictly positive limit. $D$ and $K$ also approach limits and $V$ vanishes. With $e_\infty>0$, $p_\infty\ge0$ and $\mu\ge0$, the expression for $F$ approaches a negative value. At sufficiently late time $\ddot a$ is bounded above by a negative constant, forcing the outward velocity to vanish in finite time.
2. **An unbounded radius.** The limit $e_\infty$ exists. Since $V,D,K$ vanish, $R$ tends to $e_\infty$. A strictly positive limit would imply $-\dot e\ge cH$ for some $c>0$ at late times. This contradicts finite initial energy because $\int Hdt=\ln(a/a_0)$ diverges. Hence $e_\infty=0$ and the constraint gives $H\to0$. Eventually $H\le\Gamma/8$, which bounds $a$ by a constant times $e^{\Gamma(t-t_0)/8}$. Consequently $\int \Gamma Va^4dt$ is finite and $a^2V\to0$. The radiation integral and the dust and kinetic dilution laws now give $a^2e\to0$. But the constraint would then give $a^2 H^2=a^2 e(2+e)+\mu/a^2-1\to-1$, which is impossible.

It follows that an initially expanding solution reaches $H=0$ at some finite $t_*$. At that first zero $\dot H\le0$. If $\dot H=0$, then $F=0$, $\dot a=\dot e=0$ and $\dot p=4\Gamma V/3>0$. Differentiating the acceleration equation gives $\ddot H=-4(1+e)\Gamma V<0$ there. That would make $H=0$ a strict local maximum, inconsistent with the positive $H$ immediately before $t_*$. Thus $\dot H(t_*)<0$ and the radius has a strict local maximum. The result concerns this closed, constant-mass extension through its positive-radius turnaround. A permanent vacuum remainder, continuing external injection, or different spatial curvature changes the argument.
