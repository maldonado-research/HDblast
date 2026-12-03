# Which electric field determines the shell's magnetic flux?

In the inherited shell equations, $B=2C/a$ and $\dot C=X-HC$, with $X$ the local electric field, $H=\dot a/a$, and dots denoting shell proper time. Thus the shell magnetic flux amplitude $F=a^2B$ satisfies

$$
\dot F=2aX,\qquad F(t)=F(0)+2\int_0^t a(s)X(s)\,ds.
$$

This identity uses the field at the *receiving shell*. A signed area inferred at the emitting surface gives a different integral, on a different surface and clock. Matching that source area alone cannot fix the shell field history or the kinetic energy available to cross a scalar barrier. [Inherited shell equations](https://github.com/maldonado-research/HDblast/blob/0684eb14057e947588d2fcd58984259366b8d9b2/research/HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/prior/coupled/joined_forward.cpp)

We evaluated the electric integral using cumulative trapezoidal quadrature of the recorded histories and compared it with $a^2 B$ obtained directly from the magnetic field. We chose time 0.04 for a common comparison after inspecting the telemetry coverage. All five source preparations reach this time, and the output is still densely sampled there. On the fourfold radial grid the common-time values are

| Source preparation | $a^2B$ at shell time 0.04 |
|---|---:|
| Original | 0.07752167 |
| Reflected, positive | 0.07657121 |
| Reflected, negative | 0.02849559 |
| Area-maximizing direction, positive | 0.08382732 |
| Reflected sign of the second amplitude in the maximizing direction | 0.05815029 |

For the original and positive reflected preparations, the isolated-source signed areas agree exactly. The corresponding shell fluxes already differ by 1.23% at time 0.04. The two reflected signs have identical initial energy in *each* oscillator, yet their shell fluxes differ by a factor of about 2.69 at this time. Changing relative sign therefore changes the field delivered to the shell even at fixed energy partition. These comparisons use model units. [Source preparations](../runs/registration.md) · [Electric and magnetic measurements](results.json)

To isolate the role of the *radius weight* for an already evolved field, replace $a(t)$ by its initial value $a_0$ inside the electric integral. For the past evolution of that same shell,

$$
F(0)+2a_0\int_0^t X\,ds = \frac{a_0}{a(t)}F(t)
       +a_0\int_0^t \frac{F H}{a}\,ds .
$$

The second expression follows by integration by parts. It uses the much smoother magnetic flux and geometry and also gives a check when high-frequency electric samples become sparse. By the original fourfold run's return to the neutral drive, this fixed-radius proxy is about **8.1% below** the actual flux. For the short-lived reflected runs the bias is smaller, and its sign can change. This estimates the bias from dropping the weight in post-processing. Evolving a different geometry would also change the electric field.

The output reports both integrals at the common time and the terminal time, a maximum residual over each window, and a repeat with every second recorded point. Direct integration of the electric field is much less accurate in the sparsely sampled late histories. The largest whole-history residual in the fourfold maximizing pair is about 0.0013 in flux units and rises to 0.0059 on the coarser sampling. Conclusions on the late radius-weight bias use the smoother, integrated-by-parts form. The maximum early residual across the registered grids through 0.04 is below $3.3\times 10^{-8}$. [Analysis script](check.py) · [Numerical results](results.json)
