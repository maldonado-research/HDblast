# How hard do repeated reflections push?

[Study](README.md) · [First returns](../HDBLAST_RESERVOIR_20270101/return.md) · [Frequency-dependent visits](visits.md) · [Numerical checks](optics.py)

A perfect mirror takes up no heat. For broadband thermal emission it feels **2.41 times** the return pressure of a perfect absorber. Reflection doubles the impulse at the first visit. Further visits supply about 17% of the mirror's return pressure. The entire return contribution is small compared with the original emission pressure in this example.

Use the [earlier thermal continuum](../HDBLAST_RESERVOIR_20270101/heat.md) from wall time 228 to the original $H=.01$ cut. Take the coefficient of weak emission on that prescribed history, with the same planar pure anti-de Sitter interiors. Trace free incoherent rays. At each hit a constant fraction $s$ of the local energy reflects specularly, the rest thermalizes. This varies the return boundary independently of the emission law. It is a transport comparison. A [reciprocal coupling](opacity.md) ties the two laws together.

## Energy, normal pressure and the bulk mass at the wall

Integrate the comoving weights $e^{4(N-N_a)}dt$ times each local flux or pressure. Divide by the integrated emitted energy, which has coefficient 15.29283 for broadband and .763647 for the illustrative emission filter $\Omega L=1/\tau$. The pressure column counts incident and reflected rays at every visit. Original emission adds $3\pi/16$ in both bands.

| Band | $s$ | Heat returned | Return pressure | Reduction $B$ |
|---|---:|---:|---:|---:|
| Broadband | 0 | .00119168 | $2.33279\times10^{-5}$ | .00119309 |
| Broadband | .5 | .000694206 | $3.76084\times10^{-5}$ | .000695723 |
| Broadband | 1 | 0 | $5.61299\times10^{-5}$ | $1.62316\times10^{-6}$ |
| Filtered | 0 | .000147990 | $2.06999\times10^{-6}$ | .000148102 |
| Filtered | .5 | .0000861904 | $3.33686\times10^{-6}$ | .0000863104 |
| Filtered | 1 | 0 | $4.97945\times10^{-6}$ | $1.26738\times10^{-7}$ |

The [local gravity equation](../HDBLAST_RESERVOIR_20270101/feedback.md) has source $(1+\rho)J-HP$ for $(\dot U+4HU)/2$. Here $J$ is net loss and $P$ total normal pressure. At zero emission in the planar empty interior, $1+\rho=\sqrt{1+H^2}$. Each unit of absorbed energy reduces this source by $\sqrt{1+H^2}$, each unit of return pressure by $H$, evaluated **at contact**. The last column adds those two reductions with the same normalization. Even the perfect mirror changes the mass source.

## Follow one ray

Write $Z=e^{N_a-N}$, let $\eta$ be planar conformal time, and set $\chi=\operatorname{asinh}H$. The wall speed is $v=-dZ/d\eta=\tanh\chi$. Number launch by 0 and the successive impacts by $j=1,2,\ldots$. For the chord joining consecutive contacts define

$$
 \theta_j=\operatorname{atanh}\frac{Z_{j-1}-Z_j}{\eta_j-\eta_{j-1}},\qquad
 d_{j-1}=\chi_{j-1}-\theta_j,\qquad d_j=\theta_j-\chi_j .
$$

A Lorentz transformation gives the inward launch cosine $\tanh d_0$ and outward arrival cosine $\tanh d_j$. Specular reflection preserves frequency and reverses normal momentum in the local wall frame. Thus the same $d_j$ sets the next inward cosine. In particular

$$
 d_{j-1}+d_j=\chi_{j-1}-\chi_j,\qquad
 \theta_j-\theta_{j+1}=2d_j .
$$

Conserved tangential comoving momentum fixes the comoving energy ratio $D_j=\cosh d_j/\cosh d_0$ for a surviving quantum. For unit initial energy the heat and pressure contributions are

$$
 A_j=(1-s)s^{j-1}D_j,\qquad
 P_j=(1+s)s^{j-1}\frac{\sinh d_j}{\cosh d_0}.
$$

Integrate their sums and $B=\sum_j(A_j\cosh\chi_j+P_j\sinh\chi_j)$ over emission time and the launch distribution $3a\sqrt{1-a^2}\,da$, with $a=\tanh d_0$.

## Grazing limit and the remainder

On this history $v(\eta)$ is positive, decreasing and convex. The chord speed is its mean, at most the midpoint of its endpoint **values**. Convexity of $\operatorname{atanh}$ then gives $0<d_j\le d_{j-1}$. Also $d_j/d_{j-1}=1+O(\Delta\eta_j)$ for short flights by Taylor expansion with $-v'$ bounded away from zero. A ray with $d_0>0$ cannot have infinitely many hits in finite time. Otherwise the summable flight durations would keep this product of ratios positive, contradicting $d_j\to0$. The number of visits can grow without bound across launch directions.

Let $m$ be the final visit by the cut, and $\theta_{m+1}=\chi_m-d_m$ the outgoing rapidity there. To avoid another hit before the cut, the outgoing $d_m$ must be at least the launch rapidity of the chord from the last contact to the cut. Thus $0\le\chi_m-\chi_c\le 2d_m$ by the same convexity argument. This also holds when the last hit is at the cut. Consequently $|\theta_{m+1}-\chi_c|\le d_m$. For a mirror, after visit $n\le m$, put $r=\chi_n-\chi_c$. Telescoping the chord rapidities gives

$$
 \frac{\max(0,r-2d_n)}{\cosh d_0}
 \le\sum_{j=n+1}^m P_j\le
 \frac{r}{\cosh d_0}\frac{\sinh d_n}{d_n}.
$$

Indeed $2\sum_{j>n}d_j=\chi_n-d_n-\theta_{m+1}$ and $\sinh d/d$ increases with $d$. Taking $n=0$ shows that the mirror impulse tends to $\chi_0-\chi_c$ at grazing. For fixed $s<1$ the geometric series instead bounds the impulse by $(1+s)\tanh d_0/(1-s)$.

The mirror's remaining $B$ is exactly $[\cosh(\chi_n-d_n)-\cosh\theta_{m+1}]/\cosh d_0$ by the hyperbolic difference formula. Use the same last-angle bounds, allowing zero as the minimum absolute rapidity. For $s=.5$ the surviving weight after 128 hits is at most $2^{-128}$ and the mirror bounds the remaining pressure per survivor.

## Integration

For each launch and visit number $n$ vary $Z_n$ linearly between $Z_0$ and $Z_c$. Solve for the intervening contacts by imposing $\theta_i+\theta_{i+1}=2\chi_i$. With $x=1/Z$, the smooth function $F=d\eta/dx=1/(x^2v)$ varies by less than 1%. The chord speed is $Z_{i-1}Z_i$ divided by the average of $F$ on that $x$ interval. For nearly constant $F$ and small speeds the reflection equations give equal $Z$ steps. Start there and correct the steps by solving the corresponding second difference equation with fixed endpoints. Check the rapidity mismatch below $10^{-13}$.

Differentiate a polynomial interpolant of the cumulative launch fraction $1-(1-a^2)^{3/2}$ with respect to the arrival coordinate. Use Gauss quadrature and check the integrated Jacobian against the end cone. The code checks speed curvature on a dense grid, positive angular weights and decreasing cone size with visit number. These numerical checks assume a single ordered branch of contacts.

Run `python3 -IB optics.py` with the sibling studies present. LSODA and Radau histories with 2048 and 4096 spline intervals and respective quadrature orders $(20,12)$ and $(28,16)$ in emission and arrival agree on the first 64 individual moments within relative $10^{-6}$. At 128 visits the broadband mirror pressure lies between $5.6129878$ and $5.6129902$ in units of $10^{-5}$ from the integrated remainder estimate. That spread covers truncation alone. It excludes numerical integration error and physical effects such as diffraction, coherent reflections, temperature changes and the gravitational reaction of the radiation.
