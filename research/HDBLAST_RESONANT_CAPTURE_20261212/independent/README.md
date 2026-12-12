# Solving the two clocks on the same light rays

We propagated the source oscillators, both surfaces and the receiving field along common outgoing light rays. Both source preparations put enough energy into the field for it to reach the crest after the last light ray, followed by a change from contraction to expansion. This checks the numerical consequences of the specified local coupling. The calculation assumes that energy left in the outgoing signal is reprocessed into radiation on the shell.

## What happens to the energy?

The table uses the receiver clock, with elapsed time zero at the end of illumination. Each column uses the same coupling function before and after the pulse. The initial data differ in how the donor energy is divided between the two modes.

| Quantity | Center | Offset |
| --- | ---: | ---: |
| Incident energy per unit solid angle | 1.350531 | 1.350525 |
| Energy to radiation through the mismatch channel during illumination, as a fraction of incident energy | 0.2925% | 0.4100% |
| Energy to radiation through scalar friction over the same interval | 0.8592% | 0.8552% |
| Potential share of local material energy at last light | 84.866% | 84.797% |
| Elapsed time at the crest | 0.009126 | 0.009393 |
| Elapsed time when the field enters the descending quadratic region | 0.010966 | 0.011344 |
| Elapsed time at the first turn toward expansion | 3.631447 | 3.583368 |
| Minimum shell radius | 4.599860 | 4.600828 |
| Elapsed time at the end of accelerated expansion | 2104.711 | 2104.961 |
| Elapsed time when radiation reaches half the material energy | 2107.529 | 2107.779 |
| Local radiation share at elapsed time 5000 | 99.99706% | 99.99706% |

The first two percentages measure integrated channels weighted by the instantaneous volume. The local energy shares use a single time and exclude the tension. Compression and expansion do work on the different components, so integrated shares and local shares need not coincide.

## An independent choice of variables

Use outgoing null time $U$ as the common integration variable. The source and receiver clocks obey $ds/dU=B_s$ and $d\tau/dU=B_w$. We integrate the real oscillator equations, the donor radius and its focusing variable $B_s/E$ directly. Here $E$ is the proper donor energy. The implementation shares the initial first-ray equation and potential with the [earlier null-clock study](https://github.com/maldonado-research/HDblast/blob/d4de9f71170d31c68830614d1de9843baedccf23/research/HDBLAST_PULSE_STORAGE_20261212/independent/check.py). The present transfer law drives the scalar directly.

Let $a$ be the shell radius, $u=\dot\phi$, $r$ the radiation density and $H=\dot a/a$. A dot denotes receiver proper time. Define $e=V+u^2/2+r$, $p=-V+u^2/2+r/3$, $W=1+e+H$ and $B_w=aW$. From the donor velocity components of the oscillator state, with weighted sum $\sigma$, construct the signed incident amplitude

$$
j=-\frac{B_s}{B_w}\sqrt{E_0/a^3}\,\sigma .
$$

The donor power per copy is $P=E_0\sigma^2/2$, hence $j^2$ includes both copies. After the source cutoff $j=0$. The dimensionless field coordinate $X=10^6\phi$ sets $b=95(X^2+0.1^2)^{-0.1}/[1+(X/69)^2]$. With $\gamma=1$ and bulk mass parameter $\mu$, the evolved combinations satisfy

$$
\dot W=a^{-2}-2\mu/a^4-W(3u^2+4r),\qquad
\frac{d(a^3u)}{d\tau}=a^3[b(2j-bu)-\gamma u-V'(\phi)],
$$

$$
\frac{d(a^4r)}{d\tau}=a^4[(j-bu)^2+\gamma u^2].
$$

The explicit incident flux cancels from the $W$ equation. Multiplication by $B_w$ advances these variables on the same null cut as the donor. Separate integrals follow the delivered energy $\int 2P B_s^2/B_w\,dU$, mismatch $\int a^3(j-bu)^2d\tau$, friction $\int a^3\gamma u^2d\tau$ and pressure work $\int 3Ha^3p\,d\tau$. We check that the first equals $a^3e$ plus pressure work, starting with an empty receiver. The mismatch channel includes $b^2u^2$ after the pulse even though the driving term has ended.

The code checks both surface ordering and the exterior metric signs through elapsed time 25. It monitors the bulk mass loss and the independent receiver constraint $H^2+a^{-2}=e(2+e)+\mu/a^4$. To follow the expanding shell beyond 25, it uses $\log a$, $H$, distance from the potential minimum, $u$ and $\sqrt{2r}$, with the acceleration equation

$$
\dot H=e(2+e)-\mu/a^4-(1+e)(3u^2+4r)-H^2.
$$

The gravitational constraint is checked separately throughout this continuation. The largest residual divided by $H^2+a^{-2}$ was below $2\times10^{-14}$ in the two refined calculations. Repeating both histories with smaller maximum steps and tighter tolerances changes the reported event quantities by less than $5\times10^{-9}$ when each difference is divided by the larger of one and the absolute refined value.

Run the [solver](check.py) from this directory with `python -I -B check.py --research ../.. --output /tmp/resonant-null.json`. [Numerical records](results.json)
