# A second solution using null time and the particle count

Starting from the two archived oscillator preparations, this calculation follows the emitting and receiving shells on shared outgoing light cones through the minimum radius and into expansion. It then solves the acceleration equation with an independently evolved expansion rate. The same input pulse, field potential and decay coefficients are used in both formulations. The comparison tests numerical consistency of a common model. [Primary calculation](../field/README.md) · [Independent implementation](check.py)

| Receiver event | Center preparation | Offset preparation |
| --- | ---: | ---: |
| Pulse tail, absolute receiver time | 0.00943223 | 0.00942258 |
| Time from tail to crest | 0.01080814 | 0.01082182 |
| Time from tail to minimum radius | 3.71676691 | 3.71658260 |
| Minimum radius | 4.59789146 | 4.59789584 |
| Time from tail to radiation exceeding the rest of the local matter | 2107.15742 | 2107.15814 |
| Radius 5000 time units after the tail | 1.43764 × 10³⁴ | 1.43793 × 10³⁴ |
| Radiation share of local matter then | 99.99706% | 99.99706% |

The time and radius units are the same as in the primary calculation. The field reaches the crest **after** the incident pulse ends. At the end of the pulse the scalar still has kinetic energy and some cold particles remain. The initial loading interval alone therefore does not determine whether the trajectory reaches the crest.

## Common outgoing clock

Write $U$ for outgoing null time, $s$ for the source clock, $\tau$ for the receiver clock, $E$ for source rest energy and $R$ for source radius. The direct integration of the two donor oscillator pairs fixes their loss and the local luminosity $P$. For $v=dR/ds$ and $\beta_i=\sqrt{1+R^2+v^2}$, the source clock factor $B_s=ds/dU$ and the source focusing variable $b=B_s/E$ obey

$$
\frac{db}{ds}=-\frac{R}{E}-\frac{2(\beta_i-v)}{R^3},\qquad
\beta_i+v=E(b+2/R^2),\qquad
\beta_i-v=\frac{1+R^2}{\beta_i+v}.
$$

They give the gap mass $\mu=4E(\beta_i-E/R^2)$. An independent integral of $4PB_s^2$ in null time checks the loss of that mass. The source is held at its remaining rest energy once the two-period emission finishes, and its radius keeps evolving. [Source junction and prior null-clock conventions](https://github.com/maldonado-research/HDblast/tree/71be2a9212ba8e768ce116c7927e2b8a8465d7f1/research/HDBLAST_SOURCE_MOTION_TURNAROUND_20261210/original_cross)

The receiver carries the homogeneous scalar with velocity $u=\dot\phi$, cold material with density $B$, and radiation with density $r$. Dots denote receiver proper-time derivatives. Set $e=V+u^2/2+B+r$, $W=1+e+H$ and $B_w=d\tau/dU=aW$. Both beams together supply $F=2P(B_s/B_w)^2/a^3$. For the field-dependent mass, write $C(\phi)=\int_0^\phi c(x)\,dx$ so that $m(\phi)=m(0)\exp(-C)$. Evolving $J=a^3 B\exp(C)$ tracks the comoving cold particle count multiplied by $m(0)$. The receiver equations then include

$$
\dot J=a^3F\exp(C)-\lambda J,\qquad
(a^4r)^{\cdot}=a^4(\gamma u^2+\lambda B),\qquad
\dot W=a^{-2}-2\mu/a^4-W(3u^2+3B+4r).
$$

The incident flux cancels directly from $\dot W$. The code reconstructs $H=W-1-e$, finds the upward zero of $H$, and continues with both shells until $H=0.003$. The gap stays open and both surfaces stay exterior on the sampled null cuts. The mass balance and receiver junction residuals are recorded for each preparation.

## Later expansion

On the descending quadratic branch we evolve $\log a,H,\phi_f-\phi,u,\log B,\sqrt{2r}$ with $\phi_f$ the final potential minimum. The expansion equation is

$$
\dot H=-H^2+e(2+e)-\mu/a^4-(1+e)(3u^2+3B+4r).
$$

The residual $H^2+a^{-2}-\mu/a^4-e(2+e)$ is monitored relative to $H^2+a^{-2}$. The maximum sampled relative residual is below $4\times10^{-14}$ in both reference runs. Agreement of the late radius with the primary solution is within $5\times10^{-10}$ fractionally at elapsed time 5000. The late dust density is too small for direct floating-point representation. Its natural logarithm remains in the records, about −2742 at the end, so the recorded zero density is a numerical underflow. [Numerical records](results.json)

From this directory run `python -I -B check.py --research ../.. --output /tmp/independent-storage.json`. It reconstructs the pulse from the earlier calibration files and repeats both preparations at two numerical tolerances. The radiation fraction here uses the matter on the receiver above tension. It supplies no temperature or particle distribution.
