# Null-clock check with the calibrated two-mode source

A second formulation follows the two initially outward-moving sources and their receiver on shared, outgoing null surfaces. The initial receiver radius is 4.7, each source radius is 0.999 times that value, and each source has the archived rest energy 0.978115 per unit solid angle. The initial radial derivative is 3.05535 in source proper time. This corresponds to an ordinary local speed of 0.537 times the speed of light relative to a static observer just inside the source. Gravity fixes this speed through the source junction. Its initial momentum is supplied as initial data.

We evolve the archived oscillator displacements and velocities directly, with the archived couplings, frequencies and two preparation angles. The dust shell loses half its initial energy into the gap according to that power history. After two donor periods the remaining oscillator power is switched off, and the source retains its residual rest energy. The receiver puts 98% of incoming power in a component with pressure equal to minus its density and 2% in radiation. The storage law is prescribed.

## Independent variables and balances

Use outgoing null time $u$, $ds/du=B_s$ for the source and $d\tau/du=B_w$ for the receiver. In terms of the source rest energy $E$ and radius $R$, evolve $b=B_s/E$ by

$$
db/ds=-R/E-2(\beta_i-v)/R^3.
$$

Reconstruct $\beta_i+v=E(b+2/R^2)$, $\beta_i-v=(1+R^2)/(\beta_i+v)$ and $\mu=4E(\beta_i-E/R^2)$ algebraically. The separate integral of $4P B_s\,ds$ checks the loss of gap mass. Here $P$ is the source’s single-face luminosity.

Let $V$ denote stored vacuum density, $j$ radiation density, $q=0.02$, and $W=1+V+j+H$. Evolve $a,W,V,a^4j$ using receiver proper-time derivatives

$$
\dot W=a^{-2}-2\mu/a^4-4Wj,\qquad
\dot V=(1-q)F,\qquad (a^4j)^{\cdot}=q a^4F,\qquad
F=2P(B_s/B_w)^2/a^3 .
$$

The gravitational junction checks the reconstructed $\mu$ using $a^4[H^2+a^{-2}-(V+j)(2+V+j)]$. A zero crossing of $H$ with positive slope locates the bounce. Both source and receiver remain timelike and separated in the sampled untrapped exterior up to that event.

| Preparation | First light, receiver time | Total received, per solid angle | Bounce, receiver time | Radius at bounce | Slope of H at bounce |
| --- | ---: | ---: | ---: | ---: | ---: |
| Center | 0.00100102 | 1.350515 | 2.666176 | 4.622090 | 0.00450765 |
| Offset | 0.00100102 | 1.350508 | 2.666392 | 4.622083 | 0.00450728 |

Each combined emission budget is 0.978115 in the local source frames. The receiver measures more energy because a moving source changes the frequency seen by another observer. The sampled minimum shell separation is 0.001710 or greater, and the maximum reference mass residual is below $10^{-12}$. These cases reuse the power envelopes. A scalar trigger sensitive to electromagnetic phase or polarization would require propagation of the field itself. [Solver](check.py) · [Machine-readable results](results.json)
