# Null-clock check of the limited carrier band

This calculation follows light rays from both donor preparations independently of the source-clock implementation. It recomputes the particle energy and the required carrier at the evolving receiver. The inputs are the same pulse shapes, scalar potential, decay and damping coefficients used for the earlier cold-particle experiment. [Earlier pulse and field definitions](../../HDBLAST_PULSE_STORAGE_20261212/independent/README.md) · [Current implementation](check.py)

| Preparation | Mass ratio | Comoving momentum | Energy routed directly into radiation | First ascent | Time from tail to bounce |
| --- | ---: | ---: | ---: | --- | ---: |
| Center | 4.18 | 0.005 | 0.001372% | Passes crest | 3.560964 |
| Center | 4.18 | 0.010 | 0.001367% | Passes crest | 3.333456 |
| Center | 4.18 | 0.015 | 0.001359% | Reverses below crest | — |
| Offset | 4.18 | 0.005 | 0.001533% | Passes crest | 3.560280 |
| Offset | 4.18 | 0.010 | 0.001527% | Passes crest | 3.331918 |
| Offset | 4.18 | 0.015 | 0.001518% | Reverses below crest | — |
| Center | 4.20 | 0.005 | 2.009585% | Reverses below crest | — |
| Center | 4.20 | 0.010 | 2.030895% | Reverses below crest | — |
| Center | 4.20 | 0.015 | 2.065931% | Reverses below crest | — |
| Offset | 4.20 | 0.005 | 0.001503% | Passes crest | 3.560292 |
| Offset | 4.20 | 0.010 | 0.001497% | Passes crest | 3.331933 |
| Offset | 4.20 | 0.015 | 0.001488% | Reverses below crest | — |

The offset case at mass ratio 4.20 and momentum 0.015 passes almost all the energy into pairs but reverses at field displacement 0.00116872 before the crest at 0.0012. Relativistic particle momentum changes the scalar force as well as the pressure. Energy admitted into the pair channel alone cannot determine the outcome. Failed first-ascent calculations end at the field reversal. Successful calculations continue for 25 receiver time units after the pulse tail.

## Which energy enters the particles?

Let $U$ be outgoing null time and $B_s=ds/dU$, $B_w=d\tau/dU$ the emission and reception clock factors. The frequency ratio is $g=B_s/B_w$. The solver evolves both oscillator modes, the donor radius and $B_s/E$ directly, together with the receiver radius and $W=1+e+H$. Here $E$ is donor proper energy, $e$ the local receiver matter density and $H$ the receiver expansion rate. The clocks and both-face flux obey

$$
B_w=aW,\qquad F=2P g^2/a^3,\qquad dD=2P g\,ds ,
$$

where $P$ is the outward power of each donor. The radiation share in the table is the integral of $dD$ over forbidden intervals divided by all $D$, measured in the receiver frame. All arriving energy enters the gravitational equations.

For comoving parameter $q$ and mass ratio $\mathcal R$ define $y=m(\phi)/m_0$, $p=q\,4.7/a$, $\mathcal E=\sqrt{y^2+p^2}$, and $b=p^2/\mathcal E^2$. The idealized carrier selection rule accepts a pair if $1\le k=\mathcal R\mathcal E/g\le4$. Write $I$ for this indicator. This kinematic switch assumes perfect conversion whenever the carrier fits the band. The code follows the number of particles per unit solid angle times the initial particle mass, $J$, so that $B=J\mathcal E/a^3$ is the particle energy density. With scalar speed $u$, mass coupling $c=-d\ln m/d\phi$, and radiation density $r$, the receiver-clock equations include

$$
\dot J=a^3 I F/\mathcal E-\lambda J,\qquad
(a^4r)^{\cdot}=a^4[(1-I)F+\gamma u^2+\lambda B],
$$
$$
\dot u=c(1-b)B-V'-(3H+\gamma)u,\qquad
\dot W=a^{-2}-2\mu/a^4-W[3u^2+(3+b)B+4r].
$$

The $1-b$ factor follows by differentiating the particle energy with respect to its scalar-dependent mass. The $b$ pressure term in the last equation follows from redshifting the physical particle momentum. Multiplying the receiver derivatives by $B_w$ advances the same null cut as the emitter.

## Thresholds and checks

At mass ratio 4.20 the center carrier crosses the upper bound twice, then crosses the lower bound near the end. For momentum 0.005 the first and second switches occur at donor times 0.00156829146 and 0.00168589887, when substantial power is still arriving. The remaining nine trajectories each have only the late lower-bound switch. These include three cases where insufficient energy reaches the scalar to cross the crest.

The solver stops at each crossing, reverses the direction of the next relevant threshold search and restarts with the new source terms. It samples the required carrier throughout each segment, halves the maximum step on replay, and checks the switch count, crossing locations, receiver junction, gap-mass loss, shell ordering and exterior lapse. The records give absolute receiver times and times measured from the end of the pulse. The bare momentum keys use mass ratio 4.20. The suffix `_R4.18` selects the other ratio. Run `python -I -B check.py --research ../.. --output /tmp/carrier-null.json` from this directory. [Numerical records](results.json)
