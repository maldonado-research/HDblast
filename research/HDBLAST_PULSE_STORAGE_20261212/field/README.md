# A field driven by a changing particle mass

The receiving shell starts empty at rest. Its radius is $a_0=4.7$ in units of the anti-de Sitter length. Each of two identical inner sources starts at $R_0=0.999a_0$ with a static-gap speed of about $0.5454c$ toward the receiver. The source’s rest energy per comoving solid angle, 0.97811515, and the two oscillator preparations are inherited from the earlier calibration. The junction fixes the magnitude of the starting velocity. Its outward sign is a choice of initial state. [Calibrated launch](../../HDBLAST_SOURCE_MOTION_TURNAROUND_20261210/calibrated/README.md)

## Energy supply and scalar dynamics

Each emitter sends half its rest energy toward the receiver with the archived two-mode power profile. Emission is truncated after two proper periods of the slower donor mode. The receiver clock is $\tau$, the source clock is $s$, and $g=ds/d\tau$ maps successive outgoing rays. The total incident power density is $F=2Pg^2/a^3$ for one emitter’s proper power $P$. The same signed source junction, recoil and Vaidya mass equations as in the earlier transport study propagate the pulse. We evolve the source velocity through its rapidity in the pure AdS interior, removing $\ln(E/E_0)$ analytically, where $E$ is the remaining emitter rest energy. [Source and sign conventions](../../HDBLAST_DEEP_EMITTER_TRANSPORT_20261210/finite/README.md)

We assume that the two incident beams are fully captured as a population of particles on the receiver. In the reference example these particles are born at rest in the receiver frame. Their mass $M(\phi)$ depends on a canonical scalar field initially at $\phi=\dot\phi=0$. As the mass falls, its loss drives the field uphill. The particles also decay with a constant receiver-frame rate $\lambda$, and the scalar dissipates at rate $\gamma$. Both loss channels feed a radiation fluid. In the cold case the equations use $u=\dot\phi$, particle energy density $B$, radiation density $r$, and $c(\phi)=-d\ln M/d\phi$.

$$
\dot B=F-(3H+\lambda+c u)B,\qquad
\dot u=c B-V'(\phi)-(3H+\gamma)u,\qquad
\dot r=\lambda B+\gamma u^2-4Hr .
$$

The local material energy is $e=B+u^2/2+V+r$. The pressure is $p=u^2/2-V+r/3$. The mass-transfer work, particle decay and scalar friction cancel exactly in $\dot e+3H(e+p)=F$. Both pressure and total energy gravitate through the five-dimensional junction. We use the preceding project normalization with critical tension and positive spatial curvature.

$$
H^2=e(2+e)+\mu/a^4-a^{-2},\qquad
\dot H=a^{-2}-2\mu/a^4-(1+e)(3B+3u^2+4r)-F.
$$

The source preparation and particle injection still need a microscopic model. A static positive potential by itself cannot feed this frictional radiation channel since the rate is proportional to $u^2$. Here the field keeps rolling after the crest. [Loading bounds](../bounds/README.md) · [Physical precedents](../literature.md)

## Potential and coupling choices

We selected the parameters by exploring trajectories that can climb the barrier while leaving enough potential energy to turn the shell. They are expressed in the project’s dimensionless field and time units. In particular, the height is close to the total received material density, and the steep climb is followed by a much longer, shallow descent. The successful examples test existence within this family. No measured input fixes these parameters.

| Quantity | Value |
| --- | ---: |
| Height $A$ | 0.01272 |
| Crest location $d$ | 0.0012 |
| Smoothing width $s_c$ | 0.00003 |
| Logarithmic mass slope $\kappa$ | 5500 |
| Particle loss rate $\lambda$ | 0.5 |
| Scalar damping $\gamma$ | 1 |
| Descending quadratic curvature $m^2$ | 0.0025 |

Write $f(x)=x^2(3-2x)$ and $L=\sqrt{2A/m^2}$. Up to $\phi=d$, take $V=A f(\phi/d)$ and $c=\kappa$. Across the next interval set $z=(\phi-d)/s_c$, $D=s_c(z^3-z^4/2)$, $V=m^2(L-D)^2/2$ and $c=\kappa[1-f(z)]$. Beyond it set $c=0$ and $V=m^2(\phi-\phi_f)^2/2$, where $\phi_f=d+s_c/2+L$. The potential and its first derivative are continuous. Its second derivative changes abruptly at the crest. The mass drops by a factor $\exp[\kappa(d+s_c/2)]\simeq798$ for a particle present throughout this excursion. Particles born later experience less change. The strength of the coupling and the sensitivity to momentum make the production assumptions consequential. [Momentum and capture tests](../scan/README.md)

## Clock and energy checks

The center pulse reaches the receiver at $\tau=0.00100102$ and ends at $\tau=0.00943223$. Use $t=0$ at this last arriving ray. The calculation separately tracks both copies’ delivered energy per unit comoving solid angle (1.350523 in the receiver frame), the source mass ledger, the shell constraint, and the ordering of the source and receiver.

| Center event | $t$ after pulse | Radius | Field potential / local material energy |
| --- | ---: | ---: | ---: |
| Pulse ends | 0 | 4.69951 | 71.82% |
| Field crosses the crest | 0.010808 | 4.69883 | 97.74% |
| Coupling goes to zero | 0.012514 | 4.69872 | 97.74% |
| Shell starts expanding | 3.71677 | 4.59789 | 95.04% |

The 26.11% kinetic share at pulse end allows the scalar to keep climbing. The minimum occurs at absolute receiver time 3.72620. The offset waveform turns at radius 4.597896. Until that turn the inward donor moves faster than the receiver. The donor speed starts below −0.489 at the last emission and becomes more negative. Since $e+p\le 2e$ after the pulse, $e\le e_T(a_T/a)^6$ during contraction, with $T$ the tail. Inserting the computed minimum radius in that bound and using $\dot a^2=a^2 e(2+e)+\mu/a^2-1$ gives an upper bound below 0.40 on the magnitude of the receiver’s inward speed for both preparations. At a common radius the radial speed in outgoing coordinates is strictly increasing in proper radial speed, so a first collision is excluded through the bounce. The radius separation persists during expansion. A falling source stays outside its horizon on each finite common outgoing cut. [Independent null-time solution](../independent/README.md)

At $t=25$ we switch the primary integration to the expanding Friedmann root, using the logarithms of the growth factor, distance to the second minimum, and radiation density. The ratio $u/(\phi_f-\phi)$ evolves without subtracting nearby field values. The other implementation integrates the acceleration independently. Both calculations give radiation equality near $t=2107.16$ and a local radiation share of 99.997% at $t=5000$. The residual particle density is positive and below machine range at these times. It appears as zero in the primary numerical records. The late-time proof retains a positive upper bound. [Late expansion](../late/README.md)

In the center solution the acceleration changes sign near $t=2104.34$ after about 75.67 e-folds of growth since the minimum. This is a homogeneous expansion calculation. Establishing a viable inflationary scenario would require a stability and fluctuation spectrum calculation including the short region of negative potential curvature and the coupling to matter. [Program](check.py) · [Full response and height controls](results.json)
