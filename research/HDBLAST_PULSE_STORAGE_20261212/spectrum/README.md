# Can the particles have a spread of momenta?

Yes, for some spectra in this model. In the center run a distribution with comoving width 0.008 allows a first turnaround. At width 0.010 the scalar reverses before reaching the crest on its first attempt. These are two tested widths. Additional initial conditions, late-time release and later attempts after a reversal require separate tests.

| Width per component | Particle pressure / particle density at the end of the ascent test | Time from pulse tail to first bounce | Bounce radius |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 3.71677 | 4.59789 |
| 0.001 | 0.20420 | 3.68761 | 4.59844 |
| 0.005 | 0.32358 | 3.43072 | 4.60358 |
| 0.008 | 0.32938 | 3.14195 | 4.60949 |
| 0.010 | 0.32882 | First ascent failed | — |

At the three successful nonzero widths the particles start with very small pressure. As the scalar moves, their mass drops to about 1/798 of its starting value. Their pressure then becomes significant relative to the energy they still carry. The table uses the point at which the coupling shuts off, or the first velocity reversal for the failed example. The high pressure fraction belongs to the remaining particles alone. The total pressure also includes the scalar and radiation. At width 0.010 the field reverses at 0.00116198, short of the crest at 0.0012. Successful cases continue to receiver time 25 after the pulse tail in this test. [Data](results.json) · [Field evolution](../field/README.md)

## Momentum distribution and energy transfer

Each new packet has an isotropic Gaussian **number distribution** in three components of conserved comoving momentum. At radius $a_0=4.7$ each physical component would have standard deviation $m_0\sigma$, with $m_0$ the initial rest mass. The table reports $\sigma$. The spatial isometries of the homogeneous slice preserve the magnitude of each freely propagating particle’s comoving momentum even as the mass changes in time. A width $s=m_0\sigma a_0/a$ describes the physical distribution. The same comoving width for each injection and a common loss rate per receiver time preserve this shape. In particular the distribution is prescribed, without an assumption of thermal equilibrium. The number source is $F/\langle E_p\rangle$ with $E_p=\sqrt{p^2+m^2}$ and number average $\langle\cdot\rangle$.

Define $b=\langle p^2/E_p\rangle/\langle E_p\rangle$. For particle energy density $B$ the pressure is $bB/3$. With $c=-d\ln m/d\phi$ and $u=\dot\phi$, a single particle obeys $\dot E_p=-Hp^2/E_p-cum^2/E_p$. The particle energy and the force on the scalar follow directly,

$$
\dot B=F-[(3+b)H+\lambda]B-c(1-b)Bu,\qquad
\dot u=c(1-b)B-V'-(3H+\gamma)u.
$$

The energy passed to radiation remains $\lambda B+\gamma u^2$. Using $b$ in the particle pressure and in the scalar force preserves the total conservation equation. A momentum-dependent proper lifetime for each particle would require evolving the distribution itself.

## Exact evaluation and numerical checks

With $z=m^2/(4s^2)>0$, the average takes the form

$$
b=1-2z\left(1-\frac{K_0(z)}{K_1(z)}\right).
$$

To derive this form, set $J(\alpha)=\int_0^\infty e^{-\alpha p^2}dp/\sqrt{p^2+m^2}$, where $\alpha=1/(2s^2)$. Substitution $p=m\sinh t$ gives $J=e^z K_0(z)/2$ with $z=\alpha m^2/2$. The three-dimensional number measure gives $b=J''/(J''-m^2J')$. Differentiating and using $K'_0=-K_1$ and $K'_1=-K_0-K_1/z$ yields the stated ratio. The zero-width limit uses $b=0$. The modified Bessel functions here arise from the chosen momentum distribution. This calculation supplies no observational spectral fingerprint.

The code uses exponentially scaled Bessel functions, checks the dimensionless pressure moment by direct adaptive integration, and reruns the physical evolution with Gauss–Legendre integration over $0\le p/s\le10$ at 8, 16, 32 and 64 nodes. The 32-node differences from the exact calculation are below $4\times10^{-10}$ across the recorded comparison fields for widths 0.005 and 0.010. Time-step refinement changes those fields by less than $2\times10^{-11}$. [Reproduction code](check.py)
