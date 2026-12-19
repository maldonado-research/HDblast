# Can a spherical source supply enough radial modes?

[Study](README.md) · [Force supplement](force.pdf) · [Calculation](radial.py) · [Momentum integration](angular_check.md) · [Junction test](junction.md)

The [spectral comparison](aperture.md) treats the number of channels per area as a resource. Count them instead for a specific microscopic candidate. Assume independent free real massless scalar species, zero chemical potential, passive emission into vacuum and no independent waveguides, extra ports, incident fields or stimulation. Use the local high-frequency ray description. These are additional assumptions about the source.

## From the junction to a physical power

Let $R$ denote the AdS radius. Use $\hbar=c=k_B=1$ and $G_{ab}-6g_{ab}/R^2=8\pi G_5 T_{ab}^{\rm phys}$, with $G_5$ of length dimension three. In the [static shell normalization](../HDBLAST_STATIC_EMITTER_20261218/source.md), the dimensionless coupling is 6. Surface density is $6\Sigma/(8\pi G_5R)$ in physical units. The proper energy current per area at first return and the total power for **one** source of radius $eR$, $e=1.8$, are
$$
 J_*^{\rm phys}=\frac{6f_*}{8\pi G_5R^2},\qquad
 {\cal P}_*=2\pi^2(eR)^3 J_*^{\rm phys}
 =\frac{3\pi e^3f_*R}{2G_5},\qquad f_*\simeq0.17837454171.
$$
The other side has the same power requirement and its own ports. This is a local current. No redshift to infinity enters.

Each species supplies **one** outgoing scalar monopole on the whole three-sphere. Incoherent rays with positive energy and zero tangential stress must all be radial. Averaging angular directions cancels transverse vector momentum but adds transverse pressure. Assigning a new independent radial monopole to each surface patch would overcount the available modes of the same species. Granting even the monopole the full [ideal channel](modes.md) at temperature $T_*$, the ratio of radial capacity to required starting power is
$$
 K_0=\frac{N\pi T_*^2}{12{\cal P}_*}
 =\frac{\epsilon}{18 e^3 f_* X}\simeq\frac{\epsilon}{18.72505 X},
 \qquad X=RT_*,\quad \epsilon=NG_5T_*^3 .
$$
Here $N$ counts fields on a side. The weak collective gravitational coupling assumption $\epsilon\ll1$ and the short thermal wavelength assumption $X\gg1$ give $K_0\ll1$. **The radial thermal candidate already lacks the starting power.** The species scaling motivates this regime parametrically. No universal numerical cutoff for quantum gravity is assumed. A finite-wavelength scalar monopole may itself depart from null dust, so this is an optimistic ray comparison.

The $P=2$ [ideal channel history](aperture.md) would need $K\simeq31.35$. At its turn the top of the transmitted band is only about $0.002155 T_{\rm turn}$. Even the top would require $X\gg464$ for short wavelength in curvature units since $T_{\rm turn}\le T_*$. Combining just these necessary estimates with the monopole count would require $\epsilon\gg2.7\times10^5$, far outside the assumed weak hierarchy. A coherent classical field, a driven nonthermal source or confined modes need different power and entropy accounting.

## More modes bring less normal momentum

The degree $\ell$ scalar harmonics have eigenvalue $\ell(\ell+2)$ on the unit three-sphere, from the radial part of the flat four-dimensional Laplacian acting on homogeneous harmonic polynomials. Subtracting traces gives multiplicity $\binom{\ell+3}3-\binom{\ell+1}3=(\ell+1)^2$. At $x=\omega/T_*$ the local sine of the angle to the normal is $v=\sqrt{\ell(\ell+2)}/(eXx)$. Only $v\le1$ propagates. For one outward branch the normal velocity cancels the radial density of states in the energy current. This counts all locally propagating rays, ignoring any further transmission barrier, finite formation time or loss before arrival.

Put $H_0=\pi^2/6$. The maximum current in units of the target inside $v\le\eta$ is
$$
 M(\eta)=K_0\sum_{\ell=0}^\infty (\ell+1)^2
 \frac1{H_0}\int_{\sqrt{\ell(\ell+2)}/(eX\eta)}^\infty
 \frac{x\,dx}{e^x-1}.
$$
At zero take $M(0)=K_0$. If $M(1)<1$ the power is unavailable. For $K_0<1\le M(1)$ fill the smallest angles first up to $M(\eta_*)=1$. This maximizes normal stress at fixed energy by exchanging equal energy between rays. The minimum fractional shortfall in $T_{nn}$ relative to a radial beam of the same energy is
$$
 \Delta_{\min}=\int_0^{\eta_*} [1-M(v)]\,\frac{v\,dv}{\sqrt{1-v^2}} .
$$
Indeed at each $v$ at least $1-M(v)$ of the energy must lie above it, and the chosen cone attains all those lower bounds. Integrate the derivative of $1-\sqrt{1-v^2}$.

| $X$ at illustrative $\epsilon=0.01$ | Capacity over all angles divided by target | Minimum force loss |
|---:|---:|---:|
| 5 | below 1 | insufficient power |
| 10 | 1.571 | 26.566% |
| 30 | 14.137 | 5.298% |
| 100 | 157.068 | 1.037% |
| 300 | 1413.603 | 0.239% |

These are discrete angular counts with continuous radial frequencies. The small $X$ examples illustrate the formula where geometric optics itself is questionable. The [independent calculation](angular_check.md) integrates in normal momentum. The comparison fixes energy, so it need not satisfy a [stationary emitter junction](junction.md).

## A coarse analytic check

The number of modes below angular momentum $b$ is bounded by $1+b^3$. With largest admitted $n=\ell+1$ check $n=1,2$ directly. For $n\ge3$ the sum of squares is at most $(14/27)n^3$ by the polynomial formula, below $(n^2-1)^{3/2}$. Integrating at each frequency therefore gives
$$
 M(\eta)\le K_0[1+24\zeta(5)(eX\eta)^3/H_0].
$$
Let $\eta_0$ be where the right side reaches one. For a feasible cone with $K_0<1$ one has $\eta_0\le\eta_*$ and $\Delta_{\min}\ge0.3(1-K_0)\eta_0^2$ by integrating to $\eta_0$ with the denominator replaced by one. The continuum approximation uses the leading count $b^3/3$ at large $b$ and gives [the hemispheric power](cone.md). Its angular integral cannot count an isolated monopole.
