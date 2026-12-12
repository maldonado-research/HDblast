# A bound for every pulse width

For the specified trial species and peak field below, **the exact energy of the outgoing pairs exceeds 10.5 times the largest reference resistive loss at every positive pulse width**. The outgoing energy equals the peak stored electric energy at exactly one width, strictly between **18.970 and 18.974** in the dimensionless units used here. [Strict increase near and beyond the crossing](unique.md) establishes uniqueness. This sharpens the simpler [two-region estimate](bound.md).

The statement concerns a vacuum Dirac field driven by a homogeneous, externally maintained Sauter electric pulse in flat spacetime. The reference resistor acts on the same prescribed pulse in a separate calculation. For long pulses much of the final energy comes from acceleration. The calculation cannot identify how much energy must be paid at creation, how much has been paid at a particular intermediate time, or which field would result from a fixed dynamical source.

## Inputs

Take the [spectrum and measure](bound.md) with $q=0.303$, $m=0.000511$ GeV, $L=50\times10^{-6}/(1.973269804\times10^{-16})$ GeV$^{-1}$, $M_4=2.435\times10^{18}$ GeV and $E_0=(\sqrt6 M_4/L)\sqrt{2\times10^{-25}}$. This uses the purely electric equivalent of a comparison density in [the earlier wave study](https://doi.org/10.5281/zenodo.25134675). The decimal inputs define the example. The proof checks $0.28611890<\mu=m/\sqrt{qE_0}<0.28611891$ and $\Omega=\sqrt{qE_0}>1/560$ GeV. Set $T=\Omega\tau$ for $E(t)=E_0\,\mathrm{sech}^2(t/\tau)$. The width refers to $\tau$, not the full width at half maximum.

## Changing momentum coordinates

Write $P=(w_++w_-)/2$, $z=(w_+-w_-)/(2T)$, $y=T(P-T)$ and $d=1-z^2$. Then
$$
k=Pz,\qquad \mu^2+u^2=(P^2-T^2)d,\qquad
u\,du\,dk=(P^2-T^2 z^2)\,dP\,dz.
$$
At fixed $|z|<1$ the radial integration begins at
$$
y_0(T,z)=\frac{\mu^2/d}{1+\sqrt{1+\mu^2/(dT^2)}} .
$$
Symmetry in $k$ replaces $w_+$ by $P$. In the [exact spinor spectrum](bound.md) write $f=e^{-2\pi y}C$. The correction is
$$
C=\prod_{\pm}\frac{1-e^{-2\pi T^2(1\pm z)}}{1-e^{-2\pi[T^2(1\pm z)+y]}},
\qquad H_T(z)\le C\le1,\qquad
H_T(z)=\prod_{\pm}(1-e^{-2\pi T^2(1\pm z)}).
$$
With $R=\rho_{\rm out}/(E_0^2/2)$ this gives
$$
R=\frac{4q^2}{\pi^2}\int_0^1 dz\int_{y_0}^{\infty}dy\,
e^{-2\pi y} C
\left[T^2 d+(3-z^2)y+\frac{3y^2}{T^2}+\frac{y^3}{T^4}\right].
$$
All terms are positive inside the domain. This representation gives the analytical bounds and a separate numerical integration without overflow.

## Enclosing the integral

Consider $a\le T\le b$. For a lower bound on the integral over an angular bin, use its right endpoint for $z$, $H_a(z)$ for $C$, and $y_0(b,z)$ at the upper mass bound for the lower integration limit. This works because $y_0$ increases with $T,\mu,z$ on this half interval, and $H$ increases with $T$ and decreases with $z$. The positive powers of $T$ in the polynomial take $a$ and the negative powers take $b$. The final bin reaching $z=1$ can be discarded for a lower bound. For an upper bound use the left angular endpoint, $C\le1$, $y_0(a,z)$ at the lower mass bound, and the opposite choices for powers of $T$.

For $R/T$ use the same argument after dividing the polynomial by $T$. In either case the radial integral reduces to the exact moments
$$
M_j(v)=\int_v^\infty y^j e^{-\lambda y}\,dy,\quad
M_0=e^{-\lambda v}/\lambda,\qquad
M_j=(v^j e^{-\lambda v}+jM_{j-1})/\lambda,\qquad \lambda=2\pi .
$$
The [checker](enclosure.py) works with integer ratios. It brackets the square root using an integer square root and rounds the radial limit outwards to a multiple of $10^{-15}$. It uses $3.1415926<\pi<3.1415927$ with the appropriate sign in each bound. For $x\ge0$ and $n=2^{28}$ it uses
$$
\max(0,1-x/n)^n\le e^{-x}\le(1+x/n)^{-n}
$$
with repeated squaring, rounding each multiplication in the required direction at scale $10^{30}$. It rounds the complete bin contribution in the same direction before summing. The printed decimal values are for display. Comparisons use exact fractions.

### The reference loss

The [reference conductor](bound.md) with $\nu\le400000$ and $a_{\rm shell}\ge4.69$ has $R_{\rm Ohm}<0.000503\,T$. Use the following three checks on $R/T$, each divided by $0.000503$.

| Duration | Lower estimate | Method |
|---|---:|---|
| $0<T\le0.4$ | 14.93 | Short-pulse momentum estimate in [bound.md](bound.md) at 0.4, using $2\pi T\sqrt{\mu^2+T^2}<1.238$ |
| $0.4\le T\le2.5$ | 10.62 | 84 width intervals of length 0.025 and 48 angular bins |
| $T\ge2.5$ | 10.98 | $R>0.00221 T^2$ from the broad-pulse bound |

These conservative estimates prove the stated factor 10.5. No minimization on a sampled curve is required.

### The peak energy crossing

For $0<T\le0.2$, put $v=TP$ and return to the hyperbolic sines in $f$. The inequality $\sinh x\le x e^x$ bounds the numerator. For the denominator, $\log(\sinh x/x)$ is convex on $x>0$ since its second derivative is $1/x^2-1/\sinh^2 x$. Apply midpoint convexity at $\pi(v\pm T^2 z)$. The result is
$$
f\le \frac{\pi^2 T^4(1-z^2)e^{2\pi T^2} v^2}
{(v^2-T^4z^2)\sinh^2(\pi v)} .
$$
The energy measure contains $v(v^2-T^4z^2)/T^4$. Extending the integral down to zero and using $1/\sinh^2(\pi v)=4\sum_{j\ge1}j e^{-2\pi jv}$ gives
$$
R\le \frac{4q^2\zeta(3)}{\pi^4}e^{2\pi T^2}.
$$
For the checker use $\zeta(3)<2$ by integral comparison and $e^x\le1/(1-x)$ for $0\le x<1$.

| Duration | Certified comparison | Method |
|---|---:|---|
| $0<T\le0.2$ | $R<0.0101$ | Short-pulse upper bound |
| $0.2\le T\le1$ | $R<0.121$ | Upper moments with $z=0$ and radial limit zero |
| $1\le T\le15$ | $R<0.642$ | 64 angular bins |
| $15\le T\le18.970$ | $R<0.99992$ | 8,192 angular bins |
| $18.974\le T\le19.02$ | $R>1.00011$ | 8,192 angular bins |
| $T\ge19.02$ | $R>1.00026$ | Broad-pulse estimate in [bound.md](bound.md) |

The equality is a comparison with one energy scale. It is not an energy conservation violation or a prediction for when actual feedback begins.

## Two limits and a numerical check

For each $v>0$ and $0<z<1$, the short-pulse upper estimate without the exponential becomes exact in the limit $T\to0^+$. The same bound supplies an integrable majorant. At fixed $y,z$ as $T\to\infty$, $C\to1$ and $y_0\to\mu^2/(2d)$. The exponential times a cubic dominates the integral divided by $T^2$ for $T\ge1$. Thus
$$
\lim_{T\to0^+}R=\frac{4q^2\zeta(3)}{\pi^4}\simeq0.00453180,\qquad
\lim_{T\to\infty}\frac{R}{T^2}=\frac{2q^2}{\pi^3}\int_0^1 d\,e^{-\pi\mu^2/d}\,dz\simeq0.00277204 .
$$
The first limit uses arbitrarily high momenta as the duration shrinks. Holding a finite momentum cutoff fixed gives a different problem.

[Spectrum code](spectrum.py) evaluates both number density in units of $\Omega^3$ and energy. For the number, omit $P$ in the symmetric energy integral and use the two-spin measure $u\,du\,dk/(2\pi^2)$. The code integrates over $y$ first as an outer variable, with $0\le z\le\sqrt{1-\mu^2/(2y+y^2/T^2)}$. A squared substitution resolves the radial endpoint. Increasing both orders from 160 to 260 and extending the upper $y$ limit from 10 to 14 changes the results by less than $6.3\times10^{-11}$ in relative terms on the [grid](spectrum.json). An independent finite-box calculation in $u,k$ at 320 nodes per axis differs by less than $2.4\times10^{-8}$ for the tested widths from 0.01 to 32. These are numerical diagnostics. The bounds above do not use those integrals.

For the local comparison take $|k|<T$ and $f_{\rm local}=\exp[-\pi(\mu^2+u^2)/(1-k^2/T^2)]$, zero outside. Use the same final accelerated energy as in the exact calculation. This is the locally constant occupation approximation for a monotone potential. The code integrates the transverse exponential by Gauss–Laguerre quadrature. See [sources](sources.md). A local comparison of final energy does not test the sign of the current at earlier times.
