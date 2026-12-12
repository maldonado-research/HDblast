# Following the return to its source

The [equations for the two surfaces](../donor.md) require the power that gets back to the donor and the rate at which its clock appears to run at the wall. These quantities now come from the evolving gap between the two surfaces. We start with the [same source, geometry and field](../../HDBLAST_RESONANT_CAPTURE_20261212/live/) as the earlier test. In particular the response has $X=10^6\phi$ and

$$
b(\phi)=95(X^2+0.1^2)^{-0.1}/[1+(X/69)^2].
$$

Both sides are identical. We follow one gap. The energy ledgers at the receiver count both sides, while the donor ledger refers to a single emitter. No extra factor of two belongs in the proper energy of that emitter.

## Coordinates and ray equations

Use $s$ for the proper time of a donor at emission of an outgoing ray. Use $y$ for the receiver proper time at departure of a returning ray, starting at first light. In the conventions of the [second solver](../rays/), the metric on the two radial directions is $-\Omega^2 ds\,dy$. Set

$$
A=-2\rho_s/\Omega^2,\quad C=2\rho_y/\Omega^2,\quad
f=1+\rho^2-\mu/\rho^2=\Omega^2 A C.
$$

Write $y=Y(s)$ for the receiving wall and $y=D(s)$ for the donor after it meets the first return. The outgoing clock ratio is $g=1/Y'=C_w/W_+$ and the incoming ratio is $D'=A_d/B_-$. Here $W_\pm=a(1+e\pm H)$, $B_\pm=\beta_g\pm v$ at the corresponding endpoints. We use the following four equations,

$$
\partial_s\rho=-f/(2C),\qquad
\partial_s\log A=4P(s)C/(\rho^2 f),\qquad
\partial_y\mu=4q(y)A,\qquad
\partial_y\log C=-4q(y)A/(\rho^2 f).
$$

Here $q=a^3 L/2$ is the power sent back by one face, distinct from the signed donor signal. $P$ is outgoing power in the donor frame. The initial data for a returning ray are $\rho=a$, $A=W_-$ when it leaves the wall. At the donor $\mu=\mu_d$, $C=B_+$. We set $q=0$ ahead of the first return, where the mass is constant on a given outgoing ray. The local mass in the overlap varies along both families of rays.

## Discretization

[check.py](check.py) labels a returning ray by the outgoing label $z$ at which it was launched, so $y=Y(z)$. The grid has $s_i=s_{\rm end}(x_i/8+7x_i^2/8)$ with $x_i=i/N$. Using the same grid for $z$ resolves the leading edge. The procedure on each cut is as follows.

1. Integrate the previous return rays along $s$ and add one new ray at the current wall. Recover donor proper energy as the exact oscillator energy plus the integral of absorbed power. The regular rapidity is $\alpha=\operatorname{asinh}(v/\sqrt{1+R^2})-\log(E/E_0)$. Its equation is $\alpha'=-R\beta_i/(1+R^2)-2E/R^3-2Q/E$ with $Q$ the absorbed power.
2. Locate the donor at $\rho=R$ by local cubic interpolation in radius. At a hit evaluate $Q=q(D)(A_d/B_-)^2$. The code interpolates the **signed** amplitude before squaring. This avoids negative received power near a zero. The array Q holds the departure amplitude. The variable received is $Q$ in the donor equation.
3. Integrate the last two ray equations in the departure coordinate with $dy=Y'(z)dz$. Subtract the cumulative values at the donor from those at every ray. The extension of earlier rays beyond a hit is only for interpolation and integration with a moving lower limit. It is excluded from the physical gap. Before the first hit, both primitives start at zero at the front.
4. Update the wall clock, the signed incident amplitude and the storage field. The newest value of $q$ depends on the same clock. An Adams–Bashforth prediction and two Adams–Moulton corrections update the fields and endpoint source together. We use up to four time levels with shorter formulas for young rays. Cumulative integrals use trapezoids with endpoint derivative corrections.

An overlap can change the clock even before a return reaches the donor. The earliest returning ray itself travels through the outgoing-only solution on its leading side. The [clock checks](../clocks.md) use these facts separately.

## Numerical checks

[results.json](results.json) contains 2,048, 4,096 and 8,192 step calculations and a 2,048 step control with complete retention. The latter sets $L=0$ and reassigns the mismatch to radiation, as in the previous study. We track the angular junction residual in mass units, both mass evolution equations and

$$
 a^3 e = W-\int a^3 L\,dy-\int p\,d(a^3),\qquad W=\int a^3 F\,dy .
$$

The work key includes the minus sign. The record also gives $I$ of the [energy budget](../donor.md), and cross, the integral of $4P(B_+-C_w)$ over donor time. The latter measures how much less the outgoing stream reduces the mass at the wall due to the attenuation across each cut. It has mass units and is distinct from received energy. The radial check compares a centered fourth-order difference against $\partial_z\rho=fY'(z)/(2A)$ at interior points on every 32nd cut. Subtracting nearly equal radii limits that diagnostic at fine spacing. The [second implementation](../rays/) uses a different integral formulation to check both radius and mass throughout the region.

The fine profile stores 129 display samples. In order they are donor time, receiver time since first light, receiver and donor radii, extrapolated front radius minus donor radius, incident amplitude, returning power density, absorbed proper power per donor, incident and returned energy integrals, absorbed proper energy per donor, $g$, outward optical depth, wall minus donor mass, field position, expansion rate, field velocity, retained radiation density and the label $z$ of the ray hitting the donor (zero before a hit). The front radius after the first contact is a numerical extension. Use the full evolved ledgers for energy. The display samples alone miss sharp features.
