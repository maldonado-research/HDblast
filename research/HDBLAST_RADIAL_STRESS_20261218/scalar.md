# Tangential pressure from initially outgoing scalar data

A free radial massless scalar in flat spacetime with four spatial dimensions develops tangential pressure at first order in time. Its integrated outward current falls below the total energy only at second order. This gives a sharp square-root dependence of the integrated absolute pressure on the current deficit.

## Exact identities

Write $u=\partial_t\phi$ and $w=\partial_r\phi$. The wave equation and equality of mixed derivatives give
$$
 u_t=w_r+3w/r,\qquad w_t=u_r .
$$
The energy density, outward current and pressure in each tangential direction are $\rho=(u^2+w^2)/2$, $j_r=-uw$ and $p=(u^2-w^2)/2$. Define $(E,P,J)=\int_0^\infty(\rho,j_r,|p|)r^3\,dr$ per unit solid angle. Here $P$ sums radial projections of the current. The total vector momentum vanishes by spherical symmetry.

Direct differentiation gives
$$
 \partial_t(r^3\rho)+\partial_r(r^3 j_r)=0,\qquad
 \partial_t(r^3 j_r)+\partial_r(r^3\rho)=3r^2p .
$$
For smooth compact data the boundary terms vanish, hence $E'=0$ and $P'=3\int p r^2\,dr$.

Choose $x=2r-3$ and $f(r)=\exp(1-1/(1-x^2))$ for $|x|<1$, extended by zero elsewhere. At $t=0$ set $\phi=f$ and $u=-f'$, so $w=f'$, $p=0$ and $P=E$. At this instant
$$
 (u+w)_t=3f'/r,\qquad p_t=-3(f')^2/r .
$$
Smoothness and finite propagation give uniform Taylor remainders on a fixed annulus for short times. Using $||a|-|b||\le|a-b|$ and $E-P=\tfrac12\int (u+w)^2r^3\,dr$ gives, as $t\downarrow0$,
$$
 J=3t\int (f')^2r^2\,dr+O(t^2),\qquad
 E-P=\frac92t^2\int(f')^2r\,dr+O(t^3).
$$
Both coefficients are positive. No estimate $J\le C(E-P)$ with fixed finite $C$ holds even for this one solution at all sufficiently small positive times.

Cauchy–Schwarz applied to $2|p|=|u+w||u-w|$ gives $J^2\le(E-P)(E+P)$. For $I_k=\int (f')^2 r^k\,dr$, the ratio $J/\sqrt{(E-P)(E+P)}$ tends to $I_2/\sqrt{I_1I_3}$, about 0.97877 here. Taking successively narrower smooth bumps around a fixed positive radius makes this limiting ratio tend to one. Thus both the exponent and the constant in the square-root bound are sharp.

## Numerical check

Run `python3 -I -B scalar.py` with NumPy installed. The [script](scalar.py) evolves the first-order equations on $[1/4,11/4]$ using fourth-order centered differences and classical fourth-order Runge–Kutta. Each time step reaches at most eight grid cells. The numerical support stays clear of both boundaries, including the two extra steps for a centered five-point estimate of $P'$. Uniform radial sums include the volume weight. The deficit is evaluated from $(u+w)^2$ to avoid cancellation.

Composite Gauss–Legendre integration of the initial profile gives $E=23.556810580$. The last row below uses the same independent quadrature for the two limiting coefficients. The evolution rows use $\Delta r=1/4096$ and $\Delta t=1/16384$.

| Time | $J/t$ | $(E-P)/t^2$ |
|---:|---:|---:|
| $1/64$ | 41.803372 | 40.095360 |
| $1/1024$ | 42.913128 | 40.829259 |
| $1/4096$ | 42.935861 | 40.850498 |
| $1/16384$ | 42.941022 | 40.855566 |
| Initial-data limit | 42.942696 | 40.857234 |

At $T=1/64$ with $\Delta r=\Delta t=1/4096$, the calculation gives $J=0.6531776894$ and $E-P=0.00978890628$. Peak relative energy drift was below $2.5\times10^{-12}$. The difference between the numerical derivative of $P$ and the pressure integral at $T$ was below $3.4\times10^{-9}$.

At fixed $\Delta t=1/4096$, halving $\Delta r$ twice from $1/1024$ reduced successive relative field differences by a factor of 15.87. At fixed $\Delta r=1/512$, halving $\Delta t$ twice from $1/512$ gave a factor of 15.95. Comparisons use the volume-weighted $L^2$ norm of $(u,w)$ at $T$ on common nodes. These are empirical convergence tests. The short-time and sharpness statements follow from the identities above.
