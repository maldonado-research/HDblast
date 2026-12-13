# A numerical check of the linear electric response after contact

The [spectral bounds](spectral.md) apply continuously in time. This calculation checks the size of the response, resolves a short transient and tests the formulas by independent routes.

Use $\mu=.28611890789888017$, $q=.303$, $R=10^6$, and $c=12/(4.69999989339909\times452540941.5)$. The last expression uses the short wave with a representative conversion factor inside the archived enclosure. Both positive harmonics satisfy the more general analytical bounds. Set $f=0$, $y(0)=0$ and $d_0=-cx_0/C_K$, with any nonzero magnetic seed $x_0$ at first order. The tabulated quantity is $d(\eta)/d_0$ for the frozen vacuum model. It is a normalized acceleration and is independent of the size of that seed.

| Conformal time $\eta$ | $K=10^6$ | $4\times10^6$ | $10^8$ | $2.5\times10^{10}$ |
|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 | 1 |
| $10^{-8}$ | .99999984157 | .99999984122 | .99999984045 | .99999984035 |
| $10^{-6}$ | .99865785838 | .99865723337 | .99865721656 | .99865721654 |
| $2\times10^{-6}$ | .99666977399 | .99667044982 | .99667047381 | .99667047384 |
| .1 | .98014743521 | .98014743522 | .98014743522 | .98014743522 |
| 3 | .97628719912 | .97628719912 | .97628719912 | .97628719912 |
| 300000 | .97689659466 | .97689659466 | .97689659466 | .97689659466 |
| 906000 | .97688525131 | .97688525131 | .97688525131 | .97688525131 |

The first radius is a reference at the edge of the prepared band. It lies below the radius used in the earlier nonlinear shell bound. At $\eta=10^{-8}$ the two largest radii differ by about $9.81\times10^{-11}$, compared with a rigorous bound of $1.8\times10^{-10}$ over the entire interval. The differences can change sign. Equal rounded entries at later times do not show equality of the exact responses.

## A sensitivity hidden by the acceleration

The normalized response $\psi=d/d_0$ has the initial curvature
$$
 -\psi''(0)=\frac{c^2+\int_0^R W(r)\Omega_r^2\,dr}{1-a\log K}
 =\frac{c^2+2aR^3/\sqrt{R^2+\mu^2}}{1-a\log K}.
$$
This follows from the coefficient of $1/z$ in $T_K(z)$ at large positive $z$ for fixed finite $K$. The integral is evaluated by differentiating $r^3/\sqrt{r^2+\mu^2}$. Equivalently this is the second moment of the cosine spectrum. Between $10^8$ and $2.5\times10^{10}$ the magnitude of this curvature increases by about **0.889%**. The uniform bound for $\psi$ does not transfer to its second derivative. The denominator also indicates why high time derivatives become delicate as the critical radius is approached.

## Verification

Run the two files from the study directory with NumPy and SciPy installed.

~~~sh
python -I -B spectral.py
python -I -B numeric.py
~~~

The [numerical checker](numeric.py) compares against [the stored table](numeric.json), which contains 14 fixed times at each of four cutoffs and six additional checks per cutoff at fixed scaled times. The following are observed discrepancies for these test cases. The analytical bounds do not use them.

1. **Oscillatory quadrature.** Approximate the continuous density on intervals that contract geometrically toward $M,U,V$ by Legendre interpolation at Gauss points. For a panel of center $m$ and half-width $h$, integrate the oscillatory factor by the identity $\int_{-1}^1 P_n(x)e^{ikx}dx=2i^n j_n(k)$, with $k=h\eta$, including the phase $e^{im\eta}$ and the factor $h$. Use $C_K/P_K$ and $c/\sqrt{P_K}$ for the low pole weight and frequency. The replacements affect the response by less than $10^{-17}$ over the stated interval by the pole estimates. Omit the isolated upper pole using its bound in the spectral proof. The degree-23 quadrature uses a relative endpoint scale $2^{-40}$. Switching to degree 13 and scale $2^{-32}$ changes the 56 time values by less than $8\times10^{-13}$. The fine rule reproduces the second moment within $6\times10^{-12}$ relative error.

2. **Independent time equations.** Substitute $r=\mu\sinh t$ and discretize $W\,dr$ separately on either side of $R$ with 144 Gauss points per interval. Each oscillator obeys $b_r''=\Omega_r^2(\psi-b_r)$ with $b_r(0)=\mathbf 1_{r\ge R}$ and $b_r'(0)=0$. Include another variable $b_c''=c^2\psi$ with zero initial data for the restoring term. Use $\psi=(C_K-\int_0^K W b_r\,dr-b_c)/(1-a\log K)$. The code integrates directly through $\Omega_K\eta=32$ with DOP853. At six scaled times the result differs from the spectral computation by less than $5\times10^{-14}$. Changing from 144 to 96 nodes and relative tolerance from $10^{-12}$ to $10^{-10}$ changes the output by less than $3\times10^{-13}$. This direct check covers only the initial interval.

3. **Transform test.** At ten Laplace frequencies per cutoff, including two complex values and one at $s=c$, integrate $s^2/(s^2+\nu^2)$ against the spectrum. The values agree within $5\times10^{-14}$ in absolute terms with the transfer function using 256 independent radial Gauss nodes per interval. This checks a range of time scales without integrating stiff oscillators through the full conformal interval.

These examples probe a linear response about the undriven vacuum. They do not propagate a time-dependent scalar field or a magnetic force on the fermions, and they cannot establish regulator independence for a coupled nonlinear evolution.
