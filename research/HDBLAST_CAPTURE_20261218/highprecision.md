# Independent numerical check of the recoil calculation

Run [highprecision.py](highprecision.py) beside [capture.csv](capture.csv) and [times.py](times.py) with Python 3 and mpmath. The reference run used mpmath 1.3.0 and 50 decimal digits of working precision.

~~~sh
python3 -I -B highprecision.py
~~~

The checker reconstructs all 44 entries for a source coupling $\lambda=2$, excitation offset $1$ and half-splittings $0$ and $0.00125$. It tests energy $2.25$ and the uniform packet from $2.24$ to $2.26$. The intervals come from [capture.py](capture.py). This separate calculation tests their consistency numerically.

## Return counts and poles

For cubic adjacency $\mathcal A$, compute $M_{2n}=\binom{2n}{n}\sum_{j=0}^n\binom nj^2\binom{2j}j$ directly, with odd counts zero. For $x=y/a>0$ use the first 351 terms of

$$
 W(-y)=\sum_{n\ge0}\frac{M_{2n}}{36^n(1+x)^{2n+1}} .
$$

For positive splitting, find the zero of the two-donor determinant and differentiate the two diagonal entries $F_\pm(-y)$ numerically with respect to $y$. Their weighted mean with the squared components of the unit donor direction is the reciprocal of the bound state's donor probability. This gives the weight and odd spectral mass in the [threshold calculation](threshold.md).

At exact symmetry the checker evaluates the candidate gamma product

$$
 \frac{\sqrt6}{32\pi^3}\prod_{j\in\{1,5,7,11\}}\Gamma(j/24)
$$

and compares it with the direct integral $\int_0^\infty[e^{-t/3} I_0(t/3)]^3dt$. The latter follows from the Laplace representation of the reciprocal lattice dispersion and the angular integral for the modified Bessel function $I_0$. Substituting $t=[s/(1-s)]^2$ gives a finite integrand at both endpoints. The script requires agreement within $10^{-35}$. The gamma product is used only as a numerical check. The rigorous [Watson bounds](watson.md) use integer return counts.

## Packet currents

Propagate powers of $2400(H_h-a)$ directly on two integer donor amplitudes and two polynomials in adjacency. Factor the common $2400g$ out of each lattice amplitude. A lattice step multiplies the polynomial by $-192\mathcal A$ and adds the current donor amplitude. The return term in each donor update uses the parity moments $M_i\pm M_{i+1}/6$ times $(2400g)^2=345600$. The checker compares the odd moments through degree 180 exactly against the convolution recurrence in [times.py](times.py).

Use the moments through degree 210 for the inverse root $L=\int (E-1-e)^{-1/2}d\rho_h(e)$ and its centered first moment $L_1=\int(e-a)(E-1-e)^{-1/2}d\rho_h(e)$. Recover $Y=(E-1-a)L-L_1$ and the deposited energy from $(1+a)L+L_1$ times the [scattering prefactor](scattering.md). Obtain total excitation by subtracting the two vacuum currents from one. A 24-point Gauss–Legendre rule gives the packet mean.

All 362 integer moment comparisons matched and all 44 numerical predictions fell inside the stored intervals. The high-precision root search and integration have no certified error bound of their own.
