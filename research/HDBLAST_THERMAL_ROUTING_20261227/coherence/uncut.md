# The cost of feeding the selector at every degree

[Beam calculation](../beam.md) · [Crossed paths](../cascade/README.md) · [Rational checks](uncut.py)

**Removing the degree cutoff in the crossed design breaks the stationary pressure test at source age 0.10001.** Feeding every degree through the same upstream power fraction and the same family of high-pass selectors requires more than $0.001 J$ in the selectors alone. Even the finite extra block $1300000<n\le4000000$ by itself costs more than $0.00025 J$. The available inventory for the entire network is below $0.0002435 J$. Here $J$ is outward power per area, $n-1$ is the harmonic degree and time uses the source units of the beam calculation.

The [reversed reciprocal filter](../beam.md) inherits the same exclusion because its storage per incident power is even larger at the same settings. The forward reciprocal filter avoids this lower bound.

Keep the crossed paths, the order-12 selector per harmonic copy, vacuum auxiliary inputs and the same shell pressure law. Require the original total power and mean normal momentum. Admit the same fraction $\beta>0$ of each hot input **before** its selector, independent of frequency and degree. Take $1.06 f\le Q\le1.40 f$. The [frozen launch enclosure](../../HDBLAST_RETURN_PATHS_20261227/selective/check.py) gives $0.00005<f<0.000052$, $1350000<\Theta<1410000$ for any pressure-compatible state. Thus $r=Q^{1/3}<0.042$ and $M=1.8\Theta r>90000$.

Write $C_U=800(\Theta/10^6)^5$. The [upper power bound](../budget.py) $J/(\beta C_U Q)<1.028$ still holds. It already counts every harmonic, bounds the crossed power gain by one and integrates the selector transmission $1/(1+(q/Q)^8)$ over $q\in(0,1]$. Suppressing a subset of degrees can only reduce this upper bound.

## The field rejected by the selector also stores energy

Let $u=\omega/\omega_c$ for $\omega_c=\sqrt{n^2-1}/(1.8r)$, so propagating modes have $u\ge r$. Write $g(y)=y/(e^y-1)$ and $I_k=k!\zeta(k+1)$. With $\phi$ the dimensionless selector delay from the beam calculation, the input-weighted inventory is
$$
 \frac{B_{\rm sel}}{\beta C_U Q}
 =\frac{3}{I_4\Theta M^3}\int_r^\infty
 \phi(u)\sum_{n\ge2}n^2 g\left(\frac{u\sqrt{n^2-1}}{M}\right)du .
$$
The formula counts both selector outputs. Multiplying the integrand by the transmission would omit stored energy on the return path.

For a pole pair $-a\pm ib$ with $a^2+b^2=1$, convexity of the reciprocal gives
$$
 \frac{a}{1+u^2-2bu}+\frac{a}{1+u^2+2bu}\ge\frac{2a}{1+u^2}.
$$
Summing the twelve damping coefficients gives $\csc(\pi/24)$ by the finite sine sum. Hence $\phi(u)>7.1$ through $u=1/4$. For $h=u/M$, monotonicity of $g$ gives
$$
 h^3\sum_{n\ge2}n^2g(h\sqrt{n^2-1})
 \ge \int_{2h}^\infty (y-h)^2g(y)\,dy
 \ge I_3-2h I_2>6.49
$$
on that interval. In each cell $[nh,(n+1)h]$ use $y-h\le nh$. Extending the lower integrand $y(y-2h)g(y)$ down to zero adds a nonpositive term. It follows that
$$
 \frac{B_{\rm sel}}{J}>
 \frac{3(7.1)(6.49)(0.042^{-2}-16)}{2(24.89)(1410000)(1.028)}
 >0.001 .
$$

## A finite block already fails

Retain only $1300000<n\le4000000$ and $1\le z=u/r\le5$. These modes have $q=z^{-3}$, so even at $z=5$ the transmission is below $10^{-16}$. The delay still exceeds $7.1/\omega_c$. Set $n_i=1300000+54000i$, $z_j=1+4j/50$ and $S(n)=n(n+1)(2n+1)/6$. A lower sum uses
$$
 L=\frac4{50}\sum_{i,j=1}^{50}
 [S(n_i)-S(n_{i-1})]\,g\left(\frac{n_i z_j}{1.8(1350000)}\right).
$$
The argument of $g$ is rounded up throughout each cell. With $du=r\,dz$, the block alone therefore gives
$$
 \frac{B_{\rm block}}{J}>
 \frac{3(7.1)L}{(24.89)(1410000)(1.028)[1.8(1410000)]^3(0.042)^2}
 >0.00025 .
$$
This finite result also applies to any degree set containing the entire block with the same admitted fraction. A cutoff after the selector does not save this inventory. A different upstream taper, a different selector or a different stress law needs its own test. No optimal degree cutoff follows.

Run **python3 -IB uncut.py**. The checker bounds zeta by 40 terms and the integral test. For the finite block it bounds $\exp(x/8)$ by its degree-eight Taylor sum plus twice the next term, raises the result to the eighth power and rounds $g(x)$ down to a grid of $10^{-12}$.
