# How accurate can the shell formula be?

The [seventh-order estimate](cones.md) is sharp in its **power of flight time**. Even a static shell in the allowed range has a nonzero seventh-order error. In this special case an additional term improves the estimate to ninth order. The coefficient below is specific to a time-independent geometry.

## Independent ray integrals

Use the same static control as in the [earlier derivative test](../HDBLAST_ANGULAR_RESOLUTION_20261214/slopes.py). Set $a=4.6$, $M=9.44$ and

$$
 B=\sqrt{1+a^{-2}-M a^{-4}},\qquad A=(a^{-1}-2M a^{-3})/B.
$$

Write the optical metric coefficient as

$$
 G(y)=1+2Ay-ky^2-\ell y^3-my^4,\quad
 k=6M/a^2-1,\quad \ell=4MB/a,\quad m=MB^2.
$$

Along the ray, $Y'=(h^2-G)/2$ and $h'=-G'(Y)h/2$, where $Y$ is depth, $h$ is angular speed, and the independent variable is shell conformal time $x$. Differentiation gives the conserved quantity $E=(h^2+G)/(2h)$. Choose the turning depth $H>0$ with $G'(H)>0$. The derivative is decreasing, so $G$ increases all the way to $H$. At the turn $E=\sqrt{G(H)}$. The two branches obey

$$
 h_\pm=E\pm\sqrt{E^2-G},\qquad
 Y'=\pm h_\pm\sqrt{E^2-G}.
$$

The inward leg uses the plus sign and the outward leg uses the minus sign. Both speeds are positive. The path reaches its turn in finite time and returns to the shell. It attains the upper bound by the factorization in [Section 2](cones.md#2-exact-factorization-of-the-maximum-reach), which applies to this returning positive-speed solution. Adding the times and angles along both legs gives

$$
 L=2E\int_0^H\frac{dy}{G(y)\sqrt{G(H)-G(y)}},\qquad
 \Theta=2\int_0^H\frac{dy}{\sqrt{G(H)-G(y)}} .
$$

This computes the maximum reach without shooting a ray or evaluating the shell approximation. Substitute $r=1-t^2$, $y=Hr$ and set

$$
 F=\frac{G(H)-G(Hr)}{H(1-r)}
 =2A-kH(1+r)-\ell H^2(1+r+r^2)-mH^3(1+r+r^2+r^3).
$$

Now $\Theta=4\sqrt H\int_0^1 F^{-1/2}dt$, and the integrand for $L$ has the additional factor $E/G(Hr)$. This removes the endpoint singularity and avoids subtraction of nearly equal metric coefficients.

## The seventh-order coefficient

Set $s=\sqrt{8H/A}$. Both $\Theta/s$ and $L/s$ are analytic in $s^2$ near zero, since $F\to2A>0$ and $G\to1$ uniformly. To reproduce the expansion, average $\sqrt{2A/F}$ multiplied by $E/G(Hr)$ for $L/s$, or by $1-E/G(Hr)$ for $(\Theta-L)/s$. Use $H=As^2/8$ and the moments $\int_0^1r^jdt=4^j(j!)^2/(2j+1)!$. The terms required are

$$
 \begin{aligned}
 L&=s+\left(-\frac{A^2}{24}+\frac{5k}{96}\right)s^3
 +\left(\frac{3A^4}{640}-\frac{3A^2k}{1280}
 +\frac{11A\ell}{1280}+\frac{43k^2}{10240}\right)s^5+O(s^7),\\
 \Theta-L&=\frac{A^2s^3}{24}
 +\left(-\frac{3A^4}{640}+\frac{3A^2k}{1280}\right)s^5\\
 &\quad+\left(\frac{5A^6}{7168}-\frac{3A^4k}{28672}
 +\frac{9A^3\ell}{14336}+\frac{23A^2k^2}{114688}\right)s^7+O(s^9).
 \end{aligned}
$$

Since $dL/ds=1$ at zero, match the powers of $s$ in a series for $\Theta-L$ in $L$. With $U=2\sinh(AL/2)/A$, this gives

$$
 \Theta=U-\frac{A^2kL^5}{240}
 +\frac{A^2(17k^2-11A^2k-18A\ell)}{40320}L^7+O(L^9).
$$

Independently, the shell formula uses $p(x)=e^{A(L/2-x)}$, $Z_0(x)=A^{-1}\log[1+e^{AL}(1-e^{-Ax})]$, and $B_0(x)=k(Z_0(x)-x)^2/8$. Put $u=x/L$, $v=AL$ and $d=Z_0(x)-x$. Then

$$
 \frac dL=\frac{1}{v}\log\left[1+(e^{v(1-u)}-1)(1-e^{-vu})\right],\qquad
 \int_0^L p(x)d^2dx=L^3\left(\frac{v^2}{30}-\frac{v^4}{5040}+O(v^6)\right).
$$

The integral follows by expanding the logarithm through $v^4$ and integrating in $u$. Odd powers cancel under $(u,v)\mapsto(1-u,-v)$. Subtracting $C=U-(k/8)\int_0^L p d^2 dx$ gives

$$
 \boxed{\Theta-C=\gamma A^2L^7+O(L^9),\qquad
 \gamma=\frac{17k^2-12A^2k-18A\ell}{40320}.}
$$

In the static range of [Section 1](cones.md#1-the-angular-speed-inside-the-null-triangle), $1.6<k<1.8$, $0<\ell<8.6$ and $0<A\le .034$, so the numerator exceeds 38. In particular the fifth-order error of $U$ and the seventh-order error of $C$ both have nonzero leading coefficients. The correction $C+\gamma A^2L^7$ has error $O(L^9)$ as $L\to0$ for fixed static parameters. No uniform ninth-order remainder constant is asserted.

## Numerical check

[static.py](static.py) computes [seven cases](static.csv) with $s=.114/2^j$ for $j=0,\ldots,6$. It uses Gauss–Legendre integration with 20 nodes at 55 decimal digits, then 36 nodes at 85 digits. Each comparison is made before rounding the output to binary64. All entries agree between the runs to better than $10^{-16}$ relative. The residuals in the table come from the high-precision values. Subtracting the rounded columns can lose the entire effect.

| Flight time $L$ | $U-\Theta$ | $\Theta-C$ | $\Theta-C-\gamma A^2L^7$ |
| ---: | ---: | ---: | ---: |
| 0.114130 | $7.22\times10^{-11}$ | $1.48\times10^{-13}$ | $-2.76\times10^{-16}$ |
| 0.057016 | $2.25\times10^{-12}$ | $1.15\times10^{-15}$ | $-5.36\times10^{-19}$ |
| 0.001781 | $6.70\times10^{-20}$ | $3.34\times10^{-26}$ | $-1.52\times10^{-32}$ |

The columns `scaled5`, `scaled7` and `scaled9` divide these residuals by $A^2L^5$, $A^2L^7$ and $A^2L^9$ respectively. At the shortest flight the first two reach 0.00698645 and 0.00109929, consistent with $k/240$ and $\gamma$. The numerical check supports the analytic expansion in this static example. The evolving backgrounds still use the seventh-order inequality of [Section 6](cones.md#6-a-seventh-order-estimate-from-shell-quantities-alone).
