# The initial angle of an outward scalar pulse

Use conformal time $\eta$ in four spatial dimensions with $a=1+c\eta$ and $\mathcal H=a'/a$, taking $c=0$ or $1$. For a radial massless scalar put $u=\partial_\eta\phi$, $w=\partial_r\phi$. Its equations are

$$
 u'=\partial_r w+3w/r-3\mathcal H u,\qquad w'=\partial_r u .
$$

Initially $w=f,\ u=-f$ with $f=(r-1)^k(2-r)^k$ on $[1,2]$ and zero elsewhere. We take $k\ge10$. Only the derivatives need compact support. The initial field can be constant inside the shell and zero outside. Finite propagation keeps the derivatives away from the origin for sufficiently small time. The vanishing orders at the two boundaries permit all differentiations below, with no surface terms.

Omitting the common angular area, define

$$
 E=\frac{a^2}2\int(u^2+w^2)r^3\,dr,\qquad
 P=-a^2\int uw\,r^3\,dr,\qquad
 \langle X\rangle=\frac{\int X f^2r^3\,dr}{\int f^2r^3\,dr}.
$$

The initial values are $P_0=E_0>0$. Differentiation and radial integration by parts give

$$
 E'=ca\int(w^2-2u^2)r^3\,dr,\qquad
 P'=-\mathcal H P+\frac32a^2\int(u^2-w^2)r^2\,dr.
$$

In particular $E'_0=P'_0=-cE_0$. The orthonormal tangential stress trace is $3(u^2-w^2)/(2a^2)$. At each interior point of the pulse it becomes negative at first order, since $u^2-w^2=-6(c+1/r)f^2\eta+O(\eta^2)$. Thus a nonnegative tangential stress hypothesis would exclude this example.

## The coefficient

Write $s=u+w$. The field equations give $s'=\partial_r s+3w/r-3\mathcal H u$. At $\eta=0$ one obtains

$$
 s_0=0,\qquad s'_0=3(c+1/r)f,\qquad
 s''_0=-3(4c^2+3c/r+1/r^2)f .
$$

The terms in $\partial_r f$ cancel in the second derivative. Set

$$
 A=\langle(c+1/r)^2\rangle,\qquad
 B=\langle(c+1/r)(c^2+1/r^2)\rangle .
$$

Using $E-P=(a^2/2)\int s^2r^3\,dr$ and $E/E_0=1-c\eta+O(\eta^2)$ gives

$$
 \frac{P}{E}=1-\frac92 A\eta^2+\frac92 B\eta^3+O(\eta^4).
$$

Since $A>0$, the principal angle for $\eta\downarrow0$ is

$$
 \arccos(P/E)=3\sqrt A\,\eta-\frac{3B}{2\sqrt A}\eta^2+O(\eta^3).
$$

This is a right-hand expansion. Across zero the leading term is proportional to $|\eta|$.

## Independent rational check

Run the following with a standard Python 3 installation.

~~~sh
python3 -I -B series.py
~~~

[The script](series.py) propagates the separate Taylor coefficients of $u,w$ as Laurent polynomials, multiplies and integrates them directly and divides the series for $P$ by that for $E$. It also checks the two integrated rate identities through order $\eta^2$. All checks use exact fractions. For $k=10$ one has $E_0=1/1661698668784$.

| $c$ | Coefficient of $\eta^2$ in $P/E$ | Coefficient of $\eta^3$ in $P/E$ | Squared angle slope |
|---:|---:|---:|---:|
| 0 | $-129/65$ | $86/65$ | $258/65$ |
| 1 | $-1619/130$ | $1403/130$ | $1619/65$ |

The final decimal values printed for the angle use floating-point square roots only for display.
