# A continuum bound on the work of the pulse

[Study guide](README.md) · [Numerical evolution](release.csv) · [Interval calculation](driven.py)

**The imposed pulse supplies more than 6% of the parent energy per conversion** for the cutoff-2 model and every coupling strength $0<g\le0.015$. This is a bound on the mean conditional on conversion. The probability of converting can be small. The calculation allows repeated transitions between the parent and the continuum.

| Strength $g$ | Lower bound on $W/P$ for all strengths up to $g$ | Numerical $W/P$ at $g$ | Numerical probability $P$ |
|---:|---:|---:|---:|
| 0.005 | 0.0302 | 0.03022912 | 0.00047407 |
| 0.015 | 0.0300 | 0.03017827 | 0.00424720 |

## Model and work

Fix $E=1/2$, $Q=E\sqrt{0.9996}$, $d=E-Q$, $U=2(e^{0.0005}-1)/(20\cdot5.1\cdot10^{-7})$ and $h(t)=\sin^2(\pi t/U)$ on $[0,U]$. A pair has energy $Q+z=E+x$ with $0\le z\le2$ and $x=z-d$. Put $\alpha=2Q/(E+Q)$ and $b=1/(E+Q)$. The squared form factor is
$$
 \rho(x)=\frac{\alpha+bz}{2\pi}\cos^4\!\left[\frac\pi2\max(0,z-1)\right].
$$
Use these limits for all spectral integrals unless otherwise stated. In the frame rotating at $E$, the parent $p$ and continuum $c$ obey
$$
 i\dot p=g h(t)\int\sqrt{\rho(x)}c(t,x)\,dx,\qquad
 i\partial_t c=xc+g h(t)\sqrt{\rho(x)}p,\qquad (p,c)(0)=(1,0).
$$
The bounded Hermitian generator preserves $|p|^2+\int|c|^2dx=1$. The interaction vanishes at both endpoints. The integrated expectation of the explicit Hamiltonian derivative therefore equals $W=\int x|c(U,x)|^2dx$. Write $P=\int|c(U,x)|^2dx$. With $\widehat f(x)=\int_0^U f(t)e^{ix(t-U/2)}dt$, direct integration gives
$$
 \frac{W-rP}{g^2}=\int (x-r)\rho(x)|\widehat{hp}(x)|^2 dx.
$$
This example uses its own tapered density. The [earlier static calculation](../HDBLAST_WORK_20261215/static.md) used different spectral weights. The result concerns external switching at fixed cutoff, with no initial pairs. It makes no assertion about a constant interaction, an autonomous source, a removed cutoff or an expanding plasma.

## Bounding the change in the parent

Eliminate $c$ to obtain $\dot p(t)=-g^2 h(t)\int_0^t K(s)h(t-s)p(t-s)\,ds$ with $K(s)=\int \rho(x)e^{-ixs}dx$. For $s\le2$ use Cauchy–Schwarz and Parseval on the half-line. For $s>2$ integrate once by parts in $x$. The lower endpoint contributes $\rho(-d)/s$ in absolute value. Since $0\le h\le1$ and $\int h=U/2$, its integral against the pulse is at most $\rho(-d)\int_2^{2+U/2}ds/s$. The remaining term uses Parseval on the ordinary derivative inside the band and $\int_2^\infty s^{-2}ds=1/2$. Thus
$$
 |\dot p(t)|\le g^2 h(t)\left[
 \sqrt{2\pi\int\rho^2 dx}+\frac{\alpha}{2\pi}\ln(1+U/4)
 +\sqrt{\frac\pi2\int(\rho')^2 dx}\right]\le \lambda h(t),\qquad \lambda=1.84g^2 .
$$
The script checks the bracket by expanding powers of cosine. For the derivative integral, writing $f$ for the cosine to the fourth power, integration of the cross term gives $(2\pi)^2\int (\rho')^2dx=\int(\alpha+bz)^2(f')^2dz-\alpha b$.

## Testing the energy directly

Subtract the parent at the pulse midpoint. Set $p_m=p(U/2)$, $L(t)=\int_{U/2}^t h(v)dv$ and $D=\int h L^2dt=2(U/4)^3/3$. Then $|p-p_m|\le\lambda |L|$ and $1-\lambda U/4\le|p_m|\le1$. Let
$$
 H=\widehat h,\quad M_r=\int(x-r)\rho H^2dx,\quad
 B_r(t)=\int(x-r)\rho H e^{ix(t-U/2)}dx,\quad
 C_r=\sqrt{D\int_0^U h|B_r|^2dt}.
$$
Here $H$ is real by symmetry. The cross term from $h(p-p_m)$ costs at most $2\lambda C_r$ by Cauchy–Schwarz with measure $h\,dt$. For its square, use $x-r\ge-d-r$, $\rho<0.478$, Parseval and $h^2\le h$. When $M_r>0$ and $\lambda U/4<1$,
$$
 \boxed{\displaystyle
 \frac{W-rP}{g^2}\ge(1-\lambda U/4)^2 M_r
   -2\lambda C_r-(r+d)\,0.478\,(2\pi)\lambda^2D.}
$$
The right side decreases with strength over the stated range. Its verified lower bound exceeds $0.00020$ at each table endpoint with the associated $r$. This also proves $P>0$.

## Checking the integrals

Run **python3 -I -B driven.py** with mpmath. The calculation uses interval arithmetic at 600 decimal digits, without sampling modes or integrating the evolution numerically. Write $u=Ux$, $w=2t/U-1$. Then
$$
 H=U A(u),\qquad A(u)=\int_0^1\cos^2(\pi w/2)\cos(uw/2)\,dw .
$$
On $-dU\le u\le R=60$ the taper is unity. Expand both the cosine in $A$ and the phase in $B_r$ through degree 130. Each remainder is at most $30^{131}/131!<10^{-26}$. The even moments used in both integrals are $m_j=[1/(j+1)+c_j]/2$ with $c_0=0$ and $c_j=-j[1+(j-1)c_{j-2}]/\pi^2$, by integrating $w^j\cos(\pi w)$ twice by parts. Integrate the polynomials in $u$ directly. For $B_r$ this leaves a polynomial in $iw$. Integrate its squared modulus with the same even moments, dropping odd powers by symmetry. With $U<99$, interval length below 61, $|(x-r)\rho|<1$ and $|A|\le1/2$, the Taylor errors in $M_r$ and in the weighted norm of $B_r$ are each below $10^{-20}$.

The omitted part of $M_r$ is positive. For the tail of $B_r$ use the full time-line norm by Parseval, $0\le x-r\le x$, $\rho\le(1+bx)/(2\pi)$ and the exact Hann transform $A(u)=\sin(u/2)/[u(1-u^2/(4\pi^2))]$ at $u>R$. Its squared weighted norm is bounded by
$$
 \frac{2\pi}{U}\left[\frac{2\pi}{1-(2\pi/R)^2}\right]^2
 \left[\frac1{3R^3}+\frac b{UR^2}+\frac{b^2}{U^2R}\right].
$$
Add the square roots of the low and high bounds before multiplying by $\sqrt D$. The interval comparisons determine both lower bounds.
