# The prepared electric response over a finite range of cutoffs

**The normalized wave acceleration changes by less than $1.8\times10^{-10}$ across the range $10^8\le K\le2.5\times10^{10}$, through conformal time 906000.** This comparison holds for every pair of cutoffs in the indicated range and all intermediate times. It uses the linear, constant-mass vacuum problem, the magnetic seed and no further applied force. An oscillation much slower than the fermion frequencies carries over 97.68% of the response.

## 1. The response as a sum of cosines

Use the [electric equations](electric.md), $z=s^2$ with Laplace variable $s$, $q=.303$, $a=q^2/(6\pi^2)$, $.28611<\mu<.28612$, $M=2\mu$, $0<c\le5.65\times10^{-9}$. Take $f=0$, $x_0\ne0$, $y_0=0$, $d=y'$, and the second graph correction only above $R=10^6$. Write $d_{0,K}=-cx_0/C_K$. For $K\ge R$ with $1-a\log K>0$, the Laplace transform of $d/d_{0,K}$ is $T_K(z)/s$, where
$$
 T_K(z)=\frac{N_K(z)}{D_K(z)},\quad
 N_K=1-a\log K+B_K-B_R,\qquad
 D_K=1-a\log K+B_K+c^2/z,\qquad C_K=N_K(0).
$$
Use $\Omega_r=\sqrt{4r^2+M^2}$, $U=\Omega_R$, $V=\Omega_K$, and
$$
 u=\sqrt{1-M^2/\nu^2},\quad
 \rho(\nu)=a u(3-u^2)/2,\qquad
 B_L(z)=\int_0^L W(r)\frac{\Omega_r^2}{z+\Omega_r^2}\,dr
       =\int_M^{\Omega_L}\rho(\nu)\frac{\nu}{z+\nu^2}\,d\nu .
$$
On the upper edge of the cut $z=-\nu^2+i0$, put $x_L=2L/\Omega_L$, $\ell_L=\operatorname{asinh}(L/\mu)$. Direct integration gives
$$
 B_L(-\nu^2+i0)
 =a[\ell_L+x_L(1-u^2)/2]
 +\frac{\rho(\nu)}2\log\left|\frac{x_L-u}{x_L+u}\right|
 -\frac{i\pi\rho(\nu)}2\,\mathbf 1_{\nu<\Omega_L}
 \qquad (\nu>M,\ \nu\ne\Omega_L).
$$
For example, substitute $x=2r/\Omega_r$. The principal-value integrand divided by $a$ becomes
$1/(1-x^2)+(1-u^2)/2+u^2(3-u^2)/(2(x^2-u^2))$. The imaginary part follows from the simple pole in the integration variable $\nu^2$.

The two simple zeros of $D_K$ are at $z=-\nu_j^2$, $j=\ell,h$, with $0<\nu_\ell<M$ and $\nu_h>V$. To see this, the imaginary part of $D_K$ has sign opposite to $\operatorname{Im}z$ off the real axis. On the two real gaps $D_K$ decreases strictly in $z$, with a logarithmic divergence at $-V^2$ on the left, positive limit at $-M^2$ on the right and negative divergence at zero from the left. The value at $-M^2$ is positive because $1-a\log K+B_K(0)>1$ by the estimates below. The function is positive for $z>0$.

The exact time response is
$$
 \frac{d_K(\eta)}{d_{0,K}}
 =\sum_{j=\ell,h} w_j\cos(\nu_j\eta)
   +\int_M^V p_K(\nu)\cos(\nu\eta)\,d\nu,\qquad
 w_j=\frac{N_K(-\nu_j^2)}{-\nu_j^2 D'_K(-\nu_j^2)} ,
$$
$$
 p_K(\nu)=\frac{2}{\pi\nu}\operatorname{Im}T_K(-\nu^2+i0)
 =\frac{\rho(\nu)}{\nu|D_K|^2}
 \begin{cases}
 N_K,&M<\nu<U,\\
 -B_R+c^2/\nu^2,&U<\nu<V.
 \end{cases}
$$
Both numerators on the cut are real and positive. Below $U$, $N_K$ is positive by the integral over $R$ to $K$. Above $U$, $B_R$ is negative. The low residue has positive numerator and so does the high one since $N_K=-B_R+c^2/\nu_h^2$ there.

Indeed apply the Cauchy integral formula to $T_K(z)/z$. Its singularity at zero is removable, it decays as $1/z$ at infinity, and on small circles around $-M^2,-U^2,-V^2$ it grows at most logarithmically. The upper and lower cut limits differ by twice the imaginary part. Deforming the contour gives the two pole terms $w_j/(z+\nu_j^2)$ plus the integral of $p_K(\nu)/(z+\nu^2)$. Multiplication by $s$ and Laplace inversion give the displayed response. The total weight is one by the large positive $z$ limit of $T_K$. Thus $|d_K|\le|d_{0,K}|$ at every time.

## 2. A dominant low frequency

Put $P_K=1-a\log K+B_K(0)$, so $C_K=P_K-B_R(0)$. The identities
$$
 B_K(0)=a(\ell_K-x_K+x_K^3/6),\qquad
 \int_0^\infty W(r)\Omega_r^{-2}\,dr=\frac{a}{10\mu^2}<.002
$$
follow by the same substitution. Also
$$
 0<P_K-[1+a(\log(2/\mu)-5/6)]\le\frac{3a\mu^2}{2K^2}<2\times10^{-16}.
$$
This follows by integrating $K P_K'=a[x_K^3(3-x_K^2)/2-1]$ with respect to $\log K$. The bracket is negative with modulus at most $3(1-x_K^2)$ by differentiation. In particular $1.00172<P_K<1.001725$, $.97858<C_K<.97859$, and $B_R(0)<.024$.

Write $b=\nu_\ell^2$. The pole and its weight obey
$$
 \frac{c^2}{b}=P_K+\int_0^K W\frac{b}{\Omega_r^2-b}\,dr,\qquad
 w_\ell=\frac{C_K+\int_R^K W b/(\Omega_r^2-b)\,dr}
 {P_K+\int_0^K W[(1-b/\Omega_r^2)^{-2}-1]\,dr}.
$$
Thus $0<b<c^2$. Each integral correction is nonnegative and less than $3c^2(.002)<2\times10^{-19}$. Hence
$$
 |w_\ell-C_K/P_K|<2\times10^{-19},\qquad w_\ell>.97689.
$$
For two cutoffs at the same $c,\mu$, the differences satisfy $|\Delta w_\ell|<6\times10^{-18}$ by using $C_K/P_K=1-B_R(0)/P_K$, and $|\Delta\nu_\ell|<10^{-24}$ by the derivative bound $1/2$ for $v^{-1/2}$ on $v\ge1$.

For $0\le\eta\le906000$, the cosine bound $\cos t\ge1-t^2/2$ on the low mode and positivity of the rest yield
$$
 .95376<d_K(\eta)/d_{0,K}\le1.
$$
Integrating the spectrum once and twice, using the gap $M>.57$ for the remaining frequencies, gives for **all** $\eta\ge0$
$$
 \left|\frac{y_K}{d_{0,K}}-w_\ell\frac{\sin(\nu_\ell\eta)}{\nu_\ell}\right|<.041,
 \qquad
 0\le\frac{\int_0^\eta y_K(v)\,dv}{d_{0,K}}
       -w_\ell\frac{1-\cos(\nu_\ell\eta)}{\nu_\ell^2}<.143 .
$$
These bounds normalize out the small seed. They apply to the derivative of the frozen model with respect to that seed. They imply no lower bound on the wave energy of a nonlinear shell.

## 3. Common spectral weight at two cutoffs

For any two cutoffs in the indicated row, keeping the same mass and $c$, the following bounds hold throughout $0\le\eta\le906000$.

| Range of both radii | Upper limit on the absolute difference of $d_K/d_{0,K}$ |
|---|---:|
| $R$ through any finite radii below $\exp(1/a)$ | $2.6\times10^{-6}$ |
| $4\times10^6$ to $2.5\times10^{10}$ | $1.2\times10^{-7}$ |
| $10^8$ to $2.5\times10^{10}$ | $1.8\times10^{-10}$ |

Use a reference radius $K$ equal to $R$ for the first row, and to the smaller of the two radii for the other rows. Write $V=\Omega_K$. Compare the reference with any test cutoff $L\ge K$. Work on $M<\nu<V(1-\zeta)$ where $\zeta=10^{-16}$. The real change in both $D$ and $N$ is
$$
 \delta=P_L-P_K+\int_K^L W\frac{\nu^2}{\Omega_r^2-\nu^2}\,dr,
 \qquad -e_0\le\delta\le\frac a2 L_V,\quad
 e_0=2\times10^{-16},\quad L_V=-\log(1-\nu^2/V^2).
$$
The integral bound uses $\rho\le a$ and extension of the upper endpoint to infinity. Here $L_V<37$. Put $H=\operatorname{Re}D_K$. Throughout the line segment from $H$ to $H+\delta$, the value is at least $h=.946$ for the first row, and at least $h=.93$ otherwise. Indeed
$$
 \log\left|\frac{x_K-u}{x_K+u}\right|
 =-L_V+2\log(M/\nu)-2\log(x_K+u),
$$
and $1-a\log K+a\ell_K>1$, with $\log(2V/M)<16$ or $26$ respectively.

First omit a narrow strip $U(1-\zeta)<\nu<U$ from the comparison below $U$. In the remaining lower band, the changing factor in the density is $N/|D|^2$ with $0<N<1.01$. In fact for each test and reference numerator, $N_L=C_L+\int_R^L W\nu^2/(\Omega_r^2-\nu^2)\,dr\le C_L+(a/2)[-\log(1-\nu^2/U^2)]\le C_{\max}+37a/2$ with $C_{\max}=.97859$ an upper bound here. Its derivative in the common real shift has absolute value at most $(2(1.01)/h-1)/h^2$. Use $b_1=1.27$ in the first row and $1.36$ otherwise. The pointwise absolute density difference is bounded by
$a b_1(e_0+a L_V/2)/\nu$. Its integral is at most
$$
 I=a b_1(26e_0+a L/2),
$$
where $L=\pi^2/12$ in the first row by integrating the logarithm series with measure $d\nu/\nu$ from 0 to $V$. In the other two rows $U/V\le l=1.001/4$ or $1.001/100$ respectively. Use $L=l^2/[2(1-l^2)]$ by bounding the logarithm by $\nu^2/[V^2(1-l^2)]$ below $U$.

Above $U$ the numerator is unchanged and at most $a L_U/2+10^{-29}$, with $L_U=-\log(1-U^2/\nu^2)$ by direct integration. The derivative of $1/|D|^2$ is at most $2/h^3$ in modulus. Thus the density difference is bounded by
$2a(a L_U/2+10^{-29})(e_0+a L_V/2)/(h^3\nu)$. Its integral is zero for the first row, and for either other row is at most
$$
 J=\frac{2a}{h^3}\left[\frac{a^2}{4}\frac{l^2(1-\log l)}{1-l}
 +\frac a2(e_0+10^{-29})\frac{\pi^2}{12}+26e_0\,10^{-29}\right].
$$
For the product of the logarithms put $p=U/V$, $t=\nu^2/V^2$. The integral with measure $d\nu/\nu$ from $U$ to $V$ is
$\int_p^1[-\log(1-p^2/t)][-\log(1-t)]\,dt/t$ by symmetry. Bound the first factor by $p^2/[(1-p)t]$. Integration of the other factor against $dt/t^2$ gives $-\log p+(1-1/p)\log(1-p)\le1-\log p$. The resulting bound increases with $p$.

## 4. Upper edge and conclusion

For the two higher reference ranges, the omitted lower strip near $U$ has reference weight below $10^{-18}$. With $t=1-\nu/U$, the density is at most
$a(.97859-(a/2)\log t)/(\nu h^2)$ since $N_K$ can diverge logarithmically near $U$. The strip integral is at most $a\zeta(.97859+(a/2)(1-\log\zeta))/[(1-\zeta)h^2]$. In the first row this strip coincides with the following upper edge.

Across the omitted strip $[V(1-\zeta),V]$ the reference density is at most $300/\nu$ since $\rho>.0015$, $|D|\ge\pi\rho/2$ and either numerator in the density is below one. For $K=R$ this numerator is $1-a\log R$. For $K\ge4R$ use $\nu>3U$ and the preceding $L_U$ bound. The strip has weight below $3.1\times10^{-14}$.

The reference high pole contributes less than $10^{-100}$. Write $\nu_h^2=V^2(1+\epsilon)$. The zero equation implies
$$
 .95<1-a\log K-c^2/\nu_h^2
 \le\frac a2\log(1+1/\epsilon).
$$
Hence $\epsilon<2\times10^{-450}$. In the residue denominator, integration just over $V/2<\Omega_r<V$ gives
$$
 -\nu_h^2D'_K(-\nu_h^2)\ge
 \frac{.0015}2(1+\epsilon)\left[\epsilon^{-1}-(\epsilon+.75)^{-1}\right]
 > .0003/\epsilon .
$$
The numerator is at most one by $N_K=1-a\log K+B_K-B_R$ on this gap. This estimate is used only for the stated reference radii, well below the critical radius.

Both test densities dominate the positive part of the reference density minus the same pointwise error envelope. They therefore share at least $1-w_{\ell,\rm ref}-I-J-3.2\times10^{-14}-10^{-100}$ of identical continuum weight. After cancelling this shared measure, bound the two remaining high-frequency parts by their masses. Their combined mass is at most twice the total loss $I+J+3.2\times10^{-14}+10^{-100}$ plus $2w_{\ell,\rm ref}-w_{\ell,1}-w_{\ell,2}$. Adding the low cosine difference costs at most $|w_{\ell,1}-w_{\ell,2}|+906000\,|\nu_{\ell,1}-\nu_{\ell,2}|$. The three weight terms together are at most twice the maximum low weight variation. This proves the table with the margins checked by [spectral.py](spectral.py).

The proof compares finite solutions on the side where $1-a\log K>0$. Comparing across its zero requires a different spectral argument. The [numerical examples](numeric.md) test this calculation independently.
