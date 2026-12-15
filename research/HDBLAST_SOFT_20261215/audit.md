# Checking the finite-time spectrum by integrating angles first

[Study guide](README.md) · [Independent check](audit.py) · [Spectrum](spectrum.csv) · [Original decay kernel](../HDBLAST_PLASMA_20261215/duration.md)

A low-momentum occupation can depend strongly on how the interaction starts and ends. The check below integrates over all emission directions analytically and compares the result with direct evaluation of the amplitudes. A separate limit shows why reversing the sign of the interaction halfway through a short interval can suppress the soft signal by two additional powers of time.

## The angular integral

Use the initially empty daughter sector, filled parent shells and independent, unpolarized leading adiabatic amplitudes of this experiment. Set $v=\ln a$, $q=H/(gm)=q_i e^{-3v/2}$, $q_i=20$, $g=5.1\times10^{-7}$, $\mu=0.01$, $\kappa=\sqrt{1-4\mu^2}$ and $p_*=\kappa/2$. The parent born at $z$ has comoving momentum $P=p_* e^z$ and energy $\Omega=\sqrt{P^2+\mu^2e^{2v}}$ in field-mass units. The conformal clock satisfies $d\chi=e^{v/2}dv/(g q_i)$. Use $T$ for the final value of $v$ and $r=(\chi-\chi_z)/(\chi_T-\chi_z)$.

For $0<k<P$, write the comoving lepton momentum as $y=P+ku$ with $-1\le u\le1$ and let $d=k^2(1-u^2)/(4P)$. The two squared helicity weights separate into $(\Omega-P)(P+ku-d)$ and $(\Omega+P)d$. Define

$$
 H_\pm(\chi)=w(r)\sqrt{(\Omega\pm P)/\Omega},\qquad
 \phi(\chi)=\int_{\chi_z}^\chi(\Omega-P-k)\,d\xi .
$$

The angular part of the two-time phase is $e^{-ixu}$ with $x=k(\chi-\chi')$. Its average over the uniform measure $du/2$ is $j_0(x)=\sin(x)/x$. Differentiating once and twice gives the averages with weights $u$ and $1-u^2$, namely $-i j_1(x)$ and $2j_1(x)/x$ with $j_1=-j_0'$. The kernels are therefore

$$
 K_-(x)=P j_0(x)-i k j_1(x)-\frac{k^2}{2P}\frac{j_1(x)}x,\qquad
 K_+(x)=\frac{k^2}{2P}\frac{j_1(x)}x .
$$

Use $j_0(0)=1$ and $\lim_{x\to0}j_1(x)/x=1/3$. Including the helicities, filling every parent state gives

$$
 k f_H(k)=\frac{320\eta}{\pi}\int_0^T P^2 dz
 \sum_{h=\pm}\int_{\chi_z}^{\chi_T}d\chi\int_{\chi_z}^{\chi_T}d\chi'\,
 H_h(\chi)H_h(\chi')
 \operatorname{Re}\!\left[e^{i(\phi(\chi)-\phi(\chi'))} K_h(x)\right].
$$

Here the windows are real. The factor follows from the ratio $640/4=160$ of parent to scalar states, the parent shell measure $P^3 dz$, the probability prefactor $\eta/(\pi P)$ and the angular interval $2k$. The limit at $k=0$ is for $k f_H$. A finite positive limit would make $f_H$ itself divergent at the origin.

## A separate short-interval check

Take the momentum limit first, calling the result $A(T)$. Only $K_-=P$ survives. Write $\lambda=(gq_i)^{-1}$ and define

$$
 F(T)=\frac{320\eta}{3\pi}\,p_*^3(1-\kappa)\lambda^2 T^3,\qquad
 b=\frac{\kappa(1+\kappa)}2,\qquad
 \omega=\lambda(1-\kappa)/2.
$$

For small $T$ at fixed model parameters, $\chi_T-\chi_z=\lambda(T-z)[1+O(T)]$ uniformly. The initial parent energy is $1/2$ at $z=0$. At birth the factor $\sqrt{1-P/\Omega}$ is always $\sqrt{1-\kappa}$. Its logarithmic derivative with respect to $v$ at fixed $P$ is $b$ there. The phase derivative with respect to $v$ at birth is $\omega e^{3z/2}$. Thus the zero-momentum time amplitude, divided by $(\chi_T-\chi_z)\sqrt{1-\kappa}$, is

$$
 \int_0^1 w(r)\,dr
 +(b+i\omega)(T-z)\int_0^1 r w(r)\,dr +O(T^2) .
$$

For a constant window and for $w=\sin^2(\pi r)$, the ratio $A/F$ tends to 1 and $1/4$, respectively. For $w=\sin^2(\pi r)\sin(2\pi r)$ the first integral vanishes and the second is $-3/(16\pi)$. Integrating the squared amplitude over birth times gives

$$
 \frac{A_{\rm odd}}{F}=
 \frac35\left(\frac{3}{16\pi}\right)^2(b^2+\omega^2)T^2+O(T^3).
$$

The factor $3/5$ comes from comparing the fourth and second moments of $T-z$. This is a sign-changing amplitude test. The cancellation depends on coherence across the interval. No decay rate is assigned a negative value.

At $\eta=10^{-4}$ and $T=0.000252628$ the calculated ratio $A_{\rm odd}/A_{\rm box}$ is $1.32572\times10^{-8}$, compared with $1.32494\times10^{-8}$ at leading order. Holding $\eta$ fixed while halving $T$ four times reduces the largest relative error in the three leading approximations from 0.001131 to 0.000071 or less. This is a short-interval limit. At $T=0.31486$ the oscillatory phase already prevents such accuracy.

## Numerical details

Run **python3 -I -B audit.py** from this directory with NumPy. The program uses the [earlier horizons](../HDBLAST_PLASMA_20261215/duration.csv) and compares $k f_H$ at $k/c_-=0,0.0001,0.01,0.1,1,2$, where $c_-=(1-\kappa)/4$. Four rates and three windows give 72 comparisons. The calculation uses Gauss–Legendre quadrature in $e^{z/2},r,r'$, at orders 24 and 36 in each coordinate.

* For the phase, set $s=e^{v/2}$ and integrate the first eight nonconstant binomial terms of $P[\sqrt{1+(\mu s^2/P)^2}-1]$ against $2\lambda\,ds$. The expansion variable is below 0.0015, so the integrated truncation error is below $10^{-20}$ rad before rounding.
* The code separates the constant kernel at zero time difference, integrating that part as a squared sum. The residual uses $\cos(\Delta\phi)-1=-2\sin^2(\Delta\phi/2)$. This avoids subtracting large contributions late in the calculation with the odd window.
* On the checked grid $|x|<3.4$. Taylor polynomials through degree 36 for $j_0$ and $j_1/x$ have truncation errors below $8\times10^{-27}$ by the first omitted terms. Floating-point rounding is larger.

Across the 72 test points the two quadrature orders differ by less than $6\times10^{-13}$ in relative terms. The order-36 results agree with the stored spectrum to within $5\times10^{-13}$ relative and $4.1\times10^{-19}$ absolute on the reference run. The replay allows $10^{-8}$ relative for floating-point differences across platforms. Both methods use the same finite-time model. Agreement tests its implementation and leaves open its accuracy for a physical plasma.
