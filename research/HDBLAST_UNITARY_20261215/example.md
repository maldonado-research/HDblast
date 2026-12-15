# Can a finite pulse meet the mean energy condition at all?

[Yield bound](threshold.md) · [Exact witness and numerical checks](example.py)

**Yes, for a complex pulse and a hard spectral cutoff.** A pulse with 17 equal time bins meets the zero-premium condition with a strictly positive normalized yield of about $1.178\times10^{-57}$. The construction tests whether the [upper bound](threshold.md) can be read as an impossibility statement. It gives no mechanism for releasing energy at a useful rate.

## 1. Inputs and result

Take $E=1/2$, $Q=\sqrt{0.9996}/2$, $\delta=E-Q$, $b=0.02$ and $U=98.06372957567407$ exactly. This duration fits inside the earlier expansion interval, so one may extend the pulse by zero over the tiny remaining time. Write $d=s-Q$ for the gap between the pair energy and threshold. Use the transform and moments
$$
 F(d)=\int_0^U f(t)e^{idt}\,dt,\qquad
 J_r=\frac{1}{\|f\|_2^2}\int_0^b d^r |F(d)|^2\,dd .
$$
If the transform convention instead uses $e^{i(d-\delta)t}$, supply $e^{i\delta t}f(t)$ for the same result. Use the weight $(2Q+d)/(E+Q)$ on $[0,b]$ and **zero outside**. Define the normalized yield and mean gap by
$$
 \mathcal Y=\frac{2QJ_0+J_1}{2\pi(E+Q)},\qquad
 \bar d=\frac{2QJ_1+J_2}{2QJ_0+J_1}.
$$
The arithmetic below gives
$$
 1.177870223620\times10^{-57}<\mathcal Y<1.177870223622\times10^{-57},
$$
$$
 0.00009432389527770<\bar d<0.00009432389527779<\delta .
$$
Thus the conditional mean $Q+\bar d$ is below $E$. The cutoff is part of the model. Piecewise constant pulses have jumps, and allowing a high-energy tail can invalidate both the number and energy comparison. The result concerns the specified Fourier functional. It does not show that a dynamical parent can generate the pulse.

## 2. A pulse specified by exact coefficients

Let $m=17$, $\Delta=U/m$, $x_0=-0.99058$ and $\tau=0.05775$. With Legendre polynomials normalized by $P_j(1)=1$, define
$$
 K(x)=\sum_{j=0}^{m-1}(2j+1)P_j(x_0)P_j(x).
$$
Use $f(t)=a_j$ for $j\Delta\le t<(j+1)\Delta$, where
$$
 \sum_{j=0}^{m-1}a_j z^j=
 (1+z)^{m-1}
 K\!\left(\frac{2(z-1)}{i\tau(z+1)}-1\right).
$$
The right side is a polynomial. The coefficients have rational real and imaginary parts. The script clears their denominators with a common factor, which cancels from all the ratios.

The design places $x_0$ near the smallest root of $P_{17}$, where the polynomial kernel concentrates toward the low edge. For $z=e^{id\Delta}$ the argument becomes $2\tan(d\Delta/2)/\tau-1$, mapping the retained band nearly to $[-1,1]$. The bin integral supplies another known factor $(e^{id\Delta}-1)/(id)$ with its continuous value at zero. The design choices are only a way to find a candidate. The proof uses the coefficients directly.

Cancellation is severe. At $d=0$ the exact coefficient sum satisfies $0<|F(0)|/(\sqrt U\|f\|_2)<9\times10^{-28}$. Ordinary floating-point evaluation of that sum can lose the signal entirely.

## 3. Verifying the integrated spectrum

Expand $e^{id(t-u)}$ in the double integral for $|F|^2$ through degree $n=120$. Set $D=\sum_j |a_j|^2$. For integer $p\ge0$, define
$$
 C_p=\Re\left[
 i^p\sum_{j,\ell}a_j\overline{a_\ell}
 \big((j-\ell+1)^{p+2}+(j-\ell-1)^{p+2}-2(j-\ell)^{p+2}\big)
 \right].
$$
The second difference in parentheses comes from integrating $(t-u)^p$ over the two bins after scaling both times by $\Delta$. The factors $(p+1)(p+2)$ from those integrations turn $p!$ into $(p+2)!$. Integrating over $d$ now gives the rational approximation
$$
 \widehat J_r=\frac{\Delta b^{r+1}}{D}
 \sum_{p=0}^n \frac{(b\Delta)^p C_p}{(p+2)!(p+r+1)}.
$$
For real $d,t,u$ the Taylor remainder is bounded by $|d(t-u)|^{n+1}/(n+1)!$. Since $|t-u|\le U$ and $\|f\|_1^2\le U\|f\|_2^2$,
$$
 |J_r-\widehat J_r|\le
 \frac{U b^{r+1}(bU)^{n+1}}{(n+1)!(n+r+2)} .
$$
Each moment has a strictly positive lower endpoint. The reported ratios use rational outer bounds on $Q$ by squaring and on $\pi$ by the alternating Machin series.

## 4. Independent checks

Run **python3 -I -B example.py** beside [threshold.py](threshold.py) with mpmath installed. The numerical replay integrates the bins directly, compares the transform shape with a separate Legendre recurrence, and integrates the three moments with 32 and 48 Gauss–Legendre nodes at 90 and 125 decimal digits. The relative differences from the rational interval midpoints were below $10^{-35}$. The Taylor bounds establish the inequalities independently of these quadratures.

The script also checks every polynomial edge $\mu$ in the companion table. It evaluates all leading determinant signs by the explicit expansion
$$
 P_j(1-2x)=\sum_{k=0}^j(-1)^k\binom jk\binom{j+k}k x^k,\qquad x=\mu/b .
$$
For orders up to 16 it additionally checks positive pivots by exact elimination in the monomial basis. The matrix on $[0,1]$ for the weight $u-\mu/b$ has entries $1/(i+j+2)-(\mu/b)/(i+j+1)$, starting with indices zero. This second check uses no Legendre identities.
