# How much work can a real pulse supply at a fixed parent energy?

[Study guide](README.md) · [Fixed-duration ramps](ramps.md) · [Work balance](work.md) · [Verification script](static.py) · [Numerical comparisons](static.csv)

**Every nonzero real pulse costs positive work in the static first-order model.** The integral of the squared time derivative of the envelope bounds this work from both sides. Multiplying that integral by the coupling parameter can underestimate the work of a moving parent, even for a smooth nonnegative pulse. The kinematic threshold that excludes frequencies more than one gap below resonance explains this effect.

Freeze the [pair spectrum from window.md](../HDBLAST_SOFT_20261215/window.md) at constant parent momentum $P$, constant energy $\Omega>P\ge0$, gap $d=\Omega-P$ and helicity norms $b_\pm^2=1\pm P/\Omega$. Put $v=P/\Omega$ and $\alpha=d(1+v)=(\Omega^2-P^2)/\Omega$. Here $v$ is the parent speed, distinct from the expansion variable in the original spectrum. Use the continuous limit at $P=0$ and take $\eta>0$. Take any nonzero real $h\in H^1_0(0,L)$, extended by zero, common to both helicities and directions. Write $H(x)=\int_0^L h(t)e^{-ixt}\,dt$, $D=\int|h'|^2$ and $S=\int h^2$. Amplitude rescaling can impose $|h|\le1$.

## Exact positive work

The pair energy is $P+\sigma$ with $\sigma\ge0$. Let $N$ be the integrated first-order transition probability per parent, $E$ the probability-weighted pair energy and $W=E-\Omega N$. Since $F_\pm=b_\pm H(\sigma-d)$, the density in $x=\sigma-d$ is

$$
 \frac{dN}{dx}=\frac{\eta}{2\pi}(x+\alpha)|H(x)|^2,\qquad x\ge-d.
$$

The real profile has even Fourier power. Combining $x$ and $-x$ where both are allowed gives

$$
 \boxed{\begin{aligned}
 N &=\frac{\eta}{2\pi}\left[2\alpha\int_0^d |H|^2 dx
                  +\int_d^\infty (x+\alpha)|H|^2 dx\right],\\
 W &=\frac{\eta}{2\pi}\left[2\int_0^d x^2|H|^2 dx
                  +\int_d^\infty x(x+\alpha)|H|^2 dx\right]>0 .
 \end{aligned}}
$$

By Parseval, $D=\pi^{-1}\int_0^\infty x^2|H|^2 dx$. Consequently $W/(\eta D)$ is a weighted average with weights $x^2|H|^2$ of 1 below $d$ and $(1+\alpha/x)/2$ above $d$. Hence

$$
 \boxed{\frac{\eta D}{2}\le W\le\eta(1+v/2)D.}
$$

For finite positive $L,d$, both inequalities are strict for every nonzero profile. Its entire Fourier transform cannot vanish throughout a frequency band. The constants are optimal uniformly in $L$. For the lower limit take high-frequency modulations of any smooth, compactly supported real profile. For the upper at $v>0$, take $h_L(t)=w(t/L)\cos(\ell t)$ with fixed $d<\ell<\alpha$. The normalized positive derivative spectrum concentrates at $\ell$ as $L$ grows. The ratio tends to $(1+\alpha/\ell)/2>1$, then approaches $1+v/2$ as $\ell\downarrow d$. For $v=0$, an unmodulated long ramp approaches 1. The formal gapless limit $d=0$ at fixed $P>0$ gives $W=\eta D/2$ exactly.

In particular the candidate upper bound $\eta D$ fails in general. The exact correction is

$$
 W=\eta D+\frac{\eta}{2\pi}\int_d^\infty x(\alpha-x)|H(x)|^2\,dx.
$$

A positive correction is possible on $d<x<\alpha$ because cutting off the Fourier spectrum at $-d$ removes a negative part of the signed work.

## Cost per transition and long ramps

The count identity gives $N\le \eta[\alpha S+\sqrt{SD}/2]$ by Cauchy–Schwarz. With $D/S\ge\pi^2/L^2$,

$$
 \frac{E}{\Omega N}\ge
 1+\frac{(\pi/L)^2}{\Omega(2\alpha+\pi/L)} .
$$

This strict excess at every finite horizon is a fixed-gap result. It does not improve the previously published expanding-background theorem without accounting for variation of the gap and parent energy.

For an unmodulated rescaled ramp $h_L(t)=w(t/L)$ with fixed real $w\in H^1_0(0,1)$, put $D_j=\int_0^1|w^{(j)}|^2dr$. As $dL\to\infty$ with $d$ fixed,

$$
 W=\eta D_1/L+o(\eta/L),\quad
 N=\eta\alpha LD_0+o(\eta/L),\quad
 \frac{E}{\Omega N}=1+\frac{D_1}{\Omega\alpha D_0 L^2}+o(L^{-2}).
$$

Indeed the work correction becomes $\eta/(2\pi L)\int_{dL}^\infty u(\alpha L-u)|\widehat w(u)|^2du$. Its magnitude is bounded by a constant times $\eta/L$ times the tail of an integrable second Fourier moment. Likewise $N-\eta\alpha S=\eta/(2\pi)\int_d^\infty(x-\alpha)|H(x)|^2dx$.

Even a nonnegative Hann ramp can exceed $\eta D$. For $w=\sin^2(\pi r)$,

$$
 |\widehat w(u)|^2=\frac{8\pi^4(1-\cos u)}{u^2(u^2-4\pi^2)^2}
$$

with removable singularities. Put $Z=dL$. In the correction integral, replace $(1-4\pi^2/u^2)^{-2}$ by $1+O(u^{-2})$. The nonoscillatory leading part integrates to $8\pi^4 Z^{-3}[(1+v)/4-1/3]$. For the oscillatory part put $f(u)=(1+v)Z/u^5-1/u^4$. Integration by parts twice gives $-\int_Z^\infty f(u)\cos u\,du=f(Z)\sin Z+O(Z^{-5})$ since $|f'(Z)|+\int_Z^\infty|f''(u)|du=O(Z^{-5})$. The factor discarded in the first step contributes $O(Z^{-5})$ as well. Thus

$$
 W=\frac{\eta\pi^2}{2L}+\frac{4\eta\pi^3}{L}
 \left[\frac{3v-1}{12Z^3}+\frac{v\sin Z}{Z^4}+O(Z^{-5})\right].
$$

For $v>1/3$ this approaches the leading estimate from above, and for $v<1/3$ from below. At $v=1/3$ the sign alternates along successive extrema of $\sin Z$ for large $Z$. As a separate check the script integrates the correction at $Z=40\pi+\pi/2$ and $Z=40\pi+3\pi/2$ at this speed. The signs are respectively positive and negative, with magnitudes above the tail bound $C^2/(3U^3)$ defined below for the unnormalized correction integral.

## A check with two overlapping ramps

Take the [smoothstep product](ramps.md) $w(r)=R(\lambda r)R(\lambda(1-r))$ with $\lambda=L/\tau$. Here $R(x)=3x^2-2x^3$ for $0<x<1$, zero below this interval and one above. The ramps overlap when $\lambda<2$. For $\lambda\ge2$ direct integration gives $D_0=1-44/(35\lambda)$ and $D_1=12\lambda/5$.

At $v=\sqrt{0.9996}$ and $Z=dL=8$, both pulse types can exceed the derivative estimate. The last column measures the ratio of mean pair energy to the initial energy of one parent.

| Profile | $N/\eta$ | $LW/\eta$ | $W/(\eta D)$ | $E/(\Omega N)$ |
| --- | ---: | ---: | ---: | ---: |
| Hann | 5.970223 | 5.191079 | 1.051933 | 1.00002174 |
| Smoothstep, $\lambda=1.5$ | 2.802938 | 2.646961 | 1.064003 | 1.00002361 |
| Smoothstep, $\lambda=2$ | 5.915037 | 5.037698 | 1.049520 | 1.00002129 |
| Smoothstep, $\lambda=8$ | 13.442257 | 18.342356 | 0.955331 | 1.00003412 |

The 6.4% difference for overlapping ramps compares two work estimates. The fractional pair energy excess in that row is only about 24 parts per million.

The long-pulse expansion above holds for a fixed shape. For comparison take the different limit $\tau\to0$ at fixed $L$ and fixed $d$. The positive first moment of the smoothstep spectrum is $2\ln(L/\tau)+O(1)$ by the scalar moment calculation in [ramps.md](ramps.md). The moments over $0\le x\le d$ stay bounded since $|H|\le L$. The two exact identities therefore give

$$
 \frac{N}{\eta}=\frac{\ln(L/\tau)}{\pi}+O(1),\qquad
 \frac{W}{\eta}=\frac{6}{5\tau}+\frac{\alpha}{\pi}\ln(L/\tau)+O(1).
$$

Here $\alpha=d+P(1-v)$, so the logarithmic work coefficient agrees with the constant-gap limit of the readout excess in the ensemble calculation.

## Reproduction and independent checks

Run the following in this directory with NumPy, SciPy and mpmath. Append `--write` to regenerate [static.csv](static.csv).

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B static.py
```

Set $u=xL$, $A=\alpha L$ and $\widehat w(u)=\int_0^1w(r)e^{-iur}dr$. Write $B_j=\int_0^\infty u^j|\widehat w|^2du$ and $b_j$ for its restriction to $[0,Z]$. The table uses

$$
 \frac{N}{\eta}=\frac{A(B_0+b_0)+B_1-b_1}{2\pi},\qquad
 \frac{LW}{\eta}=\frac{B_2+b_2+A(B_1-b_1)}{2\pi}.
$$

Parseval gives $B_0=\pi D_0$ and $B_2=\pi D_1$. The first moment follows independently from

$$
 B_1=-\int_0^1\int_0^1 w'(r)w'(s)\ln|r-s|\,dr\,ds.
$$

To see this use $\widehat{w'}=iu\widehat w$. In the cosine integral with measure $e^{-\epsilon u}du/u$, subtract the constant kernel at zero separation since $\int w'=0$. This gives $-\tfrac12\ln(\epsilon^2+(r-s)^2)$ up to a constant, then the stated formula as $\epsilon\downarrow0$.

For Hann, the autocorrelation of $w'$ at separation $0\le t\le1$ is $\pi^2[(1-t)\cos(qt)+\sin(qt)/q]/2$ with $q=2\pi$. Integrating it against $-2\ln t$ gives

$$
 B_1=\pi^2\left[\frac{\operatorname{Si}(q)}q+
 \frac{2(\gamma+\ln q-\operatorname{Ci}(q))}{q^2}\right].
$$

For the smoothstep product let $c_{xj}$ be the jump (right minus left) in $w^{(j)}$ at each knot $x$ including the endpoints of the zero extension. Only orders $j\ge2$ occur. Repeated integration by parts on each polynomial panel gives

$$
 B_1=-\sum_{x,j,y,k}(-1)^j c_{xj}c_{yk}J_{j+k}(x-y),\qquad
 J_n(t)=\frac{t^n}{n!}\left(\ln|t|-\sum_{m=1}^n\frac1m\right).
$$

Here $J_n(0)=0$ for $n\ge1$, $J_n'=J_{n-1}$ away from zero and $J_0=\ln|t|$. Each integration in the second variable also reverses the sign of the primitive. The script uses rational polynomial arithmetic and evaluates the log sum at 60 decimal digits.

Low frequencies use sinc functions for Hann or Legendre polynomials on each panel via $\int_{-1}^1P_j(r)e^{-itr}dr=2(-i)^j j_j(t)$ with spherical Bessel functions $j_j$. Gauss–Legendre quadrature on panels of width at most four uses orders 12 and 24 for the restricted moments. The resulting count and work agree within $5\times10^{-12}$ in relative terms.

A second integral uses the original shifted density directly over $[-Z,U]$ with $U=8192$. It shares the low-frequency power evaluation through $u=16$ at order 18, then switches to order 16 and a separate formula. The latter uses the displayed Hann spectrum or $\widehat w(u)=\sum c_{xj} e^{-iux}/(iu)^{j+1}$ for the product. For $u\ge U$, $|\widehat w(u)|\le C/u^3$ with $C=4\pi^2/(1-4\pi^2/U^2)$ for Hann or $C=\sum |c_{xj}|U^{2-j}$ for the product. Thus the omitted moments are at most $T_j=C^2U^{j-5}/(5-j)$. The omitted count and work in the table's units are bounded by $(T_1+A T_0)/(2\pi)$ and $(T_2+A T_1)/(2\pi)$. Comparisons add a relative numerical allowance of $10^{-11}$ to these analytic tail bounds. This is a convergence check without a certified roundoff bound.

The 70 rows cross two speeds, five gap times and seven profiles. The first three fields encode $v,Z,\lambda$, with zero in the third field reserved for Hann. The next three give $D_0,D_1,B_1$. The next four follow the table above. The final three give the lower bound on $E/(\Omega N)$ and the two direct-integration tail bounds.

## Interpretation

In a regulated fixed-level Hermitian parent-plus-pairs system with interaction off at both endpoints, the exact work equals the change in the expectation of the uncoupled Hamiltonian. The formula above gives its leading perturbative analogue with the static spinor kernel. It quantifies the externally imposed envelope. It does not establish physical particle production from an unforced closed system, account for dressing or renormalization, or prove an energy surplus in cosmology. Real profiles are essential. An added time-dependent phase can preferentially select energy deficits. Large $L$ asymptotics pertain to the leading-order coefficient only. At fixed nonzero $\eta$ the probability estimate eventually ceases to be small, requiring resummation or a correspondingly weaker coupling or envelope.
