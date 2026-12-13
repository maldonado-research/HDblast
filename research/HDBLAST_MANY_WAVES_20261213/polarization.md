# The sign of electric work with a fixed logarithmic subtraction

The charged field takes a positive amount of cumulative electric work on average near the first amplification **under the specified logarithmic subtraction**. Even this signed remainder may be reversible. The proof uses the finite, local [shell model](model.md), the [growth estimates](growth.md) and the previously computed [static response](../HDBLAST_AFTER_CONTACT_20261213/calibration.md). It does not give a positive bound for the statically matched convention.

Let $\tau$ be the first crossing of accumulated drive $10^{-7}$, $q=.303$, $\kappa=q^2/(2\pi^2)$, $Z_E=(\kappa/3)\log K$ and $D_0=1-Z_E$. Let $\mathcal J$ be the raw projected current, $D$ the instantaneous excitation and $\mathcal M$ the raw mass work. The [energy identity](../HDBLAST_INITIAL_STATE_20261213/logshell.md) gives the signed electrical work from contact,
$$
 J(t)=\int_0^t y\cdot(\mathcal J-Z_E y')\,d\eta
 =D(t)-D(0)-\mathcal M(t)-Z_E|y(t)|^2/2 .
$$
Use conformal time. A bar denotes the ordinary mean over one interval of length $h=200$.

| Interval | Lower bound on $\overline J$ |
|---|---:|
| Any interval within the last 600 before $\tau$ | $10^{-19}$ |
| The final 200 before $\tau$ | $2.5\times10^{-19}$ |

The average varies the **endpoint** of the work from contact. It gives neither the work added during the interval nor a sign at every instant. The [checker](polarization.py) verifies the numerical margins.

## 1. Why resolving the sign is delicate

A lower bound on $D$ using the weakest allowed field can be smaller than the subtraction evaluated at the largest allowed field. We instead bound the variance of the field on the interval, then compare both terms at the **same** mean field.

For a unit modal vector $e$ use $b=(\mathcal P e,0)$ at each point with $\langle |b|^2\rangle_{\rm space}=1$ and $|b|\le15$. Put $k=p+F$, $l=(k,m)$, $v=l'=(\mathcal P y,m')$, $\omega=|l|$, $H=\Gamma(l)$ and $\Pi=I-ll^\top/\omega^2$. Let $\Delta=C-N$ be the difference of the evolved rank-two projector from the instantaneous negative projector. Brackets now include the spatial mean and the canonical ball integral with measure $d\nu=q^2d^3p/(2\pi)^3$. Then
$$
 D=\langle\omega\|\Delta\|_{\rm HS}^2\rangle,\qquad
 \Delta'=-i[H,\Delta]+\Gamma(\Pi v)/(2\omega).
$$

Use the [radial integral](../HDBLAST_FIRST_PULSE_20261213/low.md)
$$
 B(K,m)=\kappa\int_0^K\frac{r^2}{(r^2+m^2)^{3/2}}
 \left(1-\frac{r^2}{3(r^2+m^2)}\right)dr,\qquad B=B(K,\mu).
$$
The antiderivative gives $B=2(Z_E+\chi_K)$ with $.001722<\chi_K<.001724$. Thus $.049<B<B+\delta<.084$ for $\delta=10^{-6}$. This positive static difference will be essential.

Write
$$
 X_b=\frac{\Gamma(b)}{4\omega^2},\qquad R_b=i[X_b,H]=\frac{[H,\Gamma(b)]}{4i\omega^2}.
$$
Uniformly through $\tau$, with $Y_{\max}=1.1\times10^{-7}$,
$$
 \left|2\left\langle\operatorname{tr} X_b\frac{\Gamma(\Pi v)}{2\omega}\right\rangle-B e\cdot y\right|\le\delta Y_{\max},
 \qquad \left\langle\frac{\|R_b\|_{\rm HS}^2}{\omega}\right\rangle\le B+\delta. \tag{1}
$$
Indeed the integrands after taking the indicated factors are $b\cdot\Pi v/\omega^3$ and $|\Pi b|^2/\omega^3$. On a ball centered at $k=0$ angular integration gives $B(K,m)e\cdot y$ and $B(K,m)$, respectively. This uses oddness of the spatial-mass cross term. The displacement $|F|\le1$ changes only a subset of the annulus $K-1\le |k|\le K+1$. Its integral of $\omega^{-3}$ is at most $2\kappa/(K-1)$. For the first integrand use spatial Cauchy–Schwarz and $\langle|b|\,|v|\rangle_{\rm space}\le Y_{\max}+1.9\times10^{-11}$. Finally scaling the radial variable by $m$ bounds $|B(K,m)-B|\le\kappa\log(1/.9999)\le\kappa/9999$. These errors fit (1).

## 2. The mass and variance estimates

Through $\tau\le547000$ the [mass acceleration bins](../HDBLAST_FIRST_PULSE_20261213/onset.md) give $\int |m''|<8.45\times10^{-12}$, hence $|m'|<8.5\times10^{-12}$. Use the [integrated mass-work proof](../HDBLAST_FIRST_PULSE_20261213/masswork.md) with separate endpoint terms, $D(0)\le10^{-28}$ and $S=\sup Q_+<5.6\times10^{-15}$. Keeping $V=1.9\times10^{-11}$ as a conservative derivative ceiling,
$$
\begin{aligned}
 D(0)+\mathcal M(t)&\le10^{-28}+.361(2.92\times10^{-14})10^{-14}\\
 &\quad+\left[.361(8.5+8.45)10^{-12}+.146 V\mu(6\times10^{-5})\right]\sqrt S
 +1.9\times10^{-6} S <4.7\times10^{-19}.
\end{aligned}
$$
This is an upper bound even if the mass term changes sign.

Define a vector $M$ by $e\cdot M=\langle\operatorname{tr}R_b\Delta\rangle$. Then $|M|\le\sqrt{(B+\delta)D}$ by (1). The Clifford identities $i[H,R_b]=\Gamma(\Pi b)$ and $\operatorname{tr}R_b\Gamma(\Pi v)=0$ yield
$$
 e\cdot(\mathcal J-M')=
 \left\langle\frac{b\cdot l}{\omega^2}\operatorname{tr}H\Delta-
 \operatorname{tr}R_b'\Delta\right\rangle .
$$
Use $|k|/\omega^2\le1/(2m)$, $\|R_b'\|_{\rm HS}\le |b||v|/\omega^2$ and $\int \omega^{-5}d\nu<.141^2$. The wave equation therefore bounds the speed on the window,
$$
 |(D_0 y+M)'|\le
 (1.87+5.65\times10^{-9})|x|+\frac{15}{2m}D+.141(15Y_{\max}+V)\sqrt D
 < A=1.5\times10^{-11},
$$
where $|x|<7.91\times10^{-12}$ by the [late growth bound](../HDBLAST_FIRST_PULSE_20261213/window.md).

Set $Y=|\overline y|$ and $\sigma^2=\overline{|y-\overline y|^2}$. The fixed projection gives $Y>E$, with $E=3.25\times10^{-8}$ anywhere in the last 600 and $E=3.68\times10^{-8}$ on the final 200. The latter follows from the same projection inequality with the shorter length. A function with speed at most $A$ has standard deviation at most $Ah/\sqrt{12}$ by integrating half the squared difference over two independent uniform times. The triangle inequality gives
$$
 .96\sigma\le Ah/\sqrt{12}+\sqrt{.084\,\overline D}.
$$
Suppose $\overline J\le J_*$ for the proposed floor in the table. Then
$$
 \overline D\le .02(Y^2+\sigma^2)+4.7\times10^{-19}+J_* .
$$
Together these imply $\sigma<.073Y$. Indeed if $\sigma\ge.073Y$, divide by $\sigma$ and insert $Y/\sigma\le1/.073$ and $\sigma\ge.073E$ to contradict the standard deviation inequality.

## 3. A lower bound relative to the same mean field

Choose $e=\overline y/Y$. Let $a$ be one except for linear ramps from and to zero of length $d=.5$ at the two ends. Write $A_0=\overline a=1-d/h$, $A_2=\overline{a^2}=1-4d/(3h)$. Then $\sqrt{A_2-A_0^2}<.041 A_0$ so $\overline{a e\cdot y}\ge A_0(Y-.041\sigma)$. Test the exact equation for $\Delta$ with $aX_b$ and integrate by parts. Equation (1) gives
$$
 \frac{A_0}{2}\big[B(Y-.041\sigma)-\delta Y_{\max}\big]\le
 \overline{\left\langle\operatorname{tr}\big(aR_b-(aX_b)'\big)\Delta\right\rangle}.
$$
The two test terms are orthogonal in the trace inner product since $(aX_b)'$ is proportional to $\Gamma(b)$. Its norm is bounded by $|b|(|a'|+.000012a)/(2\omega^2)$. The momentum integral of $1/(4\omega^5)$ is below $.005$, and $\int(|a'|+.000012a)^2<4.00003$. Thus weighted Cauchy–Schwarz yields
$$
 \overline D\ge
 \frac{A_0^2[B(Y-.041\sigma)-\delta Y_{\max}]^2}
 {4[(B+\delta)A_2+.005(4.00003)/h]}
 >.990\,\frac B4 Y^2 .
$$
The last step uses $B>.049$ and the contrary variance estimate. Hence
$$
 \overline J>
 \left[.990\frac{\chi_K}{2}-(.010+.073^2)\frac{Z_E}{2}\right]Y^2
 -4.7\times10^{-19}>J_*,
$$
a contradiction in each row.

The excess $\chi_K$ is precisely the constant part of the vacuum response left by the logarithmic convention. Matching that response at zero frequency removes this margin. A test of lasting transfer would have to follow the subsequent evolution and separate outgoing excitations from polarization.
