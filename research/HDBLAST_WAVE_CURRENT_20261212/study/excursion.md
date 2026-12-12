# How far can the field climb while an unscreened wave is growing?

In the primary test the barrier is at $\phi=0.0012$. Under the conditions below, the first uninterrupted climb from zero must stay **below 0.000472**, less than 39.4% of the way up in field distance. Even if the speed limit is relaxed to the one implied by the assumed energy and radius alone, the bound is **0.000701**. A wave that kept growing through a longer climb would exceed the entire material energy allowance. This argument lets the wave change the scalar, the reflected pulse and the geometry.

This is a conditional bound on an excursion. It does not predict a reversal time. A prolonged pause, a reversal followed by another attempt, a change of wave dynamics or a failure of the assumed bounds can change the conclusion.

## Assumptions and normalization

Consider either launch in [the design](plan.md). Start the clock at the specified initial quadratures, with conformal time $d\eta=dt/a$. Suppose that through the proposed climb

$$
0\le\eta\le T=0.05,\qquad 0\le A=\phi'=au\le A_*,
\qquad 4\le a\le 5,\qquad r_{\rm wave}\le e\le e_*=0.1 .
$$

Here $T$ limits **conformal** duration. It is distinct from the extra proper time in the stopping rule. The main envelope takes $A_*=1$. On the nonnegative part of the potential, $e\ge u^2/2$ already implies $A\le 5\sqrt{0.2}<2.24$, used in the relaxed row. These are explicit analytical hypotheses. Finite output samples alone cannot prove them for the continuum evolution.

Use one real transverse harmonic of positive driving sign with integer curl magnitude $n$ and $nT<\pi/2$. In [the wave variables](waves.py), one column obeys

$$
X'=nY,\qquad Y'=(BA-n)X,\qquad a^4r_{\rm column}=(X^2+Y^2)/2 .
$$

Here $B>0$ is constant, using the [prior coupling convention](https://github.com/maldonado-research/HDblast/blob/6e7a7ef9b1f353a964423a36ce903fad0863358b/research/HDBLAST_GAUGE_HEATING_20261212/vacuum.md). The two commuting colors allow one initially magnetic column $(X_0,0)$ and one initially electric column $(0,Y_0)$ with separate positive energies. Signs can be chosen positive. We use the volume-averaged energy of orthogonal modes. Extra modes may draw energy from the same scalar. They must leave the chosen column's equation intact and contribute nonnegative energy. This excludes scattering, a screening mass and independent forcing of that column.

## A growth estimate in field distance

Write $s(\eta)=\phi(\eta)-\phi(0)$, $c=\cos(nT)$, $h=n\,\mathrm{sinc}(nT)/A_*$ with $\mathrm{sinc}(x)=\sin(x)/x$, and $\lambda=\sqrt{Bh}$. Variation of constants gives

$$
X(\eta)=X_0\cos(n\eta)+Y_0\sin(n\eta)
+B\int_0^\eta\sin[n(\eta-v)]X(v)\,ds(v).
$$

The kernel and free terms are nonnegative. Since $s(\eta)-s(v)\le A_*(\eta-v)$ and $\mathrm{sinc}$ decreases on this interval, the sine is at least $h[s(\eta)-s(v)]$. Iterating this lower bound integrates twice in $s$ at every step. For example, $\int_0^s(s-z)z^j\,dz=s^{j+2}/[(j+1)(j+2)]$. Flat portions of the climb have $ds=0$ and present no problem. Keeping successively more nonnegative terms gives

$$
X_M\ge X_0 c\cosh(\lambda s),\qquad
X_E\ge Y_0 h\,\sinh(\lambda s)/\lambda .
$$

Subscripts denote the two initial conditions. For $Y$ the same integral has kernel $B\cos[n(\eta-v)]$ and free part $Y_0\cos(n\eta)-X_0\sin(n\eta)$. Substitution gives

$$
\frac{Y_M}{X_0}\ \ge\ G(s)
=\frac{B c^2}{\lambda}\sinh(\lambda s)-\sin(nT),\qquad
\frac{Y_E}{Y_0}\ \ge\ c\cosh(\lambda s).
$$

The initially magnetic column develops a particularly large electric component. Let $r_n$ be the starting density in shell $n$ and $f_M$ its magnetic fraction. The budget requires

$$
f_M[\max(0,G(s))]^2 \ \le\ R^2,\qquad
c^2\cosh^2(\lambda s)\ \le\ R^2,\qquad
R^2=\frac{e_*}{r_n}\left(\frac54\right)^4 .
$$

The second test sums the two diagonal components. The first test keeps only the electric component produced from the magnetic start. The factor $(5/4)^4$ allows for the largest final radius and the smallest starting radius. No positive lower bound on velocity, assumed waveform or fixed background enters these estimates.

## How much damping would be needed?

As a separate extension let $Y'=(BA-n)X-\sigma Y$ with any integrable $\sigma\ge0$ and $\Sigma=\int \sigma\,d\eta$. This is local Ohmic damping in conformal time. The column loses $\sigma Y^2$ in conformal energy per unit $\eta$. A dynamical model would need to assign this energy to a sink. No heat history is assumed here.

For the initially magnetic column let $P=\sqrt{nBA_*}$, $d=n\tan(nT)$ and require $P>d$. Until a possible first zero of $X$, the logarithmic derivative $w=X'/X$ satisfies

$$
w'=nBA-n^2-\sigma w-w^2,\qquad
-n\tan(n\eta)\le w\le P .
$$

The lower comparison solves $w'=-n^2-w^2$ from zero and is nonpositive, so the added drive and damping at that comparison value can only increase the derivative. At $P$ the derivative is negative. The resulting finite lower bound prevents a first zero of $X$. Thus $U=X+X'/P>0$. With $b=A/A_*\in[0,1]$,

$$
\frac{U'}{U}=bP+\frac{(1-b)Pw-n^2}{P+w}-\sigma\frac{w}{P+w}
\ \ge\ bP-\frac{Pd+n^2}{P-d}-\frac{\sigma}{2}.
$$

For the last step use $-d\le w\le P$. Integrate and use $U^2\le(1+n^2/P^2)(X^2+Y^2)$ to obtain the necessary condition

$$
f_M\exp\left[2\left(\frac{Ps}{A_*}-T\frac{Pd+n^2}{P-d}-\frac{\Sigma}{2}\right)\right]
\ \le\ (1+n^2/P^2)R^2 .
$$

For the primary case, reaching the crest within the envelope requires **$\Sigma>162$**. This limits the integrated coefficient only. Damping could also stop energy transfer. In [the passive-current extension](drain_plan.md), $\sigma=\nu$ is constant, so this tests $\nu\Delta\eta$ on a proposed climb with continuous damping. It does not apply across a switch to thermal friction. An added plasma mass, current noise or interactions among colors would require a different estimate.

## A narrower condition for a constant current

This follow-up concerns the [continuous-damping branch](drain_plan.md). Use the primary values $A_*=1$, $n=3$, $K=1000$, $r_n=10^{-60}$ and equal quadratures. Retain the same geometry, energy and time bounds through a proposed first crest. Keep $\sigma=\nu$ constant and put the lost energy into an initially empty reservoir that redshifts like radiation. Both wave and reservoir count toward $e$. For this model to reach the crest **and** have enough energy in the reservoir at the preceding cut, it is necessary that

$$
249000<\nu<375000 .
$$

The interval is an exclusion outside its endpoints. It does not guarantee success inside. The result does not describe a switch at the cut to a different equation of motion.

**Lower limit.** Define $q>0$ by $q(q+\nu)=nB$ and put $p=q+\nu$. Now set $U=X+X'/p$ in the initially magnetic column. The previous lower comparison $w\ge-d$ still applies. Since $p\ge\sqrt{nB}>124000$ and $d<0.5$,

$$
\frac{U'}{U}=qA+\frac{(1-A)qw-n^2}{p+w}
\ \ge\ qA-\frac{qd+n^2}{p-d}>qA-0.51 .
$$

Thus $U_f/X_0\ge\exp(qs-0.51T)$. Write $R_M=R/\sqrt{f_M}<7\times10^{29}$. For $0\le\nu\le210000$, $q>58000$, and at $s=0.0012$ the lower bound already exceeds $R_M\sqrt{1+n^2/p^2}$.

For $210000<\nu\le249000$, $q>51860$. Use the reservoir to bound the growth of $X$ more tightly. In this column $Y_f^2+\int\nu Y^2d\eta\le R_M^2X_0^2$. Applying Cauchy–Schwarz jointly to $\int Yd\eta$ and $Y_f/p$ gives

$$
\frac{U_f}{X_0}\le1+nR_M\sqrt{T/\nu+1/p^2}
<1+nR_M(0.000489).
$$

Again $\exp(qs-0.51T)$ at the crest exceeds this maximum.

**Upper limit.** Here $X,Y$ denote the two-vectors containing both columns. Let $E$ be the comoving sum of wave and reservoir energies, $E_i=a_i^4r_n$, and define $J=\|X_i\|+n\int_0^\eta\|Y\|dv$. Then $\|X\|\le J$ and $\|X_i\|=\|Y_i\|=\sqrt{E_i}$. Integrating $Y'+\nu Y=(BA-n)X$ against the decaying exponential and bounding its time integral by $1/\nu$ gives

$$
J\le \sqrt{E_i}(1+n/\nu)+\frac n\nu\int_0^\eta (BA+n)J\,dv
\ \le\ \sqrt{E_i}(1+n/\nu)\exp[(nBs+n^2T)/\nu].
$$

The last step uses Grönwall's inequality. Since $E'=BA X\cdot Y\le(B/n)J J'$, any time before or at a first crest obeys

$$
\frac{E}{a^4}\le r_n(5/4)^4
\left[1+\frac B{2n}(1+n/\nu)^2\exp\left(\frac{2nBs+2n^2T}{\nu}\right)\right].
$$

With $B<5.202\times10^9$, $s\le0.0012$ and $\nu\ge375000$, the exponent is below 100. Even the **combined** density is below $6\times10^{-8}$. The two [archived](https://github.com/maldonado-research/HDblast/blob/6e7a7ef9b1f353a964423a36ce903fad0863358b/research/HDBLAST_GAUGE_HEATING_20261212/results.json) 16384-step cold cut speeds exceed 0.03885, so both benchmarks $10^{-4}u_{\rm cold}^2/2$ exceed $7.5\times10^{-8}$. This excludes a reservoir above the benchmark by the cut on the stated climb.

## Numerical certificates

Run `python -I -B excursion.py` in this directory. [The script](excursion.py) checks strict inequalities using rational arithmetic. The field bounds below round upward and the damping thresholds round downward. Both pulse mixtures use the same bounds. For several shells only the highest $n$ enters, with its share of the fixed total initial energy.

| Case | $n$ used | $K$ | Undamped $\Delta\phi$ strictly below | Required $\Sigma$ strictly above for a crest |
|---|---:|---:|---:|---:|
| Primary | 3 | 1,000 | 0.000472 | 162 |
| 3, 4 | 4 | 1,000 | 0.000413 | 207 |
| 3 through 6 | 6 | 1,000 | 0.000342 | 284 |
| Seed $10^{-70}$ | 3 | 1,000 | 0.000564 | 139 |
| Seed $10^{-50}$ | 3 | 1,000 | 0.000380 | 185 |
| Magnetic alone | 3 | 1,000 | 0.000469 | 163 |
| Electric alone | 3 | 1,000 | 0.000555 | — |
| Weakest coupling tested above zero | 3 | 10 | 0.001521 | — |
| | 3 | 100 | 0.000847 | 31 |
| | 3 | 650 | 0.000527 | 131 |
| | 3 | 10,000 | 0.000263 | 395 |
| Primary with $A_*=2.24$ | 3 | 1,000 | 0.000701 | 62 |

The $K=10$ bound lies above the crest and leaves the outcome open. The damping argument requires an initially magnetic component. The undamped positive-helicity argument does not cover zero seed, zero coupling, opposite helicity or the nonlinear uniform control.

For verification set $m=M_4L$, $\alpha=0.05$, $\kappa=10^{-5}$ as in the prior study. Substitution gives
$B^8=6\alpha^8 (16/30)^3(K/\kappa)^4 m^2/(256\pi^2)$.
Use $3.1415<\pi<355/113$, integer roots rounded down, $\cos x\ge1-x^2/2$, $\mathrm{sinc}(x)\ge1-x^2/6$ and $\sin x\le x$. The ratio $\sinh(\lambda s)/\lambda$ increases with positive $\lambda$. For the damping inequality, decreasing $P$ and increasing $d$ weaken the test. The exponential lower bound uses positive Taylor sums on the unit interval, raised to the required integer power and multiplied by the sum for the remainder. For $\sinh z$ the script uses $(e^z-1)/2$ as a lower bound. For the upper limit on constant damping it bounds $\exp(1)<2.719$ with a geometric series for the Taylor remainder. Thus each reported limit checks the contradiction at the rounded threshold itself.

## A separate finite quantum test

Consider **one** real canonical oscillator with free vacuum covariance $I/2$ in coordinates $(\sqrt n\,q,q'/\sqrt n)$ at the start, instead of the prescribed classical seed. Keep the scalar and geometry classical, possibly driven by expectation values. For a given realized history the lossless transfer matrix $M$ has determinant one and the same entries as the transfer on $(X,Y)$, since the coordinates differ by a common normalization. The magnetic column estimate gives $M_{21}\ge G(s)$. The free electric plus magnetic energy above its initial zero point, in free frequency units, obeys

$$
N=\frac{\operatorname{tr}(MM^\mathsf{T})-2}{4}
\ \ge\ \frac{[\max(0,G(s))]^2-2}{4}.
$$

The dimensionless volume-averaged excess is $nN/[12\pi^2(M_4 L)^2a^4]$, as in the prior finite oscillator test. If that excess must fit within 0.1, then for $K=1000$, $n=3$, $A_*=1$ and the same duration and radius bounds the excursion must be **below 0.000508**. This uses only a single vacuum oscillator and a free-energy subtraction. A rolling background does not define a unique particle count. This test neither renormalizes the full quantum stress tensor nor demonstrates thermalization, and it adds no energy to the classical runs.
