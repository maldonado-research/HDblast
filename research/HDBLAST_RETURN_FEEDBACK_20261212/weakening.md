# Even with return, a constant coupling cannot deliver a crest followed by a turn

For either reference launch, suppose the field reaches the specified crest **before or at the first turn** from contraction to expansion. In the [model with return](donor.md), the coupling magnitude must then

1. exceed 33.5 somewhere by the arrival of the ray emitted at donor time 0.00065, and
2. fall below 5.25 at some later time, after the ray emitted at donor time 0.002 arrives and while the pulse is still arriving.

This requires a drop by **more than a factor of six**. It applies to either sign of the drive at fixed power and allows a varying fraction of mismatch to escape. The receiver's unit friction and the passive absorption of return into donor rest energy matter. The theorem leaves open a turn without a prior crest. The [earlier argument with no escape](https://github.com/maldonado-research/HDblast/tree/6efc381d7fadd3948c82d4624c35d205d5ddd8bc/research/HDBLAST_RESONANT_CAPTURE_20261212/constant) used a different condition on the outcome.

The proof uses the two oscillator launch histories as given. In particular it assumes the emitted power $P(s)$ on the donor clock is unchanged by absorption. Source motion, the geometry of the gap, clock rates, absorption and the receiver dynamics may all respond.

## 1. Bounds that hold until the crest

Use [the junction equations and loss budget](donor.md) with $t$ the receiver proper time from first light and $s$ donor time from launch. Use $C$ for the first crest and $d$ for the radius at the first turn. Set $A=0.01272$, $k=A(2+A)$, $m_*=9.38861968$, and $\Delta=\mu_w-m(s)$. Continue $m$ as a constant if emission has ended. Until the crest,

$$
0\le\Delta\le\Delta(C)\le d^2-m_*-kd^4\le 1/(4k)-m_*<0.37632.
$$

This follows from monotonicity of $\Delta$ and of $M=\Delta+d^4Y(2+Y)$, with $Y=e+(a^4/d^4-1)r$. Also $d^4e(2+e)\le M\le d^2-m_*$. Maximizing $(d^2-m_*)/d^4$ gives

$$
e<0.01323,\qquad \mu_w<22.47,\qquad
\int_0^C a^3(L+J)\,dt<0.042681.
$$

The last bound covers both return and radiation, with $L+J=(j-bu)^2+u^2$. The density cap remains valid when the shell loses energy.

For $t\le0.010$ up to the crest, $a>4.69$ and $-0.02<H\le0$. To check this, first-light bounds from the vacuum trajectory give $a>4.699$ and $H>-0.000046$ at $t=0$. Continue within the claimed ranges until a first possible exit. Write $\delta_L=0.042681/4.69^3$. Then $\int L\,dt\le\delta_L$ and $\int F\,dt\le e+\int L\,dt$ by energy conservation during contraction. Integration of the receiver acceleration yields

$$
-H \le 0.000046+
\left[\frac{2(22.47)}{4.69^4}+6(1+0.01323)0.01323\right]0.010
+0.01323+2\delta_L<0.02 .
$$

The radius stays above $4.699(1-0.02\cdot0.010)>4.69$, closing the ranges. The upper clock bound through this interval follows from $gW_+\le B_+\le b_0X$, with $x=X/E_0$,

$$
g=ds/dt \le 1.90 x .
$$

## 2. A lower clock bound through donor time 0.002

All quantities here refer to the part of the trajectory before the crest. The mass difference along an outgoing ray is nonnegative, so $\mu_w\ge\mu_d$. The donor equations give

$$
B_-'=R+2EA_+/R^3+P(A_-+2E/R^2)/E+QB_-/E>0,
$$

$$
\mu_d'-m'=4P(b_0 X-B_+)+4QB_-\ge4QB_-(0) .
$$

Thus $4B_-(0)D\le\Delta$, where $D=\int_0^s Q\,ds$ is the absorbed energy per donor. With $B_-(0)>2.546$, $D<0.037$ and $\zeta=D/X<0.076$. The donor energy lies in $0.489<E<1.016$. Through $s_1=0.002$ this keeps $4.66<R<4.73$ because $\beta_i=\mu_d/(4E)+E/R^2<12$ in this range, $|R'|<\beta_i$ and $R(0)=4.6953$. This short donor interval cannot cross either radius limit.

Set $B=B_+/E$. Then $B\le b_0<8.86$, $A_+/E<8.96$, $A_-<24$ and

$$
B'=-R/E-2A_-/R^3-2QA_+/E^2\ge-11-2(8.96)Q/E .
$$

Since $E(z)\ge X(s)$ for $0\le z\le s$, integrating gives

$$
B_+/X\ge(1+\zeta)(8.84-11s_1-2(8.96)\zeta).
$$

The right side decreases for $\zeta\ge0$. Along the outgoing ray the [optical depth](clocks.md) between donor and receiver obeys

$$
\chi=\int\frac{d\mu}{\rho^2+\rho^4-\mu}
\le\frac{0.37632}{4.66^2+4.66^4-22.47}<0.001 .
$$

Using $\zeta\le0.076$, $E_0>0.978$, $W_+\le4.7(1+0.01323)$ and $e^{-\chi}\ge1-\chi$ in $g=B_+e^{-\chi}/W_+$ gives $g\ge1.64 x$ through $s_1$. This controls even the slowest clock allowed by these inequalities.

## 3. Early absorption

Define $w_e=\tfrac12u^2+V(\phi)$. The field starts at rest at $\phi=0$. Because $\dot w_e=F-(L+J)-3Hu^2$, one has through $s_1$

$$
w_e(s)\ge \ell(s)=
\frac{1.64(0.978)(1-x(s)^2)}{4.7^3}-\delta_L .
$$

Here $\int a^3 F\,dt=2\int Pg\,ds$ and $P=-E_0 x'$. Also $(a^6e)^{\cdot}\le a^6 F$ since $e-p\ge0$ and $H\le0$. Consequently

$$
e(s)\le U(s)=\min\left(0.01323,\frac{1.90(0.979)(1-x(s)^2)4.7^3}{4.69^6}\right).
$$

Divide $[0,s_1]$ into 160 equal cells of width $h=1/80000$. In each cell $\Delta t\le h/(1.64x_{\rm right})$, $|\Delta\phi|\le\Delta t\sqrt{2U_{\rm right}}$. The sums give $t_1<0.00175$ for arrival of $s_1$ and total displacement magnitude bounded by $Z<0.000211$. These estimates also apply to any initial segment. Thus neither $t=0.010$ nor $\phi=0.0012$ can intervene before $s_1$ arrives.

For $s_0=0.00065$, denote its arrival time by $t_0$. The identity $|j|dt=\sqrt{2P/a^3}\,ds$ and cellwise Cauchy–Schwarz give

$$
\int_0^{t_0}|j|dt\le N=
\sum_{i=1}^{52}\sqrt{2(0.979)h(x_{i-1}-x_i)/4.69^3}.
$$

The field equation gives $\dot w_e=2bju-(b^2+1+3H)u^2$, hence $d\sqrt{w_e}/dt\le\sqrt2|bj|$ by $1+3H>0$ and $u^2\le2w_e$. One may regularize the square root with a positive constant and then take it to zero. Therefore

$$
\sup_{[0,t_0]}|b|\ge\frac{\sqrt{\ell(s_0)}}{\sqrt2N}>33.5 .
$$

## 4. Later drainage

After $t_1$, $w_e\ge\ell(s_1)$ continues to hold until the crest or $t=0.010$, whichever comes first. This uses the full loss allowance already subtracted in $\ell$, without subtracting it again. Until the first exit $|\phi|=z_*=0.0005$, the worst potential at magnitude $z$ is $V(-z)=A(z/0.0012)^2(3+2z/0.0012)$. Thus

$$
|u|\ge w(z)=\sqrt{2[\ell(s_1)-V(-z)]}>0.071 .
$$

The velocity cannot reverse in this region. Even if the field passes through zero, it must exit by

$$
t_1+2Z/w(Z)+\int_Z^{z_*}\frac{dz}{w(z)}<0.0074.
$$

This is earlier than the clock bound's time limit and the crest requires passage through this region. If the last ray arrived by this exit its arrival time would be at least $[s_1+(0.00831-s_1)/x(s_1)]/1.90>0.0076$ by monotonicity of $x$ and the upper bound on $g$. Hence illumination is still under way at exit.

On this later interval, from $t_1$ to exit, the path covers at least the absolute displacement range from $Z$ to $z_*$. It follows that

$$
\int u^2dt\ge K=\int_Z^{z_*}w(z)\,dz,\qquad
\int(j-bu)^2dt\le\delta_L-K,\qquad
\int j^2dt\le G=\frac{1.90(0.979)(x(s_1)^2-1/4)}{4.69^3}.
$$

The triangle inequality for $bu=j-(j-bu)$ gives

$$
\inf|b|\le\frac{\|bu\|_2}{\|u\|_2}\le
\frac{\sqrt G+\sqrt{\delta_L-K}}{\sqrt K}<5.25 .
$$

The high early coupling lets energy enter the field. Maintaining it after the strongest part of the pulse would drain too much of that energy through the same interaction.

## Reproduction and scope

The [arithmetic check](weakening.py) calls the [prior integer enclosure](https://github.com/maldonado-research/HDblast/blob/6efc381d7fadd3948c82d4624c35d205d5ddd8bc/research/HDBLAST_RESONANT_CAPTURE_20261212/constant/certificate.py) for the two launch states and the initial vacuum geometry. The source fraction intervals treat archived decimal inputs as exact. The remaining sums use rational arithmetic, outward square roots and upward duration bounds on a scale of $10^{40}$. The decreasing function $w$ permits right endpoint bounds with 400 cells for the last displacement interval. Run `python -I -B weakening.py --research ..` from this directory along with [the budget check](budget.py).

The claim is conditional on the regularity, energy accounting and fixed emitter assumptions in [the donor analysis](donor.md). It does not cover a receiver that sends energy into a separate unmodeled reservoir, a returned pulse that drives the donor oscillators, or a turn that occurs before the required crest. It does not assert the threshold is optimal.
