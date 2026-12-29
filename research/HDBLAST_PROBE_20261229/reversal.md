# A single crossing for an entire class of local detectors

[Study](README.md) · [Covariances](moments.csv) · [Rational arithmetic](reversal.py) · [Bounds](reversal.csv) · [Fixed detector and competing spectra](detector.md)

The question is what changes when the **same release** acts on a pulse-driven state or on its original joint ground. Each measurement uses a fresh copy. Compare the leading excitation coefficients $U$, defined by probability $\lambda^2 U+O(\lambda^4)$ for a weak detector. A negative contrast means fewer clicks than in the control. Both probabilities are nonnegative.

## Result conditional on the recorded moments

Take source B, $g=10$, and a smooth release over 0.15 conformal units. Let the detector at any one comoving point have a fixed conformal gap $\Omega$, with $|\Omega| L<\pi/2$, and a real nonnegative integrable window $w$ of positive integral supported in $[0,L]$, $L=0.06$. Translate the whole window by delay $d$ from the end of release. Set $D=0.24$.

* In **all 11 centered cases**, the contrast $\Delta U=U_{\rm pulse}-U_{\rm ground}$ starts positive, decreases strictly and ends negative on $[0,D]$. There is exactly one crossing.
* In **all 13 offset cases**, it starts positive and increases strictly over this interval.
* For the largest centered calculation, **full**, the crossing is in $[0.01241669,0.07241670]$. This interval covers every allowed window shape and gap. Its width is essentially optimal given only the support. For the single sine-squared window and unit gap the crossing is near 0.0424. The interval for just one oscillator is $[0.11919181,0.17919182]$. The existence of the reversal is more stable across these cutoffs than its time.

These are bounds on the response functional evaluated with the saved decimal inputs. They do not include integration or basis errors in those inputs.

## Why the sign can be controlled

Use the complete level and angular normalization in the [detector definition](detector.md). The free commutator is independent of state, so it drops out of the difference. For each level let $Q_n,P_n,C_n$ here denote **differences** of the saved second moments, pulse minus ground. The symmetric part of the local difference kernel is

$$
 K(t,t')=h(t-t')+f(t+t'),\qquad
 h(z)=\sum_n A_n\cos(nz),\quad f(s)=\sum_n [B_n\cos(ns)+D_n\sin(ns)],
$$

$$
 A_n=(n^2Q_n+P_n)/2,\qquad B_n=(n^2Q_n-P_n)/2,\qquad D_n=nC_n.
$$

This follows by propagating $q(t)=q\cos(nt)+\pi\sin(nt)/n$, using vanishing cross moments and summing the $n^2$ squared harmonics at a point. The contrast is

$$
 \Delta U(d)=\int_0^L\!\int_0^L w(u)w(v)\cos(\Omega(u-v))K(d+u,d+v)\,du\,dv .
$$

The weight is nonnegative and has integral at least $I=\cos(|\Omega|L)(\int w)^2>0$. A simultaneous delay shift differentiates only the sum term, with derivative $2 f'(2d+u+v)$. Therefore a uniform sign on that derivative and signs at the two end rectangles suffice.

For $|z|\le L$ use $1-(nL)^2/2\le\cos(nz)\le1$ with the sign of each $A_n$. To bound $f'$ on $[0,0.60]$, divide it into 120 equal cells. From the signed midpoint value subtract

$$
 0.0025\sum_n n^2(|B_n|+|D_n|)
 +\frac{1.8^{19}}{19!}\sum_n n(|B_n|+|D_n|).
$$

The first term bounds variation through the cell. The second bounds the degree-18 sine and cosine Taylor remainders, since $ns\le1.8$. All inputs to the sign comparisons are rational. Use the resulting monotonicity to evaluate $f$ at the worst endpoints of the early and late rectangles, again allowing for Taylor error. The file rounds reported margins outward to eight decimals. In particular the centered early, late and derivative margins in magnitude are at least $0.02387 I,0.01923 I,0.02404 I$ respectively. Offset margins exceed $0.02069 I,0.13114 I,0.21482 I$.

## Why the crossing interval is sharp

For a centered preparation let $\alpha$ be the zero of $h(0)+f(2\alpha)$. Bisection with the same error bounds gives $L<\alpha<D$. Put $J=\sum n^2|A_n|$. Each centered row satisfies $-f'(s)>JL/2$ throughout the interval. Since $|u-v|\le \min(u+v,2L-u-v)$,

$$
 |h(u-v)-h(0)|\le J (u-v)^2/2
 \le (JL/2)\min(u+v,2L-u-v).
$$

At $d=\alpha-L$, the increase of $f$ over $f(2\alpha)$ is at least $(JL/2)(2L-u-v)$, making $K\ge0$. At $d=\alpha$ the decrease is at least $(JL/2)(u+v)$, giving $K\le0$. The unique root lies between these delays. Normalized windows concentrating arbitrarily near $L$ or 0 approach the two extremes by continuity. The **first_possible** and **last_possible** columns enclose them, including rounding.

## What could invalidate the interpretation?

An identical stationary background added to both trials cancels, and a common positive gain preserves the signs. Independent classical random displacements of the centered control can only add a nonnegative squared amplitude. They cannot explain the late deficit. Correlation with the control, a changing detector gap, signed windows or unequal unmodeled field excitations are outside this argument. Even different stationary populations can change the sign by adding a constant contrast. A uniform contrast perturbation smaller than both endpoint margins preserves at least one crossing. Preserving uniqueness also requires controlling its derivative. The [higher-mode constructions](detector.md) explicitly show why four readings do not identify the source.
