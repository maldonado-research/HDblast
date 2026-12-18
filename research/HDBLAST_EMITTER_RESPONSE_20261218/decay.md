# The fastest decay for a finite set of relaxation rates

[Study](README.md) · [Emitter equations](layer.md) · [Numerical spectrum check](spectra.py)

## Question and result

A radial perturbation can retain a memory of the surface density. How fast can **all** the linearized modes decay if we choose the response times freely but hold the instantaneous and relaxed restoring coefficients fixed?

Let $0<d<W$, $L=W-d$. Consider any finite set of positive rates $u_j$ with positive strengths $L_j$ summing to $L$. Define

$$
 F(s)=s^2+d+\sum_{j=1}^n\frac{L_j s}{s+u_j}
     =s^2+W-\sum_{j=1}^n\frac{L_j u_j}{s+u_j}.
$$

The eigenvalues are the roots of $P(s)=F(s)\prod_j(s+u_j)$. The **decay rate** is $m=-\max_{P(s)=0}\operatorname{Re}s$ in emitter proper time. This is an asymptotic amplitude exponent. A repeated eigenvalue can introduce a polynomial prefactor. Finite-time transients and the timing of radiated energy are separate questions.

**Proposition.** Optimizing over the number, rates and strengths of the channels at fixed $W,d$ gives

$$
 \sup m=
 \begin{cases}
 (W-d)/(4\sqrt d) & W\le 5d,\\
 \sqrt{(W-3d)/2} & 5d\le W\le 9d,\\
 \sqrt{3d} & W\ge 9d.
 \end{cases}
$$

Where branches meet, their formulas agree. Through $W=9d$ one distinct rate achieves the bound, uniquely up to splitting coincident rates. For $W>9d$ the bound is a strict supremum approached with two rates, one tending to infinity.

This is a scalar oscillator with a finite exponential memory kernel, also realized by generalized Maxwell elements. The [shell calculation](layer.md) gives one application. No claim of priority is made. The proof assumes positive strengths, finite positive rates and no extra instantaneous friction, delay or direct feedback.

## Reduce the problem to a quadratic

Combine coincident rates and order them as $u_1<\dots<u_n$. The removed differences decay at the common rate and cannot set the slowest rate, as the first interval below shows. At each pole the residue of $F$ is $-L_j u_j<0$. Thus $F(-b)$ starts positive at zero, tends to negative infinity just before each pole, then resumes at positive infinity. Choose one zero of $F(-b)$ per interval,

$$
 0<b_1<u_1<b_2<u_2<\cdots<b_n<u_n .
$$

Introduce the rational function

$$
 R(s)=\prod_{j=1}^n\frac{s+u_j}{s+b_j}
     =1+\sum_{j=1}^n\frac{w_j}{s+b_j}.
$$

Every residue $w_j$ is positive. Evaluating $(s+b_j)R(s)$ at $-b_j$ gives exactly $j-1$ negative factors in both numerator and denominator. The two remaining modes are the roots of the monic quadratic $Q=FR=s^2+a s+c$. Expand at infinity and evaluate at zero to obtain

$$
 a=\sum_j w_j,\qquad
 c=W-\sum_j w_j b_j=d\left(1+\sum_j w_j/b_j\right)>0,\qquad
 L=\sum_j w_j(b_j+d/b_j).
$$

The quadratic is stable since $a,c>0$. This also proves stability of the whole system. All chosen decays obey $b_j\ge m$. The two remaining roots have real parts at most $-m$, so their sum and the value of the quadratic at $-m$ imply

$$
 a\ge 2m,\qquad c\ge am-m^2 .
$$

This argument includes real, nonreal and repeated roots.

## Three constraints on the slowest decay

**First.** The arithmetic–geometric mean inequality gives

$$
 L\ge 2\sqrt d\, a\ge 4m\sqrt d.
$$

More precisely, the loss relative to this bound is

$$
 L-4m\sqrt d=
 \sum_j w_j\frac{(b_j-\sqrt d)^2}{b_j}
       +2\sqrt d\,(a-2m).
$$

Equality requires every $b_j=\sqrt d$ and $a=2m$. The disjoint intervals allow only one distinct rate.

**Second.** If $m\ge\sqrt d$, the function $b+d/b$ increases on $[m,\infty)$, hence

$$
 L\ge a(m+d/m)\ge 2(m^2+d).
$$

For $W\ge5d$ this gives $m^2\le(W-3d)/2$, which is automatic if $m<\sqrt d$. Here equality requires $a=2m$ and every $b_j=m$.

**Third.** Since every $b_j\ge m$,

$$
 am-m^2\le c\le d(1+a/m).
$$

If $m>\sqrt d$, rearrange to get $a(m-d/m)\le m^2+d$. Using $a\ge2m$ yields $m^2\le3d$. For smaller $m$ this bound holds directly. Equality would require $a=2m$, all $b_j=m$ and $c=m^2$. There must be a single distinct rate and the cubic must be $(s+m)^3$. Comparing coefficients gives $W=9d$.

## Sharpness

* For $W\le5d$ choose $u=(W+d)/(2\sqrt d)$. The polynomial factors as $(s+\sqrt d)(s^2+2ms+(W+d)/2)$, with $m=L/(4\sqrt d)\le\sqrt d$ and a nonreal pair.
* For $5d\le W\le9d$ choose $u=3m$ and $m=\sqrt{(W-3d)/2}$. The polynomial is $(s+m)((s+m)^2+3d-m^2)$. At $W=9d$ all three roots coincide.

In each case the equality conditions fix the only selected $b_1$ and $a$, so $u=b_1+a$ is unique. In particular the fastest decay need not occur at a repeated root.

For $W>9d$ take $b=\sqrt{3d}$, $L_1=8d$, $u_1=3b$, $L_2=W-9d$ and $u_2=U\to\infty$. The polynomial is

$$
 P_U(s)=(s+U)(s+b)^3+(W-9d)s(s+3b).
$$

Its reciprocal polynomial $z^4P_U(1/z)/U$ converges coefficientwise to $z(1+bz)^3$. Thus three roots of $P_U$ approach $-b$ and the last tends to negative infinity by the trace. This proves sharpness without an infinite rate in any individual example.

## What this predicts for the example

At $e=1.8$ and total gain 1, $W=1.16177498253$ and $d=0.30380580411$. The best single response time $T=1/u=0.7521739113$ gives $m=0.3891469778$. The time for one asymptotic e-fold is about 2.57. The coupled run spans just 0.44 in the same clock. An apparent reduction in speed over that interval cannot establish long-time stability.

For a single rate in this regime the negative real root $-b$ obeys $u=b(b^2+W)/(b^2+d)$. Its derivative with respect to $b$ has numerator $b^4+(3d-W)b^2+Wd>0$ for $W<9d$. The conjugate pair has decay $x=bL/[2(b^2+d)]$. The [interactive graph](https://maldonado-research.github.io/HDblast/arrival/#response) plots $\min(b,x)$. In the fast-response limit the pair damping tends to zero. In the slow-response limit a slow internal mode also matters.
