# What if a soft quantum has too little time to affect the next emission?

[Model and results](model.md) · [Unrestricted growth](optical.md) · [Available time](scales.md) · [Exact arithmetic](response.py)

The [earlier test](scales.md) localizes the large change in the collision source to modes with very little free phase. Does the growth still occur if we limit the response of those modes? We can answer for two specified changes to the equations. **Neither replacement has been derived for HDblast.** Both retain the same classical collision sink.

For $0<t=\log a\le T=0.001$ and $0.01\le P\le1$, the following bounds apply to the absolute relative change from each test's own classical reference. They include feedback throughout the interval. Both fixed bare rate and fixed net energy supply are covered.

| What changes? | Processed count $D$ | Processed energy $B$ |
|---|---:|---:|
| Limit only the scalar occupation in the source | below 1.8% | below 1% |
| Weight each matched forward and reverse transition together | below 0.62% | below 0.41% |

The second test changes the classical source as well. These rows bound the **extra effect of statistics** in each case. The choices can differ substantially in absolute energy.

## 1. A finite time angular integral

Measure momentum in units of the field mass $m$. Write $a=e^t$, $k=ay$ for the scalar and $Q=a\sqrt{0.9996}/2$ for the parent. At fixed $k$ the complementary comoving magnitude $r=|\mathbf Q-\mathbf k|$ ranges from $|Q-k|$ to $Q+k$. The angular measure $|d\cos\theta|/r$ becomes $dr/(Qk)$. On the open massless emission band the energy-conserving value $r_*=a/2-k$ lies strictly inside this interval. Integrating $\delta(r-r_*)$ against $dr$ there gives one.

As a finite-time comparison, use dimensionless conformal time $s$ with duration
$$
 U(t)=\int_0^t \frac{m}{a(t')H(t')}\,dt'=\frac{2(e^{t/2}-1)}{20g}.
$$
Replace the delta function in that angular integral by a normalized line
$$
 {\cal L}(r)=\frac{|\int_0^{U(t)} b(s)e^{irs}\,ds|^2}
 {2\pi\int_0^{U(t)}|b(s)|^2\,ds}.
$$
At fixed $k$ assume a nonzero square-integrable envelope independent of $r$ and no other angular weight after the measure change. The envelope can carry a phase, including a frequency shift. Parseval gives unit integral on the real line. Cauchy–Schwarz bounds the height by $U/(2\pi)$. The allowed interval has length $2\min(Q,k)\le 2k$. Thus
$$
 0\le\int_{|Q-k|}^{Q+k}{\cal L}(r)\,dr
 \le\chi_*(t,k)=\min(1,k U(t)/\pi).
$$
This is an angularly integrated **upper bound** for that line model. It is compatible with [little phase cancellation at any angle](scales.md). A broad, nearly flat line can put very little of its normalized area in a narrow interval.

The bound alone does not give a collision operator. Finite duration can also open momenta outside the emission band and change the partner momentum, phase space and parent energy budget. Neither test below implements those changes. Angle-dependent vertices, the initial state, dispersion and coherence can all matter. A derivation must address them before using these tests as physical predictions.

## 2. Two distinct tests

Use the [notation of the growth proof](optical.md), including equal internal populations and factorized receiving occupations. Let $h$ and $\ell$ refer to a matched scalar and lepton. Set $G(h)=1-\ell+h(1-\ell/P)$. Write $\langle\cdot\rangle$ for an average against $w_H(y)dy$. Multiply the original bare pair source by $F=w\,J$. The reference for that test is $F=w$.

* **Occupation test.** Choose any Borel measurable $0\le\chi(t,k)\le\chi_*(t,k)$. Use $w=1$ and $J=G(\chi h)$. For fixed net injection use $J=G(\chi h)/\langle G(\chi h)\rangle$. Suppressing only $h$ isolates sensitivity. It generally spoils detailed balance. On thermal inputs satisfying $G(h)=0$ the modified factor is $(1-\chi)(1-\ell)$.
* **Transition test.** Take exactly $\chi=\chi_*$ and $J=G(h)$. For a fixed bare rate let $w=\chi_*$. Both directions are multiplied by the same number, preserving the equality of the matched thermal rates. For fixed net injection put $w=\chi_*/\langle\chi_*\rangle$ and $J=G(h)/\langle wG(h)\rangle$. This driven normalization is defined only when the net source stays positive. It cannot be applied at detailed balance. The normalized weights may exceed one. At the empty start use the limiting normalized weight $y/\langle y\rangle$.

Define $E_w A=\langle w A\rangle/\langle w\rangle$. With $d_1=1/y+1/(1/2-y)$ and $d_2=1/y^2+1/(1/2-y)^2$, the next steps bound the two errors
$$
 |E_w J-1|\le\delta,\qquad
 E_w[d_1 |J-1|]/E_w d_1\le\epsilon .
$$

## 3. Uniform bounds on the source

Write $W=R-L$, $\Lambda=\log(R/L)$ and use $W_0=0.49989$, $L_0=0.00005$, $\beta_+=1.478$. First suppose the source multiplier $J$ is between zero and $M=1.06$. Since losses are nonnegative, integration of the unattenuated births in the occupation test yields
$$
 h(t,k)\le \frac{M\,40\beta_+ C T^2}{W_0 k^2},\qquad
 \ell\le\frac{M\,40\beta_+ C T^2}{12W_0^2 L_0}.
$$
The second estimate uses $w_L(pe^{-u})\le2(p-L)/W^2$ for births of a lepton at comoving momentum $p$, and $(p-L)/p^2\le1/(4L)$. Since $\chi h\le kU(T)h/\pi$ and $k\ge y$, the bounds on $\ell$ and $\chi h$ can be written $d=0.00028$ and $X/y$ with $X=0.00000260$.

For the transition test put $b=e^t U(t)/\pi\le32$ and $\mu=\langle\min(1,by)\rangle$. Concavity gives $\mu\ge\chi_*(t,aR)\langle y\rangle/R$ with $\langle y\rangle=L+W/3>R/3$. Thus $w\le3$. Also $\mu/b=\langle\min(y,1/b)\rangle$ decreases with $b$, and $\mu(32)\ge1-1/(32W)$ by integrating the triangular deficit with $w_H\le2/W$. This gives $b/\mu<34.14$. In either normalization $w(u,ke^{-u})\le34.14 k$ for an earlier birth at $u$. The scalar estimate above now has an extra factor $34.14 k$ and the lepton estimate an extra factor three. Thus $\ell\le d=0.000834$ and $h\le X/y$ with $X=0.00000285$.

In both cases $d<P$, so the raw factor satisfies $1-d\le G\le1+X/y$ with the relevant argument. Even after normalization $J\le(1+X/L_0)/(1-d)<1.06$. Solve first with $J$ clipped to $[0,M]$ and normalization denominator floored at $0.9$, as in the local existence argument in [the growth proof](optical.md). The estimates then show that neither clipping nor flooring takes effect.

Since $w$ increases weakly with $y$, $E_w(1/y)\le\langle1/y\rangle\le2\Lambda/W$. Use $e=2X\Lambda/W$, $\delta=d+e$. In the first test $|J-1|\le(d+e+X/y)/(1-d)$. The integral $w_H d_1\le1/(W^2 y)$ and $\langle d_1\rangle=2\Lambda/W$ give
$$
 \epsilon=\frac{d+e+X/(2WL\Lambda)}{1-d}.
$$
In the second test $by/16\le\chi_*\le by$. Direct integration gives $\langle y d_1\rangle=(W-L\Lambda)/W^2$ and $\langle y d_2\rangle\le 2\Lambda/W^2$. Consequently
$$
 \frac{E_w(d_1/y)}{E_w d_1}<296,\qquad
 \frac{E_w d_2}{E_w d_1}<591,\qquad
 \epsilon=\frac{d+296X+\delta}{1-d}.
$$

## 4. Propagation through scattering

For both tests $E_w d_1\le2\Lambda/W$. For the second, group the two orientations of a pair with softer momentum $x\in[L,1/4]$. Apart from normalization the resulting weight relative to the uniform soft spectrum is
$$
 \frac{R-x}{W}\chi_*(t,ax)+
 \frac{x-L}{W}\chi_*(t,a(1/2-x)).
$$
It increases weakly in $x$ because the cap is increasing and concave, whereas $d_1(x)$ decreases. The average inequality follows by integrating the oppositely ordered functions.

Let $M_1$ be the inverse momentum moment of all unprocessed particles, subscript zero denoting the reference. Use
$$
 Q(t)=\int_0^t4Cu\langle w d_1\rangle du\le 4Ct^2\Lambda/W,\qquad
 \eta=\sup_{0<t\le T}\frac{|M_1(t)-M_{1,0}(t)|}{Q(t)}.
$$
A particle born at $u$ with physical momentum $y$ contributes to $M_1$ with an inverse momentum factor $e^{-u}/y$ and survival $\exp[-(Z(t)-Z(u))e^{-u}/y]$. The birth rate supplies a second $e^{-u}$. Include the companion using the same pair weight. The uniform bounds on $J$ make $\eta$ finite. With $A=4K_+ C\Lambda/(3W)$, the reference optical increment is at most $A(t^3-u^3)$ and the increment difference at most $\eta A(t^3-u^3)$.

In the difference of the two birth integrals keep the multiplier difference times the actual survival and the survival difference times the reference weight. The first term costs at most $\epsilon Q$. The second uses $|e^{-x}-e^{-y}|\le|x-y|$ for nonnegative arguments. The extra inverse momentum introduces $d_2$. For the occupation test, $\langle d_2\rangle/\langle d_1\rangle=(1/L-1/R)/\Lambda$ and averaging $t^3-u^3$ against $2u/t^2$ gives $3t^3/5$. For the transition test use $591$ and $T^3$ directly. Hence
$$
 a_*=\begin{cases}
 3AT^3/(5L\Lambda)&\text{occupation},\\
 591AT^3&\text{transition},
 \end{cases}
 \qquad
 \eta\le\epsilon+a_*\eta,\qquad M_{1,0}\ge(1-2T-a_*)Q .
$$
The last inequality uses $e^{-x}\ge1-x$. In both cases $a_*<1$. The relative errors in $M_1$ and $D$ are at most $r=\epsilon/[(1-a_*)(1-2T-a_*)]$ and $d_D=2r+r^2$, respectively, by $D'=K M_1^2$.

Finally set $\widehat I(t)=\int_0^t 8Cu\langle w\rangle du$. The reference total emitted count satisfies $I_0\ge(1-T)\widehat I$. Since $\langle w\rangle$ is constant or increasing, $\widehat I(u)\le(u/t)^2\widehat I(t)$. Use $Q\le\Lambda\widehat I/W$ and $\widehat I(t)\le4Ct^2$ to integrate the classical processed count,
$$
 \frac{D_0}{I_0}\le\tau=\frac{K_+(4C\Lambda/W)^2 T^3}{20 C(1-T)}<0.00135 .
$$
Now $N=I-D$ has relative error at most $v=(\delta+\tau d_D)/(1-\tau)$. Integrating $B'=K M_1N$ gives relative error at most $r+v+rv$. The [rational checks](response.py) round each input outwards before applying these expressions.

This argument is conditional on the chosen response. A finite-time derivation could change the unmodified source or the collision sink as well. The comparison explains why specifying the emission law matters even at almost unchanged energy supply.
