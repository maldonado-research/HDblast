# What survives the loss of phase information?

[Exact arithmetic checks](witness.py) · [Fits and bounds](witness.csv) · [Input moments](moments.csv) · [Energy and timing](clock.md)

For a retained free field with three frequencies, short local probes can separate a single temperature from some other spectra. The distinction can vanish completely when temperature fluctuates between preparations. We can bound how hot the hottest component of such a fit must be.

## A concrete ambiguity

Take the driven **B10b1_adapt_150** example, with release duration 0.15. Write $Q,P,C$ for one oscillator's position variance, momentum variance and symmetrized covariance. The free occupation $N_n=(nQ+P/n-1)/2$ gives

$$
 (X,Y,Z)=(N_1,N_2,N_3)\simeq(1.46890,0.56533,0.29220).
$$

Suppose the anomalous moments $\langle aa\rangle$ are erased. At leading order every weak linear detector in this free field then sees the same two-point function as an ensemble of two **common-temperature** Gibbs states. Choose the colder preparation with probability 0.472251 and the hotter one otherwise. Their temperature parameters $t=1/(1+\exp\beta)$ are 0.256854 and 0.411054. Here $\beta$ is inverse temperature in cylinder units. The verifier constructs a fit to the input decimals with occupation errors below $10^{-16}$.

This equivalence uses the common variance within each multiplet, vanishing means and no cross terms between real oscillators. Phase-sensitive data before erasure or higher correlations may differ. We fit the pulse and matched ground control separately, each relative to the free vacuum. The control also fits two temperatures. A successful fit establishes an ambiguity of these measurements. It gives no evidence for an actual thermalization process.

**Every** calibrated thermal mixture matching the driven example’s first two means predicts a 33.82% chance of an odd count at frequency one. The pair dynamics gives exactly zero. The last section derives this test and a severe energy constraint on one proposed local implementation.

## Exact three-frequency test

Each common-temperature Gibbs state has the vector

$$
 N(t)=A(t)(1,t,f(t)),\qquad
 A(t)=\frac{t}{1-2t},\quad D(t)=1-t+t^2,\quad
 f(t)=\frac{t^2}{D(t)},\quad 0\le t<1/2.
$$

This follows from $N_n=1/(\exp(n\beta)-1)$. Include the vacuum at zero and allow arbitrary probability distributions over $t$ with finite mean energy. For positive input set

$$
 r=Y/X,\quad s=Z/X,\quad d=X-2Y,\quad e=X-3Z,\quad
 g(t)=\frac{t(1+t)}{D(t)} .
$$

* With unknown common positive gain on vacuum-subtracted responses, **single** holds exactly when $0<r<1/2$ and $s=f(r)$.
* With the same freedom, **mixture** holds exactly when $0<r<1/2$ and $f(r)\le s<2r/3$.
* With unit gain, **calibrated** requires the mixture conditions, $d\le r$, and $e>g(d)$ or equality with $d=r$. A single calibrated component requires $d=r$ and $s=f(r)$ in the allowed interval.

To see necessity, tilt the probability measure by $A(t)/X$ after calibration. Then $r,s$ are its means of $t,f(t)$. Strict convexity gives the lower curve and the endpoint chord gives the strict upper bound. Under the original measure, $d,e$ are the means of $t,g(t)$. The increasing tilt gives $d\le r$, and strict convexity of $g$ gives the last inequality with equality only at a single temperature. Indeed $D^3 f''=2(1-3t^2+t^3)$ and $D^3g''=2(2-t)(1+t)(1-2t)$ are positive.

For sufficiency when $s=f(r)$, mix $t=r$ with vacuum using hot probability $d/r$. Otherwise $d<r$ since $s>f(r)$ at $d=r$ would force $e<g(d)$. Choose

$$
 r<b<1/2,\qquad a=\frac{b-r}{(2+1/X)b-1},\qquad
 w=\frac{b-r}{b-a}.
$$

As $b$ increases, $a$ runs from zero to $d$ in the limit. The tilted probabilities $w,1-w$ on $a,b$ reproduce $r$. Undoing the tilt gives probabilities $Xw/A(a),X(1-w)/A(b)$ that sum to one. Their predicted $s$ varies continuously from $f(r)$ to $(1-g(d)/X)/3$ in the endpoint limits, since the ordinary hot probability tends to zero and $g$ stays bounded. This brackets the target. Finally, for unknown gain, scale all target occupations down together until calibration works. The ratios stay fixed, $d$ tends to zero and $e/d>1=g'(0)$ by the strict chord inequality. The table uses the first successful gain in $1,2,4,\ldots$.

## The least possible upper limit on temperature

For a calibrated two-point representation above, the hot $b$ minimizes the essential supremum of $t$ over **all** matching distributions. Here is a direct proof. For $a<b$ construct

$$
 U(t)=g(t)-g(a)-g'(a)(t-a)
       -c[A(t)-A(a)-A'(a)(t-a)]
$$

with $c$ chosen so $U(b)=0$. The ratio
$g''/A''=(2-t)(1+t)(1-2t)^4/(2D^3)$ is strictly decreasing, as differentiation shows. The coefficient $c$ is its weighted average over $(a,b)$ with weights $(b-t)A''(t)$. Thus $U''$ changes from positive to negative once between $a,b$. With $U(a)=U'(a)=U(b)=0$, $U$ is positive on $[0,b]$ except at $a,b$. Every matching distribution has mean $U=0$ because the means of $g,t,A$ are fixed. Any supported at or below $b$ must therefore use the same nodes and weights. A single calibrated component follows directly from strict Jensen equality.

With $n^2$ real oscillators at each $n$, the vacuum-subtracted energy of the free field is $X+8Y+27Z$. The sharp minimum cap on each thermal component's **mean** energy is $A(b)[1+8b+27f(b)]$. Individual thermal energy outcomes can exceed that cap. The verifier bisects 90 times and checks the hot energy bracket is narrower than $10^{-16}$. **hot_floor_micro** rounds the lower bound down in millionths. **within_total** compares it with the recorded pump plus field mean after release.

| Grid and preparation, duration 0.15 | Free field | Pump + field | Minimum cap | Single-temperature error in ppm |
|---|---:|---:|---:|---:|
| adapt, centered pulse | 6.241 | 6.839 | 14.605 | 1171 |
| adapt, offset pulse | 13.881 | 18.235 | 23.818 | 402 |
| adapt, offset ground control | 10.563 | 11.352 | 20.517 | 700 |
| full, centered pulse | 6.249 | 6.848 | 14.461 | 1160 |
| full, offset pulse | 13.883 | 18.238 | 23.378 | 397 |
| full, offset ground control | 10.576 | 11.366 | 20.397 | 693 |

A ceiling equal to the measured combined mean would exclude the fluctuating-temperature account of these examples. Such a ceiling is an **extra hypothesis**. Ensemble energy conservation alone gives no such bound, and the auxiliary clock's wall budget is much larger, about 600 for the offset case. Even the conditional exclusion can change with release duration. At 0.40 the adapt offset pulse cap is 11.768 against 11.805 combined. This is a small margin.

These are finite model results. For example, for the offset pulse at 0.15 the thin grid violates the mixture lower curve by 0.000278, while three, thick and adapt pass. The minimum cap moves from 20.93 on three to 43.30 on thick and 90.33 on long. It is particularly unstable near $e=g(d)$ where a rare hot component may carry substantial energy. No continuum exclusion follows.

## Three brief local settings

Following the [local response calculation](detector.md), use a pointlike linear probe of conformal gap $1/2$ with signed switching $h$. With harmonics normalized by angular average, the sum of their squares at a point is $n^2$. After dephasing, the leading excitation coefficient above free vacuum, divided by the common coupling squared, is

$$
 \sum_{n=1}^3 \frac{nN_n}{2}
 \left(|\widehat h(n-1/2)|^2+|\widehat h(n+1/2)|^2\right).
$$

Use independent preparations. Let $h_0$ be the convolution of two unit-area boxes each of width $4\alpha$, a tent of duration $\Delta=8\alpha$. For $\alpha=\arcsin(0.01)$ choose

$$
 h_j(u)=2^{-j}\sum_{k=0}^j(-1)^k {j\choose k} h_0(u-k\Delta),
 \qquad j=0,1,2 .
$$

The longest lasts under 0.241. Removing a common $(\sin\alpha/\alpha)^4$, the recorded **R0,R1,R2** vector equals $HN$ with

$$
 H_{jn}=\frac n2\sum_{m=2n\pm1}
 \left(\frac{\sin(m\alpha)}{m\sin\alpha}\right)^4
 \sin^{2j}(2m\alpha).
$$

The entries are rational by multiple-angle identities. Exact elimination recovers all three occupations from these three settings.

### An alternative without waiting for phase averaging

Before dephasing, each oscillator also contributes an anomalous term proportional to the product of its two sideband amplitudes. Null at least one of each pair. Take $\alpha=\arcsin(0.005)$ and use five adjacent tents with coefficients of the polynomial

$$
 \prod_{r\in S}\frac{1-2c_r z+z^2}{2(1+c_r)},
 \qquad c_r=\cos(4r\alpha),\qquad
 S=\{3,5\},\{1,5\},\{3,7\}
$$

in three separate settings. At $m/2$ the shift factor is $z=\exp(4im\alpha)$. Each choice cancels one or both of each pair $(1,3),(3,5),(5,7)$. Replace the last sine power in $H$ by $[\prod_{r\in S}(c_m-c_r)/(1+c_r)]^2$ to obtain the invertible matrix for **blind0,blind1,blind2**. The duration is under 0.201. The offset pulse example gives only $(4.30,6.01,2.58)\times10^{-11}$ after the same normalization convention. Precise frequency control, cancellation, vacuum calibration and sufficient statistics would all matter. Additional occupied levels can invalidate both inversions.

The [clock bound](clock.md) applies to switch and probe together. Either short design clears the time test after a 0.15 release in the auxiliary continuation. The first assumes dephasing is already complete. Uniform averaging over a full delay period of length $\pi$ would exceed the remaining time. Neither complete design fits after a 0.40 release. The 0.40 results are cylinder comparisons.

### Why inferring the average from delays alone is delicate

For one fixed profile, the response versus delay is a constant plus sines and cosines at $2,4,6$. Recovering that constant exactly with arbitrary coefficients over a centered delay interval of length $L<\pi/2$ amplifies worst-case bounded absolute error by at least

$$
 4u^3+6uv^2-3u,\qquad c=\cos L,\quad u=(1+c)/(1-c),\quad v=2/(1-c).
$$

Indeed with $x=\cos(2\tau)$, the cubic $4(vx-u)^3-3(vx-u)$ is bounded by one on $[c,1]$ but has full-period mean equal to the negative of that expression. The bound is attained by reflecting delays to eliminate the sine terms and taking the full-period mean of the interpolating cubic on $x=c+(1-c)(0,1/4,3/4,1)$, seven delays in total. The code checks the weights using the first four cosine moments $(1,0,1/2,0)$. At $L=\arccos(7/8)$ even this optimum amplifies by 36,495. This statement assumes unrestricted coefficients and one fixed profile. It does not constrain the five-tent design.

## Reading the precision columns

For the first tent family use maximum absolute error **relative to each positive vacuum excess**. At fixed $t$, with $v=(1,t,f(t))$ and $q_j=(Hv)_j/R_j$, the best common rescaling gives error $(k-1)/(k+1)$ with $k=\max q/\min q$. For $j>i$, $q_j/q_i$ increases with $t$ because $H_{jn}/H_{in}$ increases with $n$ and the ratios $v_n(t_2)/v_n(t_1)$ increase weakly with $n$ for $t_2>t_1>0$. This follows by cross-multiplying and pairing terms. The same holds on the chord $v=(1,t,2t/3)$. Minimize $k$ at the crossing of the maximum forward ratio and maximum reciprocal, or an endpoint.

**pair_ppm** uses the first two settings, **single_ppm** all three. **mixture_ppm** allows fluctuating temperatures at unknown gain. For exterior targets the closest point in the closed cone must lie on its boundary, since a small move from any interior point toward the target reduces the error. Test both curve and chord, including limiting rays. The script brackets infima to within $10^{-12}$ then rounds lower estimates down in ppm. **calibrated_floor_ppm** also uses necessary affine inequalities from $0\le d\le1/2$ and a tangent to $g$ at $d$ clipped to that interval. For $c\cdot N+b\ge0$ divide the violation by $\sum_j |(H^{-T}c)_j|R_j$ to obtain a lower bound. A zero floor alone gives no fit guarantee.

## Breaking the ambiguity with number parity

Let $K_1$ denote the **count** in the first oscillator and $N_n$ the mean count per oscillator at level $n$. Conditional on a common temperature, $K_1$ is geometric with tail probability $\Pr(K_1\ge j)=z^j$, $z=\exp(-\beta)$. Thus

$$
 \mathbb E\lfloor K_1/n\rfloor=\sum_{j\ge1}z^{jn}=N_n,\qquad
 \mathbb E(K_1\bmod n)=X-nN_n .
$$

The equalities survive arbitrary temperature mixing by linearity. In particular $d=X-2Y$ is exactly the odd probability and $e=X-3Z$ is the mean remainder modulo three. The offset pulse at duration 0.15 gives $d=0.337016$ on three, $0.338233$ on adapt and $0.338209$ on full. Each calibrated thermal mixture reproducing the first two means would give that same odd probability. By the [singlet parity argument](../HDBLAST_PAIR_20261229/thermal.md), the ideal model starts even and every term in the switch preserves first-mode parity. Dephasing by free rotations leaves parity unchanged. Thus a number measurement could separate these models even though the dephased two-point functions agree. Unknown gain must be resolved to attach a numerical odd probability. Loss and other interactions may destroy the even support.

### A local measurement in an ideal free model

The following construction tests whether a probe at one point could in principle detect this distinction. It assumes the field terminates at $n=3$, unrestricted control and independently prepared copies. A single-mode number counter would instead be spatially global.

Use an auxiliary spin with externally imposed interaction-picture Hamiltonian $\sigma_z h(t)(R\chi)(t)/2$ at a point, with real $h$. If $F_n=\int h(t)\exp(int)\,dt$ satisfies $F_2=F_3=0$ and $F_1=W=u+iv$, the spin branches apply opposite first-mode displacements $\exp(\mp i(uq+v\pi_1)/2)$ up to a shared phase. Here $q,\pi_1$ are the first canonical pair and the constant harmonic is one. The field commutator at distinct times is scalar, so time ordering contributes only a phase proportional to $\sigma_z^2$. Preparing the spin along positive $x$ and reading $\sigma_x$ gives mean $\mathrm{Re}\langle\exp(i(uq+v\pi_1))\rangle$.

Randomize $(u,v)$ with density $\alpha\exp[-\alpha(u^2+v^2)/4]/(4\pi)$, $\alpha=1/8$. The angular integral removes number off-diagonals. At $s=(u^2+v^2)/4$ the diagonal Weyl element for count $k$ is $\exp(-s)L_k(2s)$ by normal ordering, with $L_k$ the Laguerre polynomial. Integrating the polynomial term by term gives the mean spin reading

$$
 M=\frac{\alpha}{1+\alpha}\mathbb E\left[\left(\frac{\alpha-1}{\alpha+1}\right)^{K_1}\right].
$$

Suppose calibrated occupations give $X\le1.5$ and $d\ge0.30$, as in the three offset pulse examples above. For even counts, $(7/9)^k\ge 1-(k/2)(1-49/81)$, hence $M\ge19/243\approx0.07819$. At fixed temperature the geometric series gives $M_t=\alpha(1-2t)/(1+\alpha(1-2t))$. This is concave in $t$ and decreasing. Every matching mixture therefore has $M\le M_d\le1/21\approx0.04762$.

Set the reading to zero for $|W|>16$ without applying any pulse. This costs at most $\exp(-8)$ in mean. If systematic bias is independently bounded by 0.001 and 110,000 trials are independent with readings in $[-1,1]$, Hoeffding's inequality bounds the probability of absolute sampling error above 0.01 by $2\exp(-5.5)<0.01$. Even with all three errors a threshold of 0.063 separates the predictions on that event of small sampling error. This is a conditional statistical calculation. It assumes those occupation bounds and does not establish the required control precision.

### An exact filter with severe cancellation

Use six adjacent unit-area tents, each the convolution of two width-$D/2$ boxes with $D=0.04$. Their weights are the coefficients in ascending powers of $z$ of

$$
 (a+bz)\prod_{m=2,3}(1-2z\cos(mD)+z^2).
$$

At $z=\exp(inD)$ the two unwanted harmonics vanish. With the first tent beginning at zero,

$$
 F_1=C(a+b e^{iD}),\quad
 C=4e^{5iD/2}\left(\frac{\sin(D/4)}{D/4}\right)^2
  (\cos D-\cos 2D)(\cos D-\cos 3D).
$$

Set $b=\mathrm{Im}(W/C)/\sin D$ and $a=\mathrm{Re}(W/C)-b\cos D$. At $W=16i$ the sum of absolute tap weights is about $2.06\times10^8$. After the first tent alone, the first mode has gained about $5.22\times10^{12}$ in conformal energy. Small final excitation would conceal the enormous transient cost.

### A necessary energy bound for any such real drive

This obstruction persists even with a different pulse shape in this spin protocol. Let $h$ be integrable on $[0,L]$, $F(t)=\int_0^t h(s)e^{is}\,ds$ and $W=F(L)$. Assume the same exact zeros at 2 and 3. Reality gives zeros at $-2,-3$ as well. Define

$$
 P(x)=e^{ix}-\frac{-e^{-3ix}+2e^{-2ix}+6e^{2ix}-2e^{3ix}}5 .
$$

Then $P(0)=0$ and $\int_0^L h(t)P(t-L)\,dt=e^{-iL}W$. Integrate by parts against $F'=he^{it}$. Both boundary terms vanish. Direct differentiation gives

$$
 |P'(x)-iP(x)|=\tfrac45|3\sin(2x)-2\sin(3x)|\le4|x|^3.
$$

Indeed the derivative inside the absolute value on the right of the equality is $12\sin(5x/2)\sin(x/2)$, bounded by $15x^2$ in magnitude. Integration therefore yields $|W|\le L^4\sup_t|F(t)|$. Each spin branch displaces the first oscillator by amplitude of modulus $|F(t)|/(2\sqrt2)$. For the zero-mean states considered here the increase in its free oscillator energy is $|F(t)|^2/8$. Consequently

$$
 \sup_t \Delta E_1(t)\ \ge\ \frac{|W|^2}{8L^8}.
$$

After release duration 0.15 the [necessary clock bound](clock.md) leaves $L<0.36$. At $|W|=16$ the lower bound alone exceeds 113,430. **If** the only available conformal energy is the offset wall budget below 601 and all remaining contributions including apparatus and interaction sum to a nonnegative amount at every time, then $|W|<1.17$. In that class the wall cannot fund the proposed randomized test. A time-dependent interaction can have negative energy, so the cap does not follow from the spin Hamiltonian alone. The bound applies to this linear spin drive with exact harmonic cancellation. The assumption of unrestricted free evolution in the calculation would itself become questionable for such large excursions on the shell. It leaves other readouts, extra resources and the full coupled gravity problem open.

## Reproduction

Run **python3 -IB witness.py** with Python 3.10 or newer. Add **--write** to regenerate the table. The checks include complex Fourier sums, synthetic thermal and nonthermal controls, calibrated mixtures of five temperatures and reconstruction from both probe families. Calculations condition on the supplied decimals. Rows with fewer than three levels or all occupations below $10^{-9}$ in absolute value are omitted.
