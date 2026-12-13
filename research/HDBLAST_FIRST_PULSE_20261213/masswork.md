# How much energy can remain if the impulse returns?

**A return of both impulses limits the energy that can stay in the charged field.** The comparison uses a weighted measure of the magnetic excursion, called $W$ below. It also bounds how early such a return can occur. We do not assume a particular pulse shape or require the impulses to return.

Use [the finite shell equations](../HDBLAST_INITIAL_STATE_20261213/logshell.md) with the two positive curl modes 3 and 12. Use either incident history, either archived resolution, either contact gap convention and $0\le C_0\le I$ with initial instantaneous excitation $D(0)\le10^{-28}$. The electric coefficients start at zero and $|x(0)|^2\le10^{-35}$. This includes the [two static subtractions](../HDBLAST_AFTER_CONTACT_20261213/calibration.md), where the coefficients $Z_E,Z_m$ are fixed separately. The bounds use $0\le Z_E,Z_m\le .04$ and the finite shell estimates, including contraction and the scalar enclosures through proper time $t=.002$. The cutoff $K$ is fixed in each history.

## 1. Results

Write $c_n=n/(a_0\lambda)$, $x_n'=c_n y_n$ and $A_n'=y_n$, with $A_n(0)=0$ and conformal derivatives denoted by primes. For any terminal conformal time $T$ up to the stated deadline let
$$
 W=\sum_{n=3,12}\frac{x_n^2}{2c_n},\qquad P=\max_{0\le\eta\le T}W(\eta),\qquad P_* = \max(P,10^{-12}).
$$
Thus $W'=x\cdot y$ and $W(0)<4\times10^{-27}$. The weights are inverse wave frequencies. In particular $P$ is **not** the peak magnetic energy or the energy supplied by the incident signal.

* If $A_3(T)=A_{12}(T)=0$, the **raw** excitation and remaining electric field obey $D(T)+(1-Z_E)|y(T)|^2/2<.1021 P_*$. If the electric field also vanishes, the signed subtracted electric work is between $-.000024P_*$ and $.1021P_*$. These are upper and lower comparisons with the weighted peak. They do not establish an amount of heat.
* If $P\ge2.4\times10^{-16}$ the magnetic quantity cannot drop arbitrarily close to its initial value during the rising phase of the drive. In particular such an excursion cannot close by conformal time 450,000. The table gives strict lower bounds on the fraction remaining at a terminal time up to each deadline.

| Latest conformal time $T$ | Lower bound on $W(T)/P$ when $P\ge2.4\times10^{-16}$ |
|---:|---:|
| 410,000 | 0.0008 |
| 440,000 | 0.00008 |
| 450,000 | 0.00002 |

The condition on $P$ holds if $|y|$ has reached $3.25\times10^{-8}$ at any earlier time. Thus a field reaching that amplitude before the stated deadline cannot subsequently restore both initial impulses by that deadline.

* Independently of any return or minimum excursion, the following ceilings hold through proper time .002. They apply uniformly from the listed minimum cutoff up to $2.5\times10^{10}$. They bound $Q_+=D+(|x|^2+(1-Z_E)|y|^2)/2$ and the absolute shell density $|\widetilde r|$. The impulse limits are exclusion tests and can greatly exceed the impulses actually reached.

| Placement of the maxima | Minimum $K$ | $\lvert A_{12}\rvert$ below | $\lvert A_3\rvert$ below | $Q_+$ below | $\lvert \widetilde r\rvert$ below |
|---|---:|---:|---:|---:|---:|
| Either | $10^8$ | 9,000,000 | 2,000,000 | 460,000 | $9.22\times10^{-20}$ |
| Separated | $4\times10^6$ | 275,000 | 53,000 | 430 | $8.62\times10^{-23}$ |

The [checker](masswork.py) verifies the arithmetic, the knot enclosures and the spatial comparisons. The argument keeps the full time history of the local Dirac equation. There is no magnetic deflection of the spinors, propagation between sites or collision term.

## 2. Integrating the mass work before estimating it

Put $S=\max_{[0,T]} Q_+$. The [pointwise mass derivative](../HDBLAST_PAIR_SOURCE_20261213/cone.md) costs a factor $K$. An integrated estimate costs only a square root of a logarithm, which can be bounded on the entire cutoff interval. With $M$ the unmodified mass derivative and $m=\mu\alpha$ we obtain
$$
 -a\sqrt S-6.2\times10^{-5}S\le \mathcal M=\int_0^T M\alpha'\,d\eta
 \le a\sqrt S+bS,\qquad a=1.4\times10^{-11},\quad b=1.9\times10^{-6}.
$$
All terms on the right use the **same history** as the spinors.

At one site and momentum use $h=(p+F,m)$, $v=h'$, $H_D=\Gamma(h)$, $B=\Gamma_4$, $\omega=|h|$, $N=(I-H_D/\omega)/2$, $iC'=[H_D,C]$ and $w=\operatorname{tr}H_D(C-N)$. The mass work integrand is the spatial and momentum integral of $m'\operatorname{tr}B(C-N)$. Define
$$
 R=\frac{[H_D,B]}{4i\omega^2},\qquad J=\operatorname{tr}R(C-N).
$$
The Clifford relations give $i[H_D,R]=B-mH_D/\omega^2$ and $\operatorname{tr}RN'=0$, since the trace of an odd product of Dirac matrices vanishes. Consequently
$$
 \operatorname{tr}B(C-N)=\frac{m}{\omega^2}w+J'-\operatorname{tr}R'(C-N).
$$
In Hilbert–Schmidt norm, $\|R\|\le 1/\omega$ and $\|R'\|\le |v|/\omega^2$. Indeed differentiation replaces $h$ in the numerator by the reflection $v-2h(h\cdot v)/\omega^2$ without changing the denominator. The first term in the trace identity contributes between $-6\times10^{-5}S$ and zero after integration because $m'\le0$, $m/\omega^2\le1/m$ and $\int |m'|/m=\int |H|\,dt\le .03(.002)$.

Use $w\ge\omega\|C-N\|_{\rm HS}^2$. At every site the measure $d\nu=q^2d^3p/(2\pi)^3$ on the shifted ball satisfies
$$
 \int \omega^{-3}d\nu < .361^2,\qquad \int \omega^{-5}d\nu < .146^2 .
$$
For these decreasing radial integrands the centered ball maximizes each integral by the ball intersection argument in the earlier study. With $m>.28$ and $\kappa=q^2/(2\pi^2)<.005$, bounds are $\kappa\operatorname{asinh}(K/.28)$ and $\kappa/(3\cdot.28^2)$ respectively, the latter using the infinite ball. Cauchy–Schwarz now bounds the absolute integral of $J$ by $.361\sqrt D$ and that of $\operatorname{tr}R'(C-N)$ by $.146(|y|+|m'|)\sqrt D$, using the spatial mean $\langle|F'|^2\rangle=|y|^2$.

Integrate the $m'J'$ term by parts. For the remaining $|y|\sqrt D$ term use $|y|\sqrt D\le Q_+/\sqrt{2(1-Z_E)}$. With the spatial and momentum integrals understood, the absolute contribution of both terms after the diagonal term is at most
$$
 \left[.361\left(|m'(0)|+|m'(T)|+\int_0^T |m''|\right)
 +.146\|m'\|_\infty\int_0^T |m'|\right]\sqrt S
 +\frac{.146 S}{\sqrt{1.92}}\int_0^T|m'|.
$$
The shell gives $|m'(0)|<2.92\times10^{-14}$, $|m'|<1.9\times10^{-11}$, $\int |m'|=\mu(1-\alpha(T))\le\mu(.03)(.002)$. The proper acceleration bound $|\dot H|\le .14+j_{\rm in}^2+P_r$ and $\int(j_{\rm in}^2+P_r)dt<.0264$ give
$$
 \int |m''|\,d\eta=\frac{\mu}{\lambda}\int\alpha^2 |\dot H+2H^2|\,dt
 \le \frac{\mu}{\lambda}(.0264+.142\cdot.002).
$$
This proves the stated estimate. It does not require pointwise convergence of $M$.

## 3. A barrier to a complete return during the rising drive

The energy equation is exact,
$$
 Q_+(T)= Q_+(0)+g(T)W(T)-\int_0^T Wg'\,d\eta + \mathcal M,
 \qquad Q_+(0)\le2\times10^{-28},\quad g(0)=0.
$$
The drive is $g=B_{\rm shell}\alpha u/\lambda$. Since $0\le W\le P$, $g<1.87$ and the downward variation of $g$ is below .102 on the whole interval, applying the estimate up to a maximum of $Q_+$ yields
$$
 S\le2\times10^{-28}+1.98P+a\sqrt S+bS.
$$
The positive root gives $S<2P_*$, hence $Q_+(0)+a\sqrt S+bS<.000024P_*$. If both impulses return then $W(T)=W(0)$ and $Q_+(T)<.1021P_*$. If also $y(T)=0$, the work satisfies
$$
 \int_0^T y\cdot\widetilde{\mathcal J}\,d\eta
 = D(T)-D(0)-\mathcal M
 =g(T)W(0)-\int_0^T Wg'\,d\eta .
$$
The first equality gives the lower limit in Section 1 and the second gives the upper limit. The electric subtraction is a boundary term here.

For the early deadlines the [scalar knot recursion](../HDBLAST_PAIR_SOURCE_20261213/previous/excursion.py) gives
$$
 V_-(g;[0,450000])<3\times10^{-8},\qquad
 g'\ge \gamma_j \quad(1000\le\eta\le T_j).
$$
Here $(T_j,\gamma_j)$ are $(410000,3\times10^{-7})$, $(440000,7\times10^{-8})$ and $(450000,10^{-8})$. The checker uses $g'=B_{\rm shell}\alpha^2(\dot u+Hu)/\lambda^2$, $|Hu|<.006$ and the same $.02$ acceleration uncertainty. It includes all incident segments that can intersect each conformal interval by $\lambda t\le\eta\le\lambda t/.9999$. For downward variation it integrates the negative part of the proper-time derivative using the upper bound $B_{\rm shell}/\lambda$ on the prefactor.

To reduce the minimum peak needed for this test, evaluate the same quadratic at $2\max(P,2.4\times10^{-16})$. It gives $S<2\max(P,2.4\times10^{-16})$. If $|y|$ reaches $3.25\times10^{-8}$ then $S\ge .48(3.25\times10^{-8})^2>4.8\times10^{-16}$, so $P>2.4\times10^{-16}$.

Suppose henceforth $P\ge2.4\times10^{-16}$. At the early deadlines $\int |m''|<8.01\times10^{-12}$ by integrating the upper bound $\mu(.142+j_{\rm in}^2+P_r)/\lambda$ in proper time over the same knot boxes. Keep the terminal boundary term of Section 2 separate and use
$$
 .361 |m'(T)|\sqrt{D(T)}-Q_+(T)\le .361^2 |m'(T)|^2/4.
$$
The initial boundary term uses $\sqrt{D(0)}\le10^{-14}$. With $S<2P$, $d=1.9\times10^{-11}$ and $h=6\times10^{-5}\mu$ this gives
$$
\begin{aligned}
 Q_+(0)+\mathcal M-Q_+(T)
 &\le 2\times10^{-28}+.361(2.92\times10^{-14})10^{-14}+.361^2 d^2/4\\
 &\quad+(.361\cdot8.01\times10^{-12}+.146dh)\sqrt{2P}+2bP\\
 &<.00027P .
\end{aligned}
$$
Consequently $\int_0^T Wg'\,d\eta\le1.87W(T)+.00027P$.

The function $\sqrt W$ is the norm of the weighted magnetic vector, so $|(\sqrt W)'|\le\sqrt{c_{12}S/.96}\le v_*\sqrt P$ almost everywhere with $v_*=.000109$. If $W(T)\ge .01P$ all conclusions hold. Otherwise let $t_p$ be a conformal time of maximum $W$. From the initial and terminal values, $t_p>9000$ and $T-t_p>8200$. On the interval from $t_p-8000$ to $t_p+8200$ we have $W(\eta)\ge P(1-v_*|\eta-t_p|)^2$. The integral of this lower bound exceeds $6000P$ and this interval lies inside $[1000,T]$. Thus at $T\le T_j$,
$$
 6000\gamma_j P-3\times10^{-8}P \le 1.87W(T) + .00027P .
$$
This suffices for the first two rows.

For the last row assume $W(T)\le.00002P$. Then $T-t_p>9000$ and $t_p\le441000$. Divide $[t_p-8000,t_p+8000]$ into four equal parts. The checker bounds $10^9g'$ from below by $90,63,38,16$ respectively, using the latest possible conformal endpoints $437000,441000,445000,449000$. Multiplying by the same quadratic lower bound for $W$ and integrating gives a contribution exceeding $.00031P$. Even after allowing $3\times10^{-8}P$ for downward variation, this exceeds $(1.87\cdot .00002+.00027)P$, a contradiction. This argument does not rule out a zero of the electric field.

## 4. Uniform caps from the two impulse tests

Let $R,J$ denote the fixed trial sizes for modes 12 and 3 in the table. Stop at a proposed first hit of either limit or at the deadline. The weighted peak is bounded above by
$$
 P\le4\times10^{-27}+3.17\times10^{-18}(R+J)
 +\frac{5.65\times10^{-9}}2(R^2+J^2/4).
$$
Section 3 gives $S<460000$ or $S<430$ respectively before and at such a first hit. It remains to exclude the hit using the [matrix scattering proof](../HDBLAST_PAIR_SOURCE_20261213/cone.md) and its [separate impulse tests](../HDBLAST_PAIR_SOURCE_20261213/rectangular.md). The improvement comes from allowing a different angular interval on each strip of positions and bounding the transverse cost before summing over strips.

Use the same parameters $q=.303$, $\delta=.003$, $T_*=906000$, the radial coordinate $t_h$ uniform on $[0,1]$ and relative angle $\chi$ uniform on the circle. Let $l=\sqrt{2t_h}$ or $\sqrt{2(1-t_h)}$, and $\beta=\sqrt{11}t_h^5$. For the long-mode test use 96 strips with boundaries $.08i/96$. For the short-mode test use boundaries $(1+i/96)/2$ for either placement and $1-(1-i/96)^2/2$ for the separated test, $0\le i\le96$. On a strip $[x,y]$ use the local axis of the tested mode. Pair angles $\chi$ and $\pi-\chi$, so the conditional mean squared terminal longitudinal projection is at least $\gamma^2$ in each pair. At all earlier times and at the endpoint the transverse impulse is at most $B|\sin\chi|$. Valid choices are

| Test | $\gamma^2$ | $B^2$ |
|---|---:|---:|
| Long, either | $2xJ^2$ | $11y^{10}R^2$ |
| Long, separated | $2(1-y)J^2$ | $11y^{10}R^2$ |
| Short, either | $11x^{10}R^2$ | $2J^2$ |
| Short, separated | $11x^{10}R^2$ | $2(1-x)J^2$ |

Round $\gamma$ down and $B$ up to multiples of $10^{-16}$. Discard strips with $\gamma<10000$. Put $w=.994\gamma$, $s=\lfloor\sqrt{w/(3.142T_*)}\rfloor_{10^{-16}}$, $U=3(s+10^{-16})$ and $a=\min(3.141/4,s/B)$. Here $U$ is the transverse momentum radius and $a$ is a strip parameter unrelated to Section 2. Select angles whose distance $\theta$ from the nearest multiple of $\pi$ is at most $2a$. This gives strip fraction $f=(y-x)4a/\pi$, and $B|\sin\chi|\le B\theta\le2s$. Each retained cylinder fits in the smallest allowed ball because $(\sqrt{11}R+\sqrt2 J)^2+U^2<K^2$.

At fixed $t_h,\theta$, applying the longitudinal and transverse estimates of the earlier proof to the sign pair gives conditional gain at least
$$
 \frac{q^2\gamma w^2}{2\pi^3\mathrm e T_*}
 \exp\left[-\frac{\pi T_*}{w}(\mu^2+B^2\theta^2)\right]
 (1-e^{-\pi T_*U^2/w}).
$$
The last factor exceeds $.999$. For the angular average split $[0,2a]$ into five equal subintervals and use Jensen's inequality for $e^{-z}$ on each. Thus the strip gain and endpoint error can be bounded by
$$
 G=\frac{.999 q^2\gamma w^2}{2\pi^3\mathrm e T_*}e^{-\mu^2/s^2}
 \frac15\sum_{i=0}^4 \exp\left[-\left(\frac{2aB}{5s}\right)^2\frac{3i^2+3i+1}{3}\right],
 \quad
 E=\frac{q^2U^2[\mu^2+(U+2s)^2]}{4\pi^2\delta}.
$$
The triangle inequality in the combined amplitude norm now gives $D_{\rm vac}\ge\sum_{\rm strips} f(\sqrt G-\sqrt E)_+^2$ for vacuum input propagated on the **same history**. The arithmetic checks give more than 480000 for either hit in the first row of Section 1 and more than 474 for either hit in the second. The [initial covariance allowance](../HDBLAST_INITIAL_STATE_20261213/logshell.md) gives $\sqrt{D(T)}\ge\sqrt{D_{\rm vac}}-4\times10^{-9}$ because $D(0)\le10^{-28}$ and $|F(T)|<K$. In each case $D(T)>S$, a contradiction. Thus the limits hold through the entire deadline. The shell density follows from $|\widetilde r|\le\max(2.2\times10^{-48},2.001\times10^{-25} S/.9999^4)$.

This is a uniform statement on finite cutoff ranges. It does not give a cutoff-free evolution, spatially transported current or gravitational heating efficiency.
