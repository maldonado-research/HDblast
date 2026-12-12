# Why the coupling must weaken during the pulse

For either calibrated launch, a first turn from contraction to expansion requires both of the following in the scalar model.

* For **early capture**, the magnitude of the coupling $b$ must exceed 32 somewhere in donor time $0\le s\le 0.00065$.
* For **later release**, after the ray emitted at $s=0.002$ arrives, $|b|$ must fall below 6.2 somewhere before receiver time $t=0.0067$ from first light. The last ray arrives after $t=0.0078$.

Thus the magnitude has to decrease by a factor greater than five while the pulse is still arriving. **No constant coupling works.** The same exclusion holds for any nondecreasing $|b|$. The argument allows time dependence, changes of sign and an arbitrary sign for the input at fixed power. It does not require that the field reach the crest. The two limits are necessary conditions and leave open which varying couplings work.

## 1. Energy and the radiation budget

Assume the calibrated, reflection-symmetric dust launch of the [preceding study](https://github.com/maldonado-research/HDblast/blob/d4de9f71170d31c68830614d1de9843baedccf23/research/HDBLAST_PARTICLE_INJECTION_20261212/obstruction/README.md), an initially empty receiver and regular separated surfaces through the proposed turn. Use $u=\dot\phi$, $F=j^2$, and the normalization

$$
\dot u=2bj-(b^2+1+3H)u-V_{,\phi},\qquad
\dot r=(j-bu)^2+u^2-4Hr .
$$

Here $j$ is the signed incident amplitude, $r$ is retained radiation and a dot denotes receiver proper time. The coupling of the input to the scalar and the associated damping are tied together. The scalar energy $X=u^2/2+V$ and total density $e=X+r$ satisfy

$$
\dot X=2bju-(b^2+1+3H)u^2,\qquad
\dot e=F-3H(e+p),\qquad e+p=u^2+4r/3 .
$$

Assume the stated nonnegative potential with $V=A(\phi/d)^2(3-2\phi/d)$ up to $d=0.0012$, including the negative side, and $A=0.01272$. Energy in $(j-bu)^2$ feeds the radiation fluid on the shell. If it instead escapes, these inequalities need rederivation.

Suppose the shell first returns to $H=0$. Write $a_0=4.7$ and $\mu$ for the bulk mass. The [dust mass floor](https://github.com/maldonado-research/HDblast/blob/29faaf7cade90ff7bd5d6cd343fa7d428b43586c/research/HDBLAST_SOURCE_MOTION_TURNAROUND_20261210/rest/README.md) gives $\mu\ge m=9.388$ even if the source emits half its rest energy. Since $\dot H\ge0$ at the first return,

$$
\dot H=D-(1+e)(3u^2+4r)-F,\qquad D=a^{-2}-2\mu/a^4
$$

requires $a^2\ge2m$ there. The constraint $H^2=e(2+e)+\mu/a^4-a^{-2}$ gives $e\le\sqrt{1+1/(4m)}-1<0.01323$ at the turn. During contraction $\dot e\ge F$, so the cap holds throughout. Together with $\mu\le22.09$, this gives $|H|<0.2$ and $D<0.007$. Thus $a>4.69$ through the first 0.010 receiver units or until any earlier turn.

At first light $-0.000046<H<-0.000045$. Section 2 below bounds the arrival time of the $s=0.002$ ray by 0.00157 and the energy delivered by then, $W_1=\int a^3F\,dt$, from below by 1.3311. No turn is possible by that arrival since $\dot H<0.007$. From then through $t=0.010$,

$$
-H\ge0.000045+W_1/a_0^3-0.007(0.010)>0.0127 .
$$

Consequently the turn must be later. Suppose $a^3r$ has reached $C=0.084$ by $t=0.010$. This quantity cannot decrease during contraction. Thereafter $\dot H\le f(a)=a^{-2}-2m/a^4-4C/a^3$, so the turn would require $a\ge a_c=2C+\sqrt{4C^2+2m}$. Integrate $dH^2/d\ln a=2\dot H$ from the proposed turn to the radius at time 0.010. Extending the integral over the nonnegative part of $f$ gives

$$
H(0.010)^2 \le 2\int_{a_c}^{a_0} f(a)\,d\ln a
= [-a^{-2}+m a^{-4}+8C/(3a^3)]_{a_c}^{a_0}
<0.000157702 < 0.0127^2 .
$$

This contradicts the infall speed. Hence throughout the first 0.010 receiver units, radiation satisfies $r<r_* = 0.084/4.69^3$.

## 2. Clock and energy bounds without solving the capture dynamics

Let $E=E_0 x$ denote the remaining proper energy of each donor, with $0.978<E_0<0.979$ and monotone $1/2\le x\le1$. Set $g=ds/dt$, $Y=g/x$ and $P=-dE/ds$. The two faces deliver $F=2Pg^2/a^3$. In particular

$$
dW=-2E_0 Yx\,dx,\qquad |j|dt=\sqrt{2P/a^3}\,ds .
$$

The [clock identity](https://github.com/maldonado-research/HDblast/blob/d4de9f71170d31c68830614d1de9843baedccf23/research/HDBLAST_PARTICLE_INJECTION_20261212/obstruction/README.md) holds because $\dot e+3H(e+p)=F$ is unchanged. With donor radius $R$, speed $v=dR/ds$ and $\beta_i=\sqrt{1+R^2+v^2}$,

$$
x\frac{dY}{ds}=-\frac{[R+2E(\beta_i-v)/R^3]/a+D}{1+e+H}-H+3(e+p).
$$

At first light $1.842<Y<1.84202$. Continue the bounds while $1.80\le Y\le1.89$ and $4.59\le R\le4.80$, stopping at any earlier turn. Then $g\ge0.9$ and the emission duration below 0.00832 fits within 0.010 receiver units. The angular junction gives $\beta_i=\mu/(4E)+E/R^2<11.4$, so $|R-4.6953|<11.4(0.00832)$. For $a>4.69$ one has $-0.047<D<0.007$ and $H>-0.02$ by integrating the acceleration with $\int Fdt\le e$ and $e+p\le2e$. Since $\beta_i+v=ga(1+e+H)+2E/R^2$, one has $\beta_i-v=(1+R^2)/(\beta_i+v)<5.9$. Substituting these ranges gives $-1.2<x\,dY/ds<0$, keeping $R,Y$ strictly inside the assumed ranges. Thus $Y<1.843$ throughout illumination and $Y>1.83$ through $s_1=0.002$. The preceding infall argument excludes an earlier turn, so the bounds apply up to the last ray.

Use $s_0=0.00065$ and $s_1=0.002$ with receiver arrival times $t_0,t_1$. On $s\le s_1$ the total density satisfies

$$
L(s)=\frac{1.83(0.978)(1-x^2)}{4.7^3}\le e\le
U(s)=\min\left(0.01323,\frac{1.843(0.979)(1-x^2)4.7^3}{4.69^6}\right).
$$

The lower inequality uses $\dot e\ge F$. The upper uses $(a^6e)^{\cdot}=a^6 F+3Ha^6(e-p)\le a^6 F$. In each donor cell of width $h$, use $\Delta t\le h/(1.83 x_{\rm right})$ and $|\Delta\phi|\le\Delta t\sqrt{2U_{\rm right}}$. Summation gives $t_1<0.00157$ and $|\phi(t_1)|\le Z<0.000187$. The last ray arrives no earlier than $[s_1+(0.00831-s_1)/x(s_1)]/1.843$ because $x$ is nonincreasing.

## 3. Early coupling required to avoid excess radiation

Since $1+3H>0$ and $|u|\le\sqrt{2X}$, the scalar work equation gives $d\sqrt X/dt\le\sqrt2 |b j|$, also by continuity from $X=0$ using $\sqrt{X+\epsilon}$ and taking $\epsilon\downarrow0$. Cellwise Cauchy–Schwarz gives

$$
\int_0^{t_0}|j|dt\le J=\sum_{s\le s_0}
\sqrt{2(0.979) h(x_{\rm left}-x_{\rm right})/4.69^3}.
$$

To reach $X(t_0)=e(t_0)-r(t_0)>L(s_0)-r_*$, the early peak must satisfy

$$
\sup_{[0,t_0]}|b|\ge \frac{\sqrt{L(s_0)-r_*}}{\sqrt2 J} .
$$

## 4. Later coupling required to avoid draining the field

After $t_1$, consider the path until $|\phi|$ first reaches $z_*=0.0005$. For $z=|\phi|\le z_*$ the larger potential at the two possible signs is $V(-z)$. Thus

$$
|u|\ge w(z)=\sqrt{2[L(s_1)-r_*-V(-z)]}>0.084 .
$$

The field velocity cannot change sign here. Even a path going through zero must exit by $t_1+2Z/w(Z)+\int_Z^{z_*} dz/w(z)<0.0067$. This lies inside the interval on which $r<r_*$, so the bound holds until exit. Between $t_1$ and exit the field traverses every absolute displacement from $Z$ to $z_*$. Hence

$$
\int u^2dt\ge K=\int_Z^{z_*} w(z)\,dz .
$$

Over that interval $\int (j-bu)^2dt\le r_*-K$ by the radiation equation. The remaining drive obeys $\int j^2dt\le Q=1.843(0.979)[x(s_1)^2-1/4]/4.69^3$. The triangle inequality applied to $bu=j-(j-bu)$ gives

$$
\inf |b|\le \frac{\sqrt Q+\sqrt{r_*-K}}{\sqrt K}.
$$

This limit comes from the same coupling that delivers the energy also damping the field. It would change for a different energy balance, a different expansion law, incoming power with a different duration or a new reservoir.

## 5. Numerical enclosures

| Preparation | Early peak lower bound | Later minimum upper bound | Exit time upper bound | Last ray time lower bound |
| --- | ---: | ---: | ---: | ---: |
| Center | 33.80 | 5.94 | 0.006635 | 0.007864 |
| Offset | 33.02 | 6.11 | 0.006632 | 0.007849 |

The [floating-point check](check.py) compares the donor mode decomposition with a matrix exponential. It requires agreement within $10^{-11}$ and allows $10^{-9}$ error on each endpoint fraction $x$. The two grids have 80 and 160 donor cells through $s_1$. Right endpoint sums with 200 and 400 cells give an upper bound on travel time and a lower bound on $K$. [Both grids](results.json) give the limits 32 and 6.2.

### Independent arithmetic check of the table

The [second program](certificate.py) checks each displayed inequality independently on the finer partition. Run `python -I -B certificate.py --research PATH_TO_RESEARCH`. It treats the original decimal inputs in the archived JSON as exact and uses only integers and rational numbers. This checks the finite inequalities in the argument, including the source fractions, without relying on floating-point accuracy or certifying the separate simulations.

For the first-light bounds, the optical delay integrand $1/(1+R^2-a_0^2/R^2)$ decreases with $R$. The receiver integrand $a/(a^2-\tau)$ with $a=\sqrt{a_0^2-\tau^2}$ lies between $1/a_0$ and $0.213$ through proper time $\tau=0.001006$ from rest. Endpoint bounds put first light between $0.000995$ and $0.001006$. The program checks the resulting clock, mass and acceleration bounds in sections 1 and 2.

For the donor let $M$ be its real four-dimensional generator, $y(0)=(\cos\theta,\sin\theta,0,0)$, and $x=(1+\|y\|_2^2)/2$. The symmetric part of $M$ is negative semidefinite, so exact propagation is contractive. With $h=1/80000$ the Frobenius norm of $hM$ is below $0.3$. The program forms the degree-20 Taylor sum of $\exp(hM)y$ recursively at scale $S=10^{40}$. Each vector term rounds down with Euclidean error at most $2/S$. Earlier term errors propagate with multiplier at most $0.3$, so their total contribution to the sum is below $100/S$.

For an input vector of norm at most two, the omitted series contributes at most $4(0.3)^{21}/21!$. The initial sine and cosine expansions through degree 20 satisfy the same allowance because $|\theta|<0.1$. Contractivity then bounds the state error by $161[100/S+4(0.3)^{21}/21!]<10^{-25}$, preserving the assumed norm limit by induction. This suffices for the program's $10^{-20}$ allowance on each $x$. Remaining square roots use integer square roots with outward bounds. Durations round upward and the kinetic integral rounds downward.

## 6. The drop must last

The argument controls more than the two extremes. In section 3, dividing the required $\int |bj|dt$ by $\int |j|dt\le J$ shows that the **early mean of $|b|$ weighted by $|j|$ exceeds 32**. In section 4, the triangle inequality bounds $\|bu\|_2/\|u\|_2$, so the **late root mean square of $b$ weighted by $u^2$ is below 6.2**. The latter interval lasts at least $(z_*-Z)/\sqrt{2(0.01323)}>0.0019$. In particular, times with $|b|\ge32$ can account for less than $(6.2/32)^2<3.8\%$ of $\int u^2dt$ on this interval.
