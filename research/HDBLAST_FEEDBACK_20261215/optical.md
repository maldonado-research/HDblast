# Feedback from stimulated emission before the first collision

[Classical moving source](../HDBLAST_KINETICS_20261215/spectrum.md) · [Statistical factor](../HDBLAST_KINETICS_20261215/statistics.md) · [Arithmetic checks](optical.py)

At $t=\log a=0.001$, the following model gives **over 36 times as many first collisions** as the classical source in the same expansion. The energy entering first collisions is over 2.5 times as large. The statistical factor is evaluated throughout the evolution on the particles still awaiting their first collision.

| Parent occupation $P$ | Lower bound on $Z$ | Ratio of $Z$ | Ratio of first-collision counts | Ratio of processed energies |
|---|---:|---:|---:|---:|
| $0.01\le P\le1$ | 0.00073 | >6 | >36 | >2.5 |
| $P=1$ | 0.00090 | >7.4 | >58 | >3.1 |

All ratios compare with the classical law that sets the emission factor to one. $Z/k$ is the accumulated optical depth for a particle at fixed comoving momentum $k$. The models share the **bare** pair supply. Net injected energy and number can change because we do not renormalize the rate after applying the statistical factor. We prescribe the parent population and obtain no cosmological temperature or observable.

## 1. The specified evolution

Use $T=0.001$ as final time in e-folds. Momenta are in units of the field mass. As in the [classical source](../HDBLAST_KINETICS_20261215/spectrum.md), put
$$
 L=(1-\sqrt{0.9996})/4,\quad R=1/2-L,\quad W=R-L,\quad
 C=0.000663201231,\quad \beta=1.4773856488888,\quad g=5.1\times10^{-7}.
$$
At time $t$, the emitted scalar has comoving momentum $k=e^t y$ and its lepton partner has $p=e^t/2-k$. The [directional law](../HDBLAST_KINETICS_20261215/pauli.md) with $\alpha=1$ gives physical marginal densities
$$
 w_H(y)=2(R-y)/W^2,\qquad w_L(y)=2(y-L)/W^2
$$
on $[L,R]$, zero elsewhere. Denote unprocessed occupations by $h(t,k)$ for each of four scalar states and $\ell(t,p)$ for each of twelve lepton states. Assume equal populations and factorized receiving occupations. The comoving number densities per unit momentum are
$$
 \rho_H=k^2 h/(10\beta),\qquad \rho_L=12p^2\ell/(40\beta).
$$
The bare pair supply is $4Ct e^{-t}$ per e-fold. The **signed** density after applying statistics is
$$
 S(t,k)=4Ct e^{-2t}w_H(ke^{-t})G_P,\qquad
 G_P=1-\ell(t,p)+h(t,k)(1-\ell(t,p)/P).
$$
Evaluate only on the birth band. The lepton source at $p$ is $S(t,e^t/2-p)$. $P=1$ gives forward emission with blocking and stimulation. For $P<1$ the inverse term covers only the matched parent states and directions of this model. Keeping the bare supply fixed across different $P$ is an imposed normalization.

Use species-independent classical removal for every unordered pair of unprocessed particles with cross section $16\pi/s_{\rm inv}$, where $s_{\rm inv}$ is invariant energy squared. With $\rho=\rho_H+\rho_L$, let
$$
 N=\int\rho\,dk,\qquad M_j=\int k^{-j}\rho\,dk,\qquad
 K(t)=\frac{160\beta}{20\pi g}e^{t/2},\qquad Z'=K M_1 .
$$
Subtract $Z'\rho_i/k$ from each species' source at its own momentum $k$. Cumulative number $D$ removed into first collisions and cumulative energy $B$ satisfy
$$
 D'=Z'M_1=(Z')^2/K,\qquad B'=NZ'.
$$
The particle populations and cumulative variables start at zero. The number of binary events is $D/2$. No processed particle contributes to the source or participates again.

For fixed $P$ one may use bounded Borel histories on $[L,e^T R]$ in momentum, extended by zero. The time integral equations contract in sup norm on a bounded ball over a sufficiently short interval. Momentum reflection has norm at most one, moments are bounded linear maps and the sources are locally Lipschitz in occupations. For positivity first clip the partner to its allowed range and use nonnegative populations in the removal coefficient. At $\ell=0,1$ the lepton derivative points inward or vanishes, and at $h=0$ the scalar derivative is nonnegative. The clips therefore have no effect. Using $G_P\le1+h$ and $w_H\le2/W_0$ gives
$$
 1+h(t,k)\le \exp(E t^2/k^2),\qquad E=40\beta_+ C/W_0 .
$$
This and $0\le\ell\le1$ permit continuation. Throughout, $\beta_-=1.477$, $\beta_+=1.478$, $L_0=0.00005<L<L_1=0.000050006$, $W>W_0=0.49989$, $\log(R/L)<J=9.2104$ and $K_-=7{,}370{,}000<K<K_+=7{,}460{,}000$.

## 2. Controlling the inverse moment and the lepton partners

Define $A=8CJ/W_0$. The bare source contributes at most $At$ to $M_1'$ because the mean of $1/y+1/(1/2-y)$ is $2\log(R/L)/W$. Use
$$
 w_H(y)[1/y+1/(1/2-y)]
 =\frac{R-y}{W^2 y(1/2-y)}\le\frac{1}{W_0^2 y}.
$$
Since $G_P\le1+h$,
$$
 M_1'\le At+\frac{4Ct}{W_0^2}\int h(t,k)\frac{dk}{k}-K M_1M_2
 \le At+\left(\frac{40\beta_+Ct}{W_0^2 L_0}-K M_1\right)M_2 .
$$
The second step uses $k\ge L_0$. Thus $M_1(t)\le v t$ with $v=0.000426$. Indeed $AT<v$, and wherever $M_1\ge vt$ the coefficient of $M_2$ is nonpositive.

Take a fixed soft interval $[a,b]$ within $[e^T L,R]$, of width $w=b-a$. Below, $a$ is a momentum endpoint. A crucial estimate is
$$
 \int_a^b \ell(t,e^t/2-k)\,dk
 \le m\,[b M_1(t)+D(t)],\qquad
 m=\frac{40\beta_+}{12(1/2-b)^2}.
$$
Fix the observation time $t$ and set $q=e^t/2-b$. The relevant leptons have momentum at least $q$. Their count is bounded above by the signed source integral on that fixed half-line because their collision loss is nonnegative. At earlier time $u$ the same source integral counts scalars with $k\le e^u/2-q$. This upper edge increases up to $b$. Each fixed $k$ contributes over a final time interval, possibly empty. Integrating the scalar equation on that interval gives final count minus nonnegative count at entry, plus scalar collision losses. This costs at most the final scalar count below $b$ and all the losses $D(t)$. The former is at most $bM_1(t)$. Converting the lepton density to occupation gives the displayed inequality. The moving edge matters because the source can have either sign.

## 3. Either removal is strong or the soft population grows

Let $F(t)=w^{-1}\int_a^b\log(1+h(t,k))\,dk$. On this common birth band the coefficient of $G_P$ in the scalar occupation equation lies between $\alpha_- t$ and $\alpha_+t$, where
$$
 \alpha_-=\frac{40\beta_- C(1-2T)\,8(1/2-L_1-b)}{b^2},\qquad
 \alpha_+=\frac{80\beta_+ C}{W_0 a^2}.
$$
Since $G_P/(1+h)\ge1-\ell/P$, bound the unit term with $\alpha_-$ and the subtracted term with $\alpha_+$. This yields
$$
 F'\ge \alpha_- t-\frac{Z'}a-\frac{\alpha_+ m t}{wP}[bM_1+D].
$$
Use $\int_0^t uM_1(u)du\le T Z(t)/K_-$. Also,
$$
 \int_0^t u D(u)\,du
 =\int_0^t\frac{t^2-r^2}{2}M_1(r) Z'(r)\,dr
 \le 0.193\,v T^3 Z(t),
$$
since $\max_{0\le x\le1} x(1-x^2)/2=1/(3\sqrt3)$. For $P\ge P_0$ put
$$
 \gamma=\frac1a+\frac{\alpha_+ m}{wP_0}
 \left(\frac{Tb}{K_-}+0.193\,vT^3\right),\qquad
 \eta=\frac{K_-aw}{10\beta_+}.
$$
Then $F\ge\alpha_- t^2/2-\gamma Z$. Jensen's inequality on the scalar contribution to $M_1$ gives
$$
 Z'\ge\eta\,[\exp(\alpha_- t^2/2-\gamma Z)-1].
$$
For $Y=e^{\gamma Z}$ this is the linear inequality $Y'\ge\gamma\eta(e^{\alpha_-t^2/2}-Y)$. With $z=\gamma\eta T<1$ we have
$$
 Y(T)\ge1+z(1-z)\sum_{j=1}^{80}
 \frac{(\alpha_-T^2/2)^j}{(2j+1)j!}.
$$
Here $1-z$ bounds the integrating factor from below in the solution for $Y-1$. The sum uses positive terms of the exponential. In the following rows the right side exceeds $e^{\gamma X}$, giving $Z(T)>X$.

| $P_0$ | $a$ | $w$ | $X$ |
|---:|---:|---:|---:|
| 0.01 | 0.00005011 | 0.0000033 | 0.00073 |
| 1 | 0.00005011 | 0.0000010 | 0.00090 |

## 4. From optical depth to processed number and energy

The rise cannot all happen at the start. Set $s=0.00055$ and $x=Es^2/L_0^2$. Insert $h\le\exp(Et^2/k^2)-1$ into the first inverse-moment inequality of §2. Drop removal, integrate the series over $k\ge L_0$ and integrate twice in time. This gives
$$
 Z(s)\le K_+ s^3\left[\frac A6+
 \frac{4C}{W_0^2}\sum_{j=1}^\infty
 \frac{x^j}{2j(2j+2)(2j+3)j!}\right]<0.000065=Z_s .
$$
Cauchy–Schwarz on $[s,T]$ now gives $D(T)>(X-Z_s)^2/[K_+(T-s)]$.

For energy, keep only the unprocessed particles with comoving momenta in $[\delta,1/2-\delta]$, $\delta=0.01$. These modes lie in the birth band throughout. In each such pair the lepton momentum is at least $\delta$ and at most $e^T/2-\delta$. At all earlier births of that lepton mode its scalar partner has momentum at least $d=\delta-T/[2(1-T)]>0$. Dropping losses, the lepton occupation there obeys
$$
 \ell\le\frac{40\beta_+}{12}\frac{4CT^2}{W_0\delta^2}
 \exp(ET^2/d^2)<0.001 .
$$
Therefore $G_P\ge1-0.001$ for these modes. The two marginal weights at the same momentum sum to $2/W\ge4$, even though they describe separate pairs. Integrating the lower source bound with survival at least $e^{-Z(t)/\delta}$ yields
$$
 N(t)\ge 0.95\,(4C)t^2 e^{-Z(t)/\delta}
$$
using $(1-4\delta)(1-2T)(1-0.001)>0.95$. Hence, integrating $B'=N Z'$ from $s$ until $Z=X$ and using $e^{-z/\delta}\ge1-z/\delta$,
$$
 B(T)>0.95\,(4C)s^2(X-Z_s)\left(1-\frac{X+Z_s}{2\delta}\right).
$$

For the classical benchmark replace $G_P$ by one everywhere. Then $M_1'\le At$, $N\le4Ct^2$ and
$$
 Z_{\rm cl}(T)\le K_+ A T^3/6,\quad
 D_{\rm cl}(T)\le K_+ A^2 T^5/20,\quad
 B_{\rm cl}(T)\le 4 C K_+ A T^5/10.
$$

| At $T=0.001$ | Lower bound, $P\ge0.01$ | Lower bound, $P=1$ | Classical upper bound |
|---|---:|---:|---:|
| $Z$ | 0.00073 | 0.00090 | 0.00012155 |
| $D$ | $1.317\times10^{-10}$ | $2.076\times10^{-10}$ | $3.565\times10^{-12}$ |
| $B$ | $4.868\times10^{-13}$ | $6.058\times10^{-13}$ | $1.935\times10^{-13}$ |

Run **python3 -I -B optical.py**. All comparisons use rational arithmetic. Exponential upper bounds use 80 terms beyond the constant and the geometric tail from the next term. For the early series we bound the factor $2j(2j+2)(2j+3)$ after term 48 from below by its value at $j=49$. Display decimals are rounded outwards in the tables.

The model tests feedback in emission while keeping the scattering law classical. Stimulated growth in soft modes can make that scattering prescription especially questionable. The calculation omits finite formation times, angular and internal-state correlations beyond the prescribed pair kinematics, scattering with processed particles, changes in the expansion and depletion of the parent. It establishes a mechanism in these equations without determining its size in a microscopic plasma.
