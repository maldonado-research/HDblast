# How much energy can survive until radiation takes over?

[Can a pulse start a radiation era?](README.md) · [Reproduce the checks](ceiling.py) · [Junction conventions and thin pulses](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_SHELL_TIMING_20261218/timing.md)

**For the reference tension $B=9/8$, even an arbitrarily long period of vacuum-like storage cannot buy one doubling during radiation dominance.** With nonnegative bulk normal pressure the radius can grow by at most a factor 1.17132 during the interval defined below. For radial beams following a long storage period the factor falls to 1.04803. At $B=1$ the obstacle from the constant term disappears. Spatial curvature still sets a minimum amount of expansion before release.

## What counts as an interval

Here $D$ denotes logarithmic growth during radiation. The scalar example in the [model](model.md) uses that letter for the potential depth. Use the closed, expanding, two-interior junction in units of the AdS length. Write $R$ for the radius, $N=\log(R/2)$, $k=R^{-2}$, $H=\dot R/R>0$, $u=m/R^4$, $\sigma=B+\rho$ and $\Lambda=B^2-1$. Dots refer to wall proper time and primes to $N$. The density $\rho$ and pressure $p$ exclude the constant tension $B\ge1$. A positive one-face current $J$ delivers energy to the wall. The normal pressure $P$ enters both the acceleration and the change of the bulk mass $m$ on that face. Assume $m,\rho\ge0$ and start at $(R,m,\rho)=(2,8,0)$.

$$
\begin{aligned}
 H^2 &= \Lambda-k+E, & E &= u+\mathcal{V}(\rho), & \mathcal{V}(y)&=2By+y^2,\\
 \dot\rho &= 2J-3H(\rho+p), & \dot m &=-4R^4(\sigma J+HP), &
 \dot H&=k-2u-3\sigma(\rho+p)-2P .
\end{aligned}
$$

Take any preparation history with $p\ge-\rho$ up to $N_s$. For the next $D$ logarithmic units of growth require $p\ge\rho/3$ and $E\ge\Lambda$. The latter gives the entire bulk and quadratic contribution credit toward dominance. It is a weak necessary test when ordinary radiation must outweigh the positive constant. It says nothing about entropy, particle distributions or temperature. Pressure near $\rho/3$ is treated below.

With $P\ge0$ and either sign of $J$, cancellation gives

$$
 E'=-4u-6\sigma(\rho+p)-4P\le0,\qquad
 E'+4E=-4\rho^2-6\sigma(p-\rho/3)-4P .
$$

Thus $E(N_s+D)\le E(N_s)e^{-4D}\le e^{-4D}/2$. For $B=9/8$ this requires $D\le\log(32/17)/4=0.1581306396\ldots$ regardless of the preparation time. Negative pressure can preserve density during preparation even as the volume increases. It cannot increase $E$ under these hypotheses.

## A sharp envelope for radial flux

Strengthen the one-face condition to $P\ge |J|$. Define

$$
 C=1+k,\qquad x=\sigma+H,\qquad
 q=\rho+\frac{u}{2x}=\frac{x+C/x}{2}-B,\qquad
 h=H-\frac{u}{2x}=\frac{x-C/x}{2}.
$$

The initial values are $H_0=\sqrt{B^2-3/4}$ and $q_0=1/[4(B+H_0)]$. For any preparation duration $T$,

$$
 \boxed{\rho(T)\le q_0,\qquad
 E(T)\le\max\left\{\tfrac12 e^{-4T},\ \mathcal{V}(q_0)\right\}.}
 \tag{1}
$$

The first energy term is achieved by leaving the mass in the bulk. The second is approached by spending it immediately in a purely incoming pulse and holding the wall at $p=-\rho$. Pressure work costs energy during transfer, so immediate conversion wins only after $N_c=\log[1/(2\mathcal{V}(q_0))]/4$.

For the subsequent radiation interval, assume $H\ge\rho$ **during that interval only**. This follows for $B=9/8$ from $H^2-\rho^2=B^2-C+2B\rho+u$. It also follows for all $B\ge1$ when $|\Omega_K|=k/H^2\le1$, since $2H^2\ge E$ and $\rho\le q_0\le1/6$. Put $d=e^{-4D}$. Then

$$
 \boxed{E(N_s+D)\le \max\left\{\tfrac12 e^{-4N_s}d,\ \mathcal{V}(dq_0)\right\}.}
 \tag{2}
$$

The storage term wins for every $D$ if $N_s\ge N_L=\log[1/(4Bq_0)]/4$. These bounds are sharp in the class of junction histories whenever the corresponding limiting history satisfies the expansion and interval hypotheses. The bulk-only history satisfies the pressure test with zero wall matter. That history produces no radiation bath.

| $B$ | $q_0$ | $\mathcal{V}(q_0)$ | $N_c$ | $N_L$ |
|---|---:|---:|---:|---:|
| $1$ | $1/6$ | $13/36$ | 0.081356 | 0.101366 |
| $9/8$ | 0.135643 | 0.323596 | 0.108778 | 0.123412 |

### Proof

The wall equations give $\dot x=k-2u-3x(\rho+p)-2(P-J)$, so

$$
 Hxq'=-(H-h)k-h\,[2u+3x(\rho+p)+2(P-J)].
$$

When $h\ge0$, $q'\le0$. In the remaining region $B\le x<\sqrt C$, the function $(x+C/x)/2-B$ decreases with $x$ at fixed $C$. There $q\le(C-B^2)/(2B)\le1/(8B)<q_0$. By continuity, $\rho\le q\le q_0$ throughout, even on histories where $q$ can locally rise.

For any fixed $0<d\le1$, set $z=e^{-4(N_s-N)}$ on the preparation interval and define $W=\mathcal{V}(d\rho)+dzu$ and $s_d=B+d\rho$. Differentiation gives

$$
 W'/d=4(s_d-z\sigma)J/H-4zP-6s_d(\rho+p).
$$

Wherever $W>\mathcal{V}(dq_0)$, we have $u>0$ and $W>\mathcal{V}(dq)$. Factoring $\mathcal{V}(dq)-\mathcal{V}(d\rho)$ and using $u=2x(q-\rho)$ gives $zx>B+d(q+\rho)/2\ge s_d$. Also

$$
 2B\rho+u\ge 2B\rho+zu>2Bq_0+d(q_0^2-\rho^2)\ge 2Bq_0>1/4 .
$$

This implies $H^2-\rho^2>0$ there. Consequently $z(\sigma-H)\le s_d\le z(\sigma+H)$, including the case $\sigma-H<0$. The pressure term covers either sign of the current, giving $W'\le0$ wherever $W>\mathcal{V}(dq_0)$. Hence $W(N_s)\le\max\{W(0),\mathcal{V}(dq_0)\}$. Taking $d=1$ and $N_s=T$ proves (1).

On the radiation interval use $z=1$ and let $d(N)=e^{-4(N_s+D-N)}$ grow from $d$ to 1. Now

$$
 W'/d(N)=4(s_{d(N)}-\sigma)J/H-4P-6s_{d(N)}(p-\rho/3)\le0
$$

because $|s_{d(N)}-\sigma|\le\rho\le H$. At the end $W=E$, proving (2).

### Attaining the storage limit

For an arbitrarily short incoming pulse with $P=J\ge0$ and $p=-\rho$, $\dot x=k-2u$ stays bounded. At fixed initial radius in the limit, $x$ stays constant, $\Delta H=-\Delta\rho$ and $\Delta m=-2R^4x\Delta\rho$. Spending all the mass gives $\rho=q_0$ and $H=H_0-q_0>0$. A regular approximation prescribes a nonincreasing mass profile over a short interval in $N$, sets $P=J=-Hm'/(4R^4x)$ and evolves $\rho'=-m'/(2R^4x)$. The lower bound on $H$ in the limiting pulse gives a positive margin for sufficiently narrow profiles. With $m=0$ and $J=P=0$, keep $p=-\rho$ until $N_s$, then set $p=\rho/3$ at fixed density. The latter stage has $\rho=q_0e^{-4(N-N_s)}$. This ideal switch is a benchmark for models of storage and release. The junction equations alone supply no such mechanism.

For (1) the free solution reaches the crossover since $u\ge \mathcal{V}(q_0)>1/4\ge k$ up to $N_c$. The storage history expands indefinitely for the same reason. For (2) continued expansion through the radiation interval must be checked separately.

## Tension and curvature

At $B=9/8$, using (1) at $N_s\ge N_c$ and then $E'\le-4E$ gives $D\le0.04935283\ldots$. For $N_s\ge N_L$, (2) requires

$$
 D\le\tfrac14\log\frac{q_0}{\sqrt{B^2+\Lambda}-B}
  =0.0469090490\ldots\quad (B=9/8).
$$

For $B>1$, the following are necessary upper limits on the dimensionless excess $B-1$ for the stated interval. Values are rounded. Solve $B^2-1$ equal to the energy ceiling in each row, with $q_0$ evaluated at that same $B$. Both $q_0$ and $Bq_0=1/[4(1+\sqrt{1-3/(4B^2)})]$ decrease with $B$, so the positive threshold is unique.

| Hypotheses | Energy ceiling | One doubling $D=\log 2$ | $D=10$ |
|---|---|---:|---:|
| $P\ge0$, any preparation | $d/2$ | 0.01550480 | $1.062089\times10^{-18}$ |
| Radial, $N_s\ge N_c$ | $d\mathcal{V}(q_0)$ | 0.01107604 | $7.670640\times10^{-19}$ |
| Radial, $N_s\ge N_L$, $H\ge\rho$ in interval | $\mathcal{V}(dq_0)$ | 0.01031241 | $7.080590\times10^{-19}$ |

At $B=1$ the comparison $E\ge\Lambda$ is automatic. For radial flux and $D>0$, requiring $|\Omega_K|\le\delta\le1$ throughout implies $E\ge(1+\delta^{-1})k$. At the endpoint the free bulk term in (2) fails this condition because $R^2u_{\rm free}=2e^{-2(N_s+D)}<2$. The storage term therefore requires

$$
 \boxed{N_s\ge D+\frac12\log\frac{1+\delta^{-1}}{4(1/3+e^{-4D}/36)}.}
$$

This minimum is an infimum for ideal storage and instantaneous release. In the limiting radiation solution $R^2E$ decreases, so passing the endpoint test suffices for the whole interval. For $\delta=0.01$ the minimum preparation is 2.854269 logarithmic units for one doubling and 12.163719 for ten logarithmic units. An initially pure radiation wall at the maximum density includes a substantial quadratic correction. Requiring dominance by the linear radiation term alone can demand more.

## Residual matter and flux assumptions

If radiation of density $r$ accounts for at least $1-\epsilon$ of $\rho$ throughout the interval and the remainder obeys its own null energy condition, then $p\ge(n/3-1)\rho$ with $n=4(1-\epsilon)$. The energy bounds remain valid using $d=e^{-nD}$ with $0\le\epsilon<1$. In the general comparison $E'+nE\le-(4-n)u-n\rho^2-4P$. In the second part of the proof of (2), replace $\rho/3$ by $(n/3-1)\rho$ and add $-(4-n)u$ to the right side. The preparation factor $z$ retains exponent 4. A stronger requirement $2Br\ge0.99(E+\Lambda)$ would already force $E\ge99\Lambda$, impossible even initially at $B=9/8$. A measured fraction at one instant cannot certify a sustained interval.

### A test for 99% of the expansion budget

Suppose $2Br\ge b(E+\Lambda)$ throughout, with $b=0.99$ and $B>1$. This gives a further bound even with only $P\ge0$. Write $y=\sqrt{B^2+E}-B\ge\rho$. The identity $u=(y-\rho)(2B+y+\rho)$ gives $u\ge 2(y-\rho)r$. Since $\rho+p\ge4r/3$,

$$
 2(B+y)y'=E'\le-4u-8\sigma r\le-8(B+y)r,\qquad
 y'\le-\frac{2b}{B}[(B+y)^2-1].
$$

Also $2By\ge b[(B+y)^2-1]$. Hence for $a=(1-b)/b$ the density variable must lie between $y_\pm=Ba\pm\sqrt{B^2a^2-\Lambda}$. Real roots require $B-1\lesssim5.102\times10^{-5}$ even at a single instant. Integration with $s_\pm=B+y_\pm$ gives

$$
 D\le\frac{B}{4b}\log\frac{(s_+-1)(s_-+1)}{(s_++1)(s_--1)}.
$$

The upper limit decreases with $B$. In the integral with variable $z=y/B$ the domain shrinks and the integrand $1/[2b((1+z)^2-B^{-2})]$ decreases. Thus one doubling requires $B-1\lesssim1.13982\times10^{-5}$ and ten logarithmic units require $B-1\lesssim1.26756\times10^{-21}$. These are necessary conditions for the specified share of the full budget, including the constant.

### Flux limits

Opposed radial light beams satisfy $P\ge |J|$. Oblique or massive particles can have $P\ge0$ with $P<|J|$. Radial electric stress can have negative normal pressure. A charged source would require its field stress, charge transport and wall balance to be included consistently. The gravitational mass loss here includes pressure work and does not measure deposited heat or a conserved particle charge. Any additional source that changes the junction equations requires a fresh budget.

Run `python3 -IB ceiling.py` in this directory. The program checks derivative identities and sign implications with rational examples, integrates shrinking incoming profiles, and solves the tension inequalities at high precision. The examples include $h<0$ with $q'>0$.
