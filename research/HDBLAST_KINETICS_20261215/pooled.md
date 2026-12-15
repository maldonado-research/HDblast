# How much energy can binary collisions process from an empty start?

[Delayed transfer](https://github.com/maldonado-research/HDblast/blob/967af76c8cead537bdeb6c9f7b4278a7bf53b623/research/HDBLAST_OVERLAP_20261215/delay.md) · [Early energy bounds](https://github.com/maldonado-research/HDblast/blob/967af76c8cead537bdeb6c9f7b4278a7bf53b623/research/HDBLAST_OVERLAP_20261215/initial_bound.md) · [Rational checks](pooled.py)

**Two sources with identical injected number and energy can land on opposite sides of the same temperature test.** In this comparison every collision removes two inactive particles and gives all their energy to the processed part of the radiation. At a chosen cross-section coefficient $\xi=16\pi$, the difference comes from how the two particles share the energy at injection.

| Comoving momenta per injection pair | Processed energy at $n=0.01$ | $aT$ at that time |
|---|---:|---:|
| 0.25 and 0.25 | below $4.96\times10^{-9}$ | below 0.00467 |
| 0.035 and 0.465 | above $5.77\times10^{-9}$ | above 0.00467 |

Here $aT$ just expresses energy in the units of a hypothetical bath. The [particle test](count.md) is a separate requirement. The level $0.00467$ is a **sufficient input** to the [subsequent cooling comparison](https://github.com/maldonado-research/HDblast/blob/967af76c8cead537bdeb6c9f7b4278a7bf53b623/research/HDBLAST_OVERLAP_20261215/delay.md). Falling short leaves that test inconclusive. The two sources prescribe the same number per unit of net energy. The comparisons hold for any common power and expansion histories in the stated bounds, or separately for two histories that differ through feedback.

## 1. Count every unordered collision once

Use $n=\log a$, $H_{\rm Hub}=gmq$, $g=5.1\times10^{-7}$, $m$ the field mass, $\rho_0=3M_{\rm Pl}^2(gm)^2$, and $\rho_0/m^4=160\beta/(8\pi^2)$ with $1.477<\beta<1.478$. Use natural units. For each massless particle let $k=aE/m>0$. Normalize the inactive comoving number measure as $d\nu=a^3 m\,dn_{\rm phys}/\rho_0$. Write
$$
 N=\int d\nu,\qquad U=\int k\,d\nu,\qquad R=\int k^{-1}d\nu .
$$
Here $N$ counts individual inactive particles. The fixed number of heavy flavours is 160. The comoving energy $U$ is in the same units as the total visible energy $V$.

Assume one classical pool of independently sampled, isotropic particles. Every pair can interact. For physical invariant $s=2E_i E_j(1-\cos\theta)$ and total cross section $\sigma(s)=\xi/s$, the massless flux factor $v_{\rm M}=1-\cos\theta$ gives
$$
 \sigma v_{\rm M}=\frac{\xi}{2E_i E_j},\qquad
 K(n)=\frac{\xi\rho_0}{2m^4gqa}=\frac{160\beta\,\xi}{16\pi^2gqa}.
$$
The collinear set has zero angular measure. Number density times $\sigma v_{\rm M}$ divided by $H_{\rm Hub}$ gives a removal rate $KR/k$ per e-fold. Let $dS$ denote injection per e-fold, $I$ its cumulative particle count, $D$ the cumulative removed particle count, and $C$ the cumulative processed energy. From an empty start,
$$
 \partial_n d\nu=dS-(KR/k)d\nu,\quad N=I-D,\quad
 D'=KR^2,\quad C'=KNR .
$$
Indeed the rate of unordered pairs is $KR^2/2$. Each event removes two particles. Weighting the pair integrand by $k_i+k_j$ gives the stated energy rate. A model allowing only unlike species to collide would need different equations.

As in the [delayed model](https://github.com/maldonado-research/HDblast/blob/967af76c8cead537bdeb6c9f7b4278a7bf53b623/research/HDBLAST_OVERLAP_20261215/delay.md), put $\int k\,dS=P_+$, where $P=V'$ is the prescribed net power. Let $B=V-U$ be processed energy remaining, so $B'=C'-(-P)_+$ and $T=t_c B^{1/4}/a$. Both components redshift as radiation. Through $h=0.01$ use
$$
 P>0.0012n,\quad V<0.00072n^2,\quad 20/a^2\le q\le20/a^{3/2},
 \qquad 0.54<t_c<0.541 .
$$
These bounds apply for $0<n\le h$ in the [early estimate](https://github.com/maldonado-research/HDblast/blob/967af76c8cead537bdeb6c9f7b4278a7bf53b623/research/HDBLAST_OVERLAP_20261215/initial_bound.md) at $\eta=10^{-4}$ and spreads up to 0.1 since $0\le B\le V$. In particular $B=C$ there. The energy corresponding to $aT=0.00467$ lies between $5.552\times10^{-9}$ and $5.594\times10^{-9}$.

## 2. Two sources at the same count per unit energy

For each 0.5 unit of injected energy use one pair. These are idealized injection lines in **comoving** momentum. Both satisfy $I=4V$ through $h$. No fixed distribution of the survivors is assumed. For finitely many positive lines the new count equations are locally Lipschitz with nonnegative sources and losses proportional to each line's own count. Counts stay nonnegative and below cumulative injections. If coupled back to the [thermal system](https://github.com/maldonado-research/HDblast/blob/967af76c8cead537bdeb6c9f7b4278a7bf53b623/research/HDBLAST_OVERLAP_20261215/solution.md), include the counts as scalar histories with $B=V-U$, clipping $B$ in the trial temperature. The cold power keeps $B\ge0$ at the boundary, and bounded finite-horizon power bounds the cumulative injections. The stress identity uses only $V'=P$.

At $\xi=16\pi$ the expansion bounds give $7{,}370{,}000<K<7{,}460{,}000$ through $h$. Denote these endpoints by $K_-,K_+$. The choice tests sensitivity to a large coefficient. It is not a microscopic prediction or a universal unitarity limit.

**Equal sharing.** Every survivor has $k=0.25$, so $R=4N$ and $N\le I\le0.00288 n^2$. Consequently
$$
 C(h)\le 4K_+(0.00288)^2h^5/5<4.96\times10^{-9}.
$$

**Unequal sharing.** Put $r_i=1/k_i$ for the two lines, $k_1=0.035$, $k_2=0.465$. Each count satisfies
$$
 N_i'=2P-Kr_iN_i(r_iN_i+r_jN_j),\qquad j\ne i .
$$
Since $N_j\le2V<0.00144 n^2$, scalar comparison bounds $N_i$ below by the solution from zero of
$$
 z_i'=0.0024 n-K_+r_i z_i(r_i z_i+0.00144 r_j n^2).
$$
A cell $[u,v]$ of length $d$ starts with a lower count $b_i$. Restart the comparison equation at $b_i$. Its solution stays below $p_i=b_i+0.0024vd$. A lower bound on its slope is therefore
$$
 m_i=0.0024u-K_+r_i p_i(r_i p_i+0.00144 r_j v^2).
$$
At the right end keep $b_i^{\rm new}=\max(0,\lfloor b_i+dm_i\rfloor_{10^{-20}})$ where the floor rounds down to the stated tick. The lesser of the two endpoint bounds, $l_i$, holds throughout the cell by the constant slope estimate and nonnegativity. Accumulate $d K_-(l_1+l_2)(r_1l_1+r_2l_2)$. With 4,096 equal cells this gives $C(h)>5.77\times10^{-9}$. Even 1,024 cells suffice to exceed the temperature test. The computation uses rational inequalities throughout.

## 3. An upper bound with no momentum distribution specified

A small soft population can make $R$ arbitrarily large at fixed positive $N,U$. For example, put half the count at $\epsilon$ and half at $2U/N-\epsilon$. Number and energy alone thus give no finite upper bound on instantaneous processing. They do give $UR\ge N^2$. A finite injection budget is more useful for an upper bound **over time**, because a large inverse moment also depletes the count.

Assume a solution with finite moments and absolutely continuous cumulative counts and energies satisfying the stated equations almost everywhere. Suppose $I(n)\le I_*(n/h)^2$ and $K\le K_*$ through $h$. Then
$$
 \boxed{C(h)\le 0.24431\sqrt{K_* h I_*^3}.}
$$
The bound is trivial at zero supply. For $I_*>0$, put $x=n/h$, $d(x)=D(hx)/I_*$. Since $C'=\sqrt K\,N\sqrt{D'}$,
$$
 \frac{C(h)}{\sqrt{K_* h I_*^3}}
 \le \int_0^1(x^2-d)\sqrt{d'}\,dx .
$$
Use $z(x)=\int_x^1\sqrt{d'(s)}\,ds$ and $w=z^{3/2}$. Integration by parts with $d(0)=z(1)=0$ turns the right side into
$$
 \int_0^1 2x w^{2/3}\,dx-\frac49\int_0^1(w')^2\,dx .
$$
For a positive weight $\phi$, define $G(x)=\int_0^x2s\phi(s)\,ds$, $L=\int_0^1G^2$, $M=\int_0^1 2x/\phi^2$, $Q=\int_0^1(w')^2$. Hölder's inequality bounds the positive term by $M^{1/3}(\int 2x\phi w)^{2/3}$. Integrate the latter integral by parts and use Cauchy–Schwarz to bound it by $\sqrt{LQ}$. Maximizing $(LMQ)^{1/3}-4Q/9$ over $Q\ge0$ gives $\sqrt{LM/3}$.

Choosing $\phi=1$ gives $1/\sqrt{15}$. The integrable weight $\phi=(3-x)/[2(1-x)^{1/3}]$ improves this to below 0.24431. With $t=1-x$,
$$
 G=81/40-3t^{2/3}+(3/5)t^{5/3}+(3/8)t^{8/3}.
$$
The script integrates $G^2$ exactly. In $M$ it expands $(1-x/3)^{-2}$ through degree 12 and bounds the tail by $(9/4)\cdot14(x/3)^{13}$. No optimality is assumed.

Taking $I_*=0.00288 h^2$ and $K_*=160(1.478)\xi/[16(3.14)^2g\,20(1-h)]$ gives $C(h)<1.46\times10^{-9}\sqrt{\xi}$ for $\xi>0$. At $\xi\le14$ this falls short of the chosen level for every admissible spectrum. At $16\pi$ the universal ceiling is below $1.04\times10^{-8}$ and allows both examples. An input energy bound alone does not imply this particle supply limit.

Run **python3 -I -B pooled.py**. The comparison assumes uncorrelated incoming directions, complete removal at the first interaction, and immediate equilibration of the processed part. It omits quantum statistics, thresholds, medium effects, returns to the inactive pool and finite formation time. Spectra with divergent inverse moments require separate control. No daughter spectrum, cross section or onset of thermal equilibrium has been derived from the higher-dimensional hypothesis.
