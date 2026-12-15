# Does separating the two positive power terms change the delay bound?

Use [delay.md](https://github.com/maldonado-research/HDblast/blob/967af76c8cead537bdeb6c9f7b4278a7bf53b623/research/HDBLAST_OVERLAP_20261215/delay.md) throughout, with $J_+$ and $J_-$ denoting respectively the integrals of $\mathrm{tr}(\mathcal W F)$ and $\mathrm{tr}(h A)$ including their common positive prefactor from first.md. Both terms are nonnegative by warm.md. These integrated terms need not equal physically counted forward and inverse reactions. In particular $\mathcal W$ includes a coherent contribution. Their difference is $P=V'$.

Choose any prescribed piecewise continuous $0\le r(n)\le1$. Put $D=r\min(J_+,J_-)$ and write
$$
 U'=P_+ +D-\lambda U,\qquad B'=\lambda U-(-P)_+-D.
$$
The zero choice recovers the public prescription. At one the source of $U$ is $J_+$ and the drain of $B$ is $J_-$. The same integral update for $U$ uses $P_++D$ and is Lipschitz on the same trial sets. At the boundary $B=0$ the sink vanishes. The positivity, conservation and existence arguments persist.

## Early inverse power is at most linear in the active energy

For $0<n\le0.01$, use $c=aT=t_c B^{1/4}$, $x=\kappa y/(2c)$, $z=a m_-/c$, $m_-\ge0.0095$, at $B>0$. The inequality $\sqrt{x^2+z^2}\ge(\sqrt3 x+z)/2$ follows from the scalar product with a unit vector. In the upper integral of initial_bound.md, replacing $e^{-x}$ with $e^{-(\sqrt3 x+z)/2}$ changes the bound $2.6 B^{3/4}$ by a factor $(2/\sqrt3)^3 e^{-z/2}$, by integration on $0<x<\infty$. Since $e^{-z/2}\le2/(ez)$,
$$
 0\le (-P)_++D\le J_- \le
 0.00138\cdot2.6\cdot1.54\frac{2\cdot0.541}{2.7\cdot0.0095}B
 \le 0.24 B .
$$
Continuity includes zero. With $U\ge0$ and $\lambda\ge l$ this gives $B'\ge l V-(l+0.24)B$. The early bounds for total $V$ are unchanged. Convolution with the exponential and its tangent lower bound give
$$
 B(n)>0.0002\,l[1-(l+0.24)n/4]n^3 .
$$
At $l=31$ this exceeds $5.71578\times10^{-9}$ at $n=0.01$ and $c>0.004695$. For constant $\lambda=31$ the previous upper $B/V<0.124$ still holds because $B'\le31V$. The alternative with activation only from 0.008 through 0.01 at rate at least 200 gives $B(0.01)>0.0006(0.008)^2(0.4)/(1.40048)>10^{-8}$ by integrating with constant coefficient $200.24$ and using $1-e^{-x}\ge x/(1+x)$. After 0.01 use $-B'\le J_-$ in the temperature-barrier calculation. The resulting levels and the cooling barrier are checked in [routing.py](routing.py). The original expansion inequalities use the same input levels. See [the first-collision calculation](collisions.md) for the numerical constants and [the two-reservoir test](entropy.md) for the thermodynamic limitation.

This comparison concerns the assignment of two nonnegative terms in a prescribed energy equation. At equilibrium, splitting the terms can sustain internal circulation even when net power vanishes. The separate terms include a coherent contribution. Establishing physical event rates would require a microscopic realization.

## A limitation on a particle interpretation

A positive collision power and a positive loss rate need not describe a common collection of sharply on-shell decays. For fixed momentum take two coupled levels $h_1<h_2$. Suppose for every Pauli-allowed occupation $F$ one can emit at most $\operatorname{tr}(RF)$ pairs per unit time, each with physical energy at most $h_2$ in field mass units. To carry $\operatorname{tr}(\mathcal W F)$ this would require
$$
 h_2 R-\mathcal W\succeq0.
$$
The condition follows by testing all rank-one projectors. In the [thermal construction](https://github.com/maldonado-research/HDblast/blob/967af76c8cead537bdeb6c9f7b4278a7bf53b623/research/HDBLAST_OVERLAP_20261215/warm.md) the diagonal entry at level 2 is zero, while the off-diagonal entry is $(h_2-h_1)R_{12}d_1/(d_1+d_2)$ with $d_i=\sqrt{f_i(1-f_i)}$. It is nonzero for a nonzero coupling at positive temperature. At zero temperature the ratio tends to one. The determinant is negative.

For example, take $h=(1,2)$ in the cold limit, unit diagonal rates and $R_{12}=2\sqrt{2}/3$. For a normalized state proportional to $(-1/2,1)$ the expectation of the proposed positive matrix is $(1/4-2\sqrt{2}/3)/(5/4)<0$. The condition fails even if fewer pairs are allowed. This test concerns the particular assignment of the **positive power term** at a fixed momentum for every possible state. It does not show that the offending state occurs on the expanding solution. An energy-resolved derivation could require additional terms, nonlocal evolution or a different assignment. The [moving-band experiment](spectrum.md) instead specifies its source kinematically and independently.
