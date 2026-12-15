# A gap can turn the signal off

[Overview](README.md) · [Scattering proof](large.md) · [Counting method](channels.md) · [Rational checks](switch.py)

The moving source can carry the surplus of one conversion into the next region. Whether that suffices to excite an outgoing chain depends on the lowest energy of the system left behind. Here we vary two inputs to the independent-chain model, one at a time.

**First test.** Keep the conversion surplus $1/8$ and the uniform energy density from $4.999$ to $5.001$. Set the strength of each donor flip to $0.9391$ instead of 1. Both exits have strictly positive packet probability for gaps $0\le d\le 0.005$. For $d\ge1$ they both have exactly zero probability.

**Second test.** Keep full strength and reduce the surplus to any value from $0.08582$ to $0.08586$. Use any normalized incident packet supported between $4.99995$ and $5.00005$. The same two statements hold. Here every energy in that narrower window is on the same side of the lowest opening within each stated gap range.

These intervals were selected after examining model thresholds to exhibit a change. They are examples, without any calibration to a physical scale. Both strengths and surpluses are measured in units of the chain hopping, and gaps use the spatial unit of the model. In the first test the positive result holds for the specified packet and need not hold at each of its energies. The tests leave the intermediate gaps unspecified. Closure concerns the outgoing chains. The free particle can still change the donor occupations.

## The threshold for an incident packet

Write $\delta$ for the surplus, $\lambda$ for the nonnegative strength multiplying both $\chi_i X_i R_i$ terms in the [Hamiltonian](large.md), and restrict to $0\le\lambda\le1$. For emission on chain A define

$$
K_B(\lambda,\delta)=T-\delta N+h_B-\lambda\chi_A X_A+
  \lambda\chi_B X_B R_B,\qquad
\beta_d(\lambda,\delta)=\inf\sigma(K_B).
$$

Exchange of the regions by reflection and relabeling yields the same bottom for emission on B. Let $E_+$ be the essential upper edge of the support of the incident energy density. In the energy and surplus ranges of this note **each** guided probability is positive precisely when

$$
E_+ > 49/8+\beta_d(\lambda,\delta). \tag{1}
$$

If this fails, no level couples to an open band except possibly at an endpoint of zero spectral weight. If it holds, the lowest level is isolated and below $-1.10$ and the band top is out of reach. There is positive packet weight strictly above the opening. The [nonvanishing argument](large.md) applies to this portion. In detail, replace each flip by $\lambda$ times the flip and the bit offset by $\delta$. A nontrivial opening requires $\lambda>0$. The sign change gives nonpositive off-diagonals with connected couplings since $\delta>0$. The site-block difference remains at least $8-2\lambda\ge6$. The one-bit operator used to project the ground state has lower bound $-\delta/2-\sqrt{\lambda^2+\delta^2/4}>-1.065$, strictly above the open level. The leading negative-energy overlap acquires a factor $\lambda$ and stays nonzero. All earlier spectral gap estimates using $-\delta N\ge-1/4$ and interaction norm at most one still hold. Zeros of the regular monochromatic amplitude need not be excluded individually. An isolated energy carries no weight for a normalized square-integrable packet.

## Why a series at zero strength misses the effect

The bottom is even in $\lambda$ by reversing the signs of both converted states with $(-1)^N$. It is concave as the infimum of affine expectations and 1-Lipschitz since the perturbation has norm one. Consequently it decreases weakly for positive strength and strictly once below $\beta_d(0,\delta)=-2\delta$. The latter follows by comparing secant slopes with the slope from zero. At a threshold below $-1.10$ the crossing, if present, is unique.

On each active slab the local interaction and occupation matrix has lowest energy $-C$, where

$$
C=\tfrac32\delta+\sqrt{\lambda^2+\delta^2/4}.
$$

The spectator bit can be converted and the active bit has a two by two matrix with off-diagonal entry $\pm\lambda$. Outside the slabs the floor is $-2\delta\ge-C$. The kinetic and chain energies are nonnegative. Conversely, a first Dirichlet sine on A times the minimizing bit state and the B ground state gives

$$
-C\le\beta_d\le-C+\epsilon,\qquad
\epsilon=\frac{\pi^2}{20(9.7)^2}.
$$

For $\delta=1/8$ and any packet supported between $4.98$ and $5.02$, put $b=49/8-E_+-3\delta/2$. These bounds place the unique critical strength between

$$
\sqrt{b^2-\delta^2/4}\quad\text{and}\quad
\sqrt{(b+\epsilon)^2-\delta^2/4}.
$$

The interval lies inside $(0,1)$ for every such packet and every finite gap. In particular the guided probabilities vanish for all strengths up to $0.9153$ and are positive above $0.9608$. For the reference flat packet a tighter common enclosure is $(0.9344,0.9397)$. All derivatives at zero strength are zero. Thus a power series for this probability about zero cannot yield its positive value at unit strength. A nonzero virtual transition matrix element at weak coupling does not change that conclusion.

## Exact comparisons for the two tests

[Run the integer checks](switch.py) with `python3 -I -B switch.py`. They use the [upper and lower quadratic forms](channels.md) for $20(K_B-\beta_*)$. All gap potentials below are positive matrices. Reducing $\delta$ or $\lambda$ within the tested ranges respects the absolute row sum and omitted-chain bounds in that construction.

At $E_+=5.001$ and $\delta=1/8$, bisection suggested the following endpoints. Seven retained sites suffice for the certificate at $\beta_*=5.001-49/8$. At the lower strength endpoint a lower form has no nonpositive directions. At the upper endpoint an upper form has a strictly negative direction.

| Gap | Lower bound on critical strength | Upper bound |
|---:|---:|---:|
| 0 | 0.93900892 | 0.93900894 |
| 1 | 0.93920064 | 0.93920066 |

The following two comparisons cover intervals of gaps. They use six retained sites.

* **Short gaps.** Set equal inner traces on A and B. Insert a constant field on the entire free gap, paying at most $0.005$ times its scaled potential at that trace. This is an upper trial form for every smaller gap, including contact. Both slab eliminations have zero negative pivots and the remaining sum has one negative direction. At $(\lambda,\delta)=(0.9391,1/8)$ take $\beta_*=5.001-49/8$. At $(1,0.08582)$ take $\beta_*=4.999949-49/8$. In each case $\beta_d<\beta_*$.
* **Long gaps.** Keep half a unit of free interval beside each slab, cutting at its far end with a free trace. Discard the middle interval, whose form is positive. These Neumann cuts enlarge the form domain and give a lower comparison for all $d\ge1$. Both disconnected problems have no nonpositive direction. At $(0.9391,1/8)$ take $\beta_*=5.001-49/8$. At $(1,0.08586)$ take $\beta_*=5.000051-49/8$. In each case $\beta_d\ge\beta_*$.

Finally $K_B$ decreases in form order as $\delta$ increases because $N\ge0$. For the second test the worst short-gap case is the smallest surplus, and the worst long-gap case is the largest. Equation (1) completes both arguments. The margins in the second test are at least $10^{-6}$ in energy. No threshold comparison gives a useful lower bound on the size of a positive signal.
