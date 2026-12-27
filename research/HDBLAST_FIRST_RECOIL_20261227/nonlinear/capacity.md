# Sharp counts for the thermal energy budget

[Supply test](supply.md) · [Rational checks](capacity.py) · [Controlled scalar](README.md)

**Even with the maximum permitted temperature throughout the ramp, at least 244 distinct angular indices are needed to cover the energy. The highest active index must be at least 176806.** These two minima apply to different optimizations. A broad consecutive band minimizes the highest index. A narrow band near the strongest individual channels minimizes the count. Neither construction controls recoil or supplies a phase-coherent wave.

Use the [thermal ceiling](../tail.md) at a fixed model temperature. Include all $n^2$ copies for each $n\ge2$. Treat the full incident power as usable with zero losses. The columns below minimize the maximum index $N$ or, separately, the number of distinct indices anywhere in the spectrum. The count treats all copies within one index as one group.

| Temperature | Power requirement | Minimum $N$ | Minimum count | One sufficient block for count |
|---:|---|---:|---:|---|
| 1410000 | Ramp average | 176806 | 244 | 6707578 to 6707821 |
| 1410000 | Peak | 224476 | 495 | 6707453 to 6707947 |
| 680000 | Ramp average | 295156 | 4509 | 3232665 to 3237173 |
| 680000 | Peak | 377560 | 9148 | 3230345 to 3239492 |

The first temperature gives an optimistic upper supply for the whole ramp. The second is a cooler comparison. These are fixed-temperature capacity tests. An evolving source may have less power. The peak test applies if the power must be supplied immediately without storage. For the ramp-average test allow ideal storage from time zero. Since $J$ increases, every earlier prefix has smaller average power. Therefore a constant supply covering the final average can cover every prefix in this abstract energy ledger. One can apportion $J$ proportionally among the selected inputs and store their individual surpluses. No bound on the pressure or size of that storage has been imposed here.

## Arithmetic proof

The [ramp](../force.md) gives average power $10(\Sigma_i-\Sigma(0.1))\simeq0.09651010045$ and peak $J_0(0.1)\simeq0.19581727974$. Use
$$
 D=e\Theta,\quad k=\frac{3C}{24\zeta(5)D},\quad
 g(x)=\frac{x}{\exp x-1},\quad F(y)=\int_y^\infty g(x)\,dx,\quad
 y_n=\frac{\sqrt{n^2-1}}{D},\qquad {\cal P}_n=k(n/D)^2 F(y_n).
$$
This $g$ is the thermal function. The checker uses interval bounds on the surface parameters, a positive Taylor sum with a geometric remainder for the exponential and the integral test after 400 terms for $\zeta(5)$.

**Minimize the maximum.** With no negative contributions the best prefix takes every $n$ from 2 to $N$. Evaluate $F(n/D)$ using
$$
 F(x)=\frac{\pi^2}{6}-x+\frac{x^2}{4}-\frac{x^3}{36}+\frac{x^5}{3600}
 -\frac{x^7}{211680}+\frac{x^9}{10886400}+\cdots .
$$
Stopping at order seven bounds from below, at order nine from above. Indeed the partial fractions of the hyperbolic cotangent give $g(x)=1-x/2+2\sum_{j\ge1} x^2/(x^2+4\pi^2 j^2)$. Expand each denominator by the finite geometric identity and integrate, with the sign of the remainder fixed. Since $0\le g\le1$, the correction from replacing $n/D$ by $y_n$ is between zero and $1/(Dn)$. All terms can now be summed by the integer recurrence from telescoping $(n+1)^j-n^j$. The upper bound for $N-1$ falls below the target and the lower bound for $N$ exceeds it in each row. In the first case the two bounds are about 0.09650854329 and 0.09651016343. A numerical check by direct summation uses $F(y)=\operatorname{Li}_2(\exp(-y))-y\log(1-\exp(-y))$.

**Minimize the count.** Consider the continuous envelope $k(y^2+D^{-2})F(y)$. For $y\ge1/D$ its logarithmic derivative
$$
 \frac{2y}{y^2+D^{-2}}-\frac{g(y)}{F(y)}
$$
decreases strictly. Indeed $(\log g)''=-1/y^2+1/[4\sinh^2(y/2)]<0$, so $F(y)/g(y)=\int_0^\infty g(y+t)/g(y)\,dt$ decreases. The maximum is between 2.64290798 and 2.64290801 at either temperature. The small interval below $1/D$ has an even smaller upper bound $2k F(0)/D^2$.

To check the derivative signs and bound the maximum use
$$
 F(y)=\sum_{j\ge1}\exp(-jy)(jy+1)/j^2 .
$$
After 22 terms use a geometric tail with coefficient $y+1$. Bound $y^2$ at the right endpoint of the bracket and $F$ at the left. For the hotter case the uniform power ceiling is below 0.00039574 per index. One fewer index than listed cannot cover the target even if all were at this ceiling. Conversely the smallest power on each proposed block occurs at an endpoint by unimodality. Use the smaller endpoint lower bound for every term, evaluating $F$ at $n/D$ for safety. The sum exceeds the target for each stated block. Run **python3 -IB capacity.py** for the rational comparisons.

These sharpen the [simpler lower bounds](supply.md). In particular a cutoff at 1300000 excludes the blocks in the last column. The table gives no assurance that a passive source can combine or even populate the selected channels with the necessary stress history.
