# Could conserved quantities explain the pair signal?

[Study](README.md) · [Calculation](uniform.py) · [Initial weights](../HDBLAST_BLOCKS_20261229/weights.csv) · [Evolution bound](clock.md)

An angular singlet in equilibrium need not look thermal on level two. A test on the whole field can allow that possibility. Consider any ensemble uniform within each joint block of free energy $E$ and particle number $N$ in the orthogonal-group singlet sector with even $N$. Allow arbitrary weights across blocks. The test also covers the corresponding rotation singlets or unrestricted blocks. The quartic can change $E,N$. Allowing arbitrary final weights avoids assuming a law for these changes.

**There remains a separation even under this comparison.** The table gives lower estimates of trace distance for the entire released field at area 0.005, rounded down over twelve launches and three durations of the polynomial switch. The pump stays unobserved.

| Levels | Start immediately | Every delay fitting $d+T\le0.36$ |
|---:|---:|---:|
| 3 | 0.06139 | 0.00861 |
| 4 | 0.05722 | 0.00739 |
| 5 | 0.04435 | 0.00392 |
| 6 | 0.02800 | 0.000816 |

At four levels and area 0.015 the immediate estimate still exceeds 0.01035 across all 36 cases. Allow the full range of delays and this lower estimate is zero in every one of those cases. These comparisons concern global statistics. A small subsystem could equilibrate while these statistics persist. Further charges, an interacting readout Hamiltonian or changing the launch can alter the conclusion.

## Counting only states known to exist

Use the [earlier invariant polynomials](../HDBLAST_BLOCKS_20261229/local.md) in creation variables. There is a scalar $a$, vector $B$ and traceless symmetric matrix $C$. Include $a$, traces of $C^j$ for $j=2,3,4$, and $B^t C^k B$ for $k=0,1,2,3$. They are algebraically independent. For distinct eigenvalues, the three traces with the zero first trace determine the unordered eigenvalues by Newton identities, with nonsingular local Jacobian. In that eigenbasis the four contractions independently vary with the four squared components by the Vandermonde determinant. Each additional multiplet supplies another independent invariant, the sum of squares of its creators.

In a block $b=(N,E)$ let $g_b$ count monomials of those degrees. The generator degrees are $(1,1),(j,3j),(2+k,4+3k)$ and $(2,2n)$ for each $n\ge4$ through the cutoff. Multiplication adds degrees. These monomials give at least $g_b$ linearly independent singlets, even if more exist. For example at $(4,8)$ there are $(B^tB)^2$, $a^2\,\mathrm{tr}(C^2)$ and $a B^t C B$. A block-uniform state must give equal probability to any three orthonormal rays in this subspace.

## A measurement that includes the tail

For each even $N\le60$ and $E\le3N$ with initial support, measure first the separately radial product rays having higher levels empty. Complete this list to $g_b$ orthonormal rays in the subspace just counted. Pool **everything else** into one outcome. In the free comparison the listed radial rays have probabilities $p_{bi}$ from the prepared field, independent of the delay. The additional rays have zero free weight because the entire free input in that block is radial. Put $p_b=\sum_i p_{bi}$. The pooled probability is $1-\sum_b p_b$.

A comparator gives probability $q_b/g_b$ per selected ray, where $q_b$ is the total it assigns to those rays alone. Give it complete freedom to apportion probability between the selected groups and the pool. For distributions $p,q$ define their affinity $A=\sum_j\sqrt{p_jq_j}$. Cauchy–Schwarz applied to the coefficients of $\sqrt{q_b}$ and the square root of the pooled mass yields

$$
 A_{\rm free,target}\le\sqrt{1-L},\qquad
 L=\sum_b\left[p_b-\frac{(\sum_i\sqrt{p_{bi}})^2}{g_b}\right].
$$

The angle between unit vectors of square-root probabilities obeys the triangle inequality. Measurement can only decrease the angle from free to evolved state, since the absolute overlap of their purifications is bounded above by the affinity by projecting onto each outcome. Use the [integrated variance bound](clock.md) $\delta$ on that initial angle. The trace distance exceeds or equals the measured total variation, which in turn is at least $1-A$ by $\min(p_j,q_j)\le\sqrt{p_jq_j}$. Thus

$$
 D_{\rm tr}(\rho_{\rm final},\sigma)\ge
 1-\cos\!\left(\max\{0,\arcsin\sqrt{L}-\delta\}\right).
$$

Only recorded probabilities and freely evolving moments enter. The supplied calculation uses the **rms_now** and **rms_all** columns of [clock.csv](clock.csv) multiplied by the desired area. These two columns are independent of area. The assignment of the pooled tail is conservative. Rounding and uncertainty in the numerical launch are excluded, especially relevant to the small six-level estimate. Run **python3 -IB uniform.py** to print each area, followed by the minimum and number of positive results for immediate and unrestricted onset respectively.
