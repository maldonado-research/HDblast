# What survives when the outputs exchange places?

[Study guide](README.md) · [Checked bounds](exchange.py) · [Before exchanges](thermal.md)

**After 1,017 random exchanges the first-half and total counts come within 1% of an exchangeable law. A finer count still distinguishes the source by more than 1.72%.** The change occurs without changing the number of particles, their free energy or the boson distribution.

This is an exactly specified test channel after production. There is no conversion between its step number and cosmological time. The 1% tolerance is a reporting choice.

## One exchange

Use the 1,000 occupied donors and full clearing of the [reference sequence](model.md). Independently at each subsequent step, draw a slot uniformly from each half and swap their occupations. Draw with replacement across steps and include null moves when both bits agree. This operation can be a classical mixture of fermionic mode permutations. Signs in their implementation have no effect on number probabilities. The protocol assumes external randomness and equal output energies. It represents a way of redistributing labels, without a cross section or a physical mechanism for selecting the slots. In particular it supplies no chemical equilibration.

With $H=500$, let $i$ be the early count, $k$ the total output count and $j=k-i$. The count $k$ stays fixed. The transition probabilities for $i$ are

$$
 u_i=\frac{(H-i)j}{H^2},\qquad
 d_i=\frac{i(H-j)}{H^2},\qquad
 p(i\to i+1)=u_i,\quad p(i\to i-1)=d_i,\quad p(i\to i)=1-u_i-d_i .
$$

Every swap preserves a uniform subset of size $k$. Thus the conditional hypergeometric law is invariant for each $k$. The distance to the class of these laws with arbitrary total weights cannot increase, by contraction under a common stochastic map. The projected counts obey this rule for every input distribution, including the state produced by the [finite clock](clock.md).

## A crossing with a one-step bracket

The table bounds the minimum total variation distance for **only** $(i,k)$. It includes the carrier-32 clock error.

| Attempts | Lower | Upper |
|---:|---:|---:|
| 500 | 0.0782 | 0.0797 |
| 1,000 | 0.01066 | 0.01070 |
| 1,016 | 0.010007 | 0.010030 |
| 1,017 | 0.009967 | 0.009990 |
| 2,000 | 0.0001938 | 0.0001941 |

Consequently **1,017 is the first step below 0.01** in this protocol. At each step the lower bound uses the conditional score of the [order test](thermal.md) with $c=1/2$. The upper bound compares with uniform subsets at the exact output count distribution. A tighter score was used in the separate initial test. No optimization of the later bounds is needed for the crossing.

For a reproducible enclosure, round the [initial lower table](thermal.py) down to integer units of $2^{-46}$. At each step sum incoming masses times their integer transition numerators and divide by $H^2$, rounding down. Since each numerator is at most $H^2$ and total input mass in integer units is at most $2^{46}$, no cell sum can exceed $2^{46}H^2<2^{64}$. The code uses unsigned 64-bit arrays and checks the compact neighbor indices. The computed cells remain lower bounds. Discard missing mass in the score and use each lower column sum times the conditional hypergeometric probabilities, rounded down, in the overlap. Thus both comparisons are conservative. The code adds $10^{-8}$ of slack in either direction for the clock.

An [independent numerical check](dense.py) builds dense matrices for the source and each fixed-total exchange kernel. It uses binary powers and a higher cutoff of 270. Its median score gap and same-total distance are 0.01000726 and 0.01002912 at step 1,016, then 0.00996725 and 0.00998893 at step 1,017. These floating-point results check the reference law. The integer bounds establish the crossing.

## Why four quarters retain information longer

For $k>0$ define a score $B$ as the fraction of occupied slots in quarters two and four, and use $B=1/2$ if $k=0$. Its expectation is $1/2$ for every exchangeable law. The marks indicating these quarters average to $1/2$ **within each half**. Each particle has probability $1/H$ of changing halves and its destination then has mean mark $1/2$. Equivalently, sum the changes of the marked occupations over all possible swaps. Therefore

$$
 \mathbb E[B_t]-1/2=(1-1/H)^t(\mathbb E[B_0]-1/2).
$$

The analogous early versus late imbalance decays as $(1-2/H)^t$, since a selected particle changes sides. The two statistics lose information at different rates.

To bound the initial score, augment the pure birth recurrence with $b_m$, the expectation of the marked count times the indicator of $m$ births. At an encounter with mark $g\in\{0,1\}$, the incoming terms are

$$
 b'_m=(1-r_m)b_m+r_{m-1}(b_{m-1}+g p_{m-1}) .
$$

Omit the second term at zero. All terms are nonnegative. Apply the same lower interval arithmetic as for $p_m$. Then $p_0/2+\sum_{m>0}b_m/m$ bounds the starting score from below. The initial reference excess exceeds 0.13205628. Applying the exact decay factor and subtracting the clock allowance yields a distance above 0.0172 at 1,017 swaps and above 0.0024 at 2,000 swaps. In particular, the gap still exceeds 0.01 after 1,289 attempts. The full output record requires at least 1,290 attempts to fall below 1%. These are **lower bounds** for the distance using quarter counts or finer information.

Even if a different process erased all order by a uniform permutation, the equality of boson and total daughter fermion counts would survive. Testing whether the particles can actually reach thermal equilibrium requires additional degrees of freedom and reactions.
