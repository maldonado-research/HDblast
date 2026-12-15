# Exactly one change of sign at every reservoir size from 16 onward

[Study](README.md) · [Collision rules](collisions.md) · [Integer check](crossing.py) · [Independent brackets for three sizes](tail.md)

On the specified massive B grid, take any integer initial multiplicity $n\ge16$. At every $t>0$, turning on scattering increases the expected pair count $N$ and donor energy loss $L$. The change in daughter energy $E$ is initially negative and has **one positive zero**. This zero lies in $(1,15/4)$ with aligned labels and $(4,5)$ with fresh pairings. Thus the signs disagree throughout $[15/4,4]$. These statements hold at fixed grid and reservoir energy 20. Increasing $n$ increases the degeneracies, leaving the two prepared donors and the available momenta unchanged.

## Turning a finite computation into a statement about time

For row generator $Q$ use the stochastic matrix $P=I+Q/2$. Before label restrictions the off-diagonal probabilities are $h^2/(1+4h^2)$, with $h$ the matrix element of that edge. The code bounds the row sums strictly below one before adding the stay probability. Set $x=2t$. For an observable $O$ let $c_k$ be the difference, scattering on minus off, after $k$ such steps with the specified initial law. Then

$$
\Delta O(t)=e^{-x}\sum_{k=0}^\infty c_k\frac{x^k}{k!}.
$$

At least two conversions are needed to reach the first scattering edge. The first three coefficients therefore vanish. At step three a scatter can replace a stay in a state with both pairs present. This leaves pair count and donor loss unchanged. For donor loss the initial energy cancels and we subtract the remaining donor energies in reverse order.

The integer check gives these **strict** signs, including the infinite tail.

| Observable | Pairing | Negative steps | Positive steps |
|---|---|---|---|
| Daughter energy | Aligned | 3 through 7 | 8 onward |
| Daughter energy | Fresh | 3 through 8 | 9 onward |
| Pair count and donor loss | Either | None | 4 onward |

Consequently $F(x)=e^x\Delta E(x/2)/x^8$ is strictly increasing on $x>0$ for both rules. Every negative power has a negative coefficient or zero, the constant can have either sign, and every positive power has a positive coefficient. The series converges locally uniformly away from zero. This proves uniqueness once opposite signs have been established. It does not imply that the unscaled energy difference is monotone.

## Certificate over step number and multiplicity

The proof uses integer enclosures with outward rounding. Run [crossing.py](crossing.py) with assertions on. It uses the [integer grid](../HDBLAST_TRANSFER_20261215/grid_exact.py), the bath construction in [stationary.py](stationary.py) and the [check of energy ties](ties.py).

* At scale $S=2^{80}$ a matrix element lies between the grid integer divided by $S$ and its successor divided by $S$. Each observable is within $320/S$ of its grid value and each defect within $160/S$. Thus $w_i=(1-\delta_i/20)^2$ has error at most $32/S$ here, using the grid range and the sharper individual energy bounds in the [stationary calculation](stationary.md). The tie check independently generates the four energy columns and represents exact sums by their sorted mass and momentum terms. A donor at either prepared momentum is replaced by the two exactly matched energies. Within each of 68 nominal classes all signatures agree. Distinct classes differ by more than $640/S$ and the zero class is exact. Thus the order and ties, including at the cap $w=1$, survive rounding.
* Propagate the observable backward by $v_i\mapsto v_i+\sum_{j\ne i}p_{ij}(v_j-v_i)$. Each value lies in $[0,20]$. With value scale $A=2^{26}$ and probability scale $B=2^{32}$, signed products and partial sums have magnitude bounded by $20AB<2^{63}$ because even the upper probabilities sum to less than one. Other large products, including Poisson weights, use Python integers. There are at most 32 neighbors. The code brackets the unrestricted probability within two units of $1/B$. The fresh ratio introduces less than one further unit. At each step the floor costs at most $1/A$ and a row contributes at most $32\cdot20\cdot3/B$ in probability error. A stochastic matrix cannot enlarge a uniform error. Including the initial energy error and floors on input and averaging, a sufficient allowance per mean up to step 160 is
$$
320/S+2/A+160(1/A+32\cdot20\cdot3/B)<5200/A.
$$
  Both means receive this allowance. No floating-point decision enters the sign checks.
* For $16\le n<1024$ the weight enclosures give identical rounded multiplicities at both ends. Fresh probabilities use the rounded ratio. Aligned calculations group equal layers, then average by their integer counts.
* For $n\ge1024$ each fresh ratio uses the interval for $D_i/n$ about the nominal weight with radius $32/S+1/(2\cdot1024)$ rounded upward. Divide positive intervals and cap at one. The backward update is increasing in all input values for any allowed row. On a lower input vector, minimize each term by picking its lower probability for positive slope and its upper probability for negative slope. Reverse the choices for the upper bound. The interval already includes the uncertain probabilities. The allowance above covers the remaining arithmetic.
* For aligned labels, a given layer is the induced graph of sites whose capped weight is at least the layer coordinate in $(0,1]$. Rounding half up is exactly sampling at $(a-1/2)/n$, including equality. For each step use the computed layer heights at the **true** ordered knots. Replacing the integral by the midpoint sum costs at most the sum of absolute successive height differences divided by $2n$, by applying the bound to each step discontinuity. Replacing true knots by nominal knots in the integral costs at most $331\cdot20\cdot32/S$ by a union bound. Moving the knots preserves the sequence of heights by the tie check. The arithmetic allowance controls the heights themselves.
* Beyond step 160 any further backward average lies between the minimum and maximum of the step-160 vector on the accessible component. In the aligned case use separate extrema at each layer over present vertices of the original reachable graph, a safe superset, then average. Comparing opposite extrema between runs still gives strict positive lower bounds. This avoids extrapolation from a sampled time series.

## Endpoints and a perturbation with the same equilibrium

For $t=1,5$ and the relevant near endpoint $15/4$ or $4$, condition the Poisson distribution on steps 0 through 160. Its relative weights are rational. The absolute error for the difference is bounded by

$$
40\frac{10^{161}}{161!}\frac{1}{1-10/162}
$$

using $x\le10$ and the range of the observable. After all deductions the certified signed margins exceed $0.0005$ at each tested endpoint. At $15/4$ the aligned lower bound exceeds $0.000706$ and at $4$ the fresh upper bound is below $-0.000598$.

Could the disagreement be explained solely by aligned labels staying in separate components? Allow an independent, energy-preserving uniform permutation of the current label at rate $r>0$. The stationary distribution now agrees with the fresh rule and is unique on the lifted initial grid component, since every vertex has label 1. Initial system transition rates are unchanged. On $7.5\le x\le8$, both $F$ for aligned labels and $x^8e^{-x}$ are positive and increasing, so the aligned margin exceeds $0.0005$ on the entire interval. Couple the two aligned experiments with and without resets up to their first reset. The difference in each mean is at most $20(1-e^{-rt})$, so the scattering contrast changes by at most $40rt$. **Every $0<r\le2\times10^{-6}$ retains the positive sign throughout the band** since the change is at most 0.00032. The fresh sign stays negative. This sufficient range is conservative. See the [relaxation bounds](relaxation.md) for the opposite limit.
