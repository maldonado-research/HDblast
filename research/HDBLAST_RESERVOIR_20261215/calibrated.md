# Equal equilibrium scattering rates can hide opposite energy changes

[Study guide](README.md) · [Stationary calculation](stationary.md) · [Integer check](calibrated.py) · [Independent rate graph](rates.py)

Two continuous-time models use the same initial donors, bare energies, reservoir, allowed states and conversion rates. They even have the same stationary distribution and the same **mean number of scattering jumps per unit time at stationarity**. Yet opening the scattering channel raises daughter energy in one model and lowers it in the other at the same time.

## Result at dimensionless time 300

Take the [massive B grid](../HDBLAST_TRANSFER_20261215/grid.md), with free energy measured relative to the initial two-donor energy. Daughter modes start empty. Each donor can become a boson and a fermion, and the inverse reaction is allowed. Scattering redirects the two produced fermions into two other species and can run in reverse. With scattering off, the initial state accesses 16 configurations. With either scattering rule on, it accesses 331.

The numbers are changes from the same no-scattering trajectory. The energy drawn from the reservoir is its initial energy minus its mean remaining energy. Positive donor loss means donor energy is released.

| Scattering rule | Pairs | Daughter energy | Donor loss | Reservoir draw |
|---|---:|---:|---:|---:|
| Scaled Barker | +0.083891 | **+0.092845** | +0.254295 | −0.161450 |
| Scaled Metropolis | +0.084190 | **−0.038385** | +0.277984 | −0.316369 |

Both rules increase the mean number of pairs by almost the same amount. With Metropolis rates the extra donor loss is outweighed by the reduction in reservoir input. The reservoir draw itself is about +0.235558 without scattering, +0.074108 with Barker and −0.080811 with Metropolis. In the last case the reservoir ends with more energy than it started with.

## Specifying the two dynamics

Write $\delta_i$ for the bare energy above the initial energy at site $i$. A classical reservoir starts with energy $R=20$ and has energy $R-\delta_i$ in configuration $i$. Assign a **quadratic** density of states $w_i=(R-\delta_i)^2$. All 331 residual energies are positive here. The [stationary study](stationary.md) uses a separate linear law. Its thresholds do not apply here.

For a conversion or scattering edge from $i$ to $j$, use the [preceding matrix elements](../HDBLAST_TRANSFER_20261215/grid_exact.py) $V_{ij}$ with unit coupling on the corresponding graph. Choose the symmetric reference rate
$$
 b_{ij}=\frac{2|V_{ij}|^2}{1+(\delta_i-\delta_j)^2}.
$$
This factor is borrowed from [the dephasing limit](../HDBLAST_TRANSFER_20261215/kinetic.md) with rate one. The reservoir weights and the following modifications are new assumptions. Time here is the dimensionless clock of the resulting classical process. There is no error estimate connecting this modified process to a microscopic quantum bath.

Set $q=w_j/w_i$. Define the Barker factor $B(q)=2q/(1+q)$, with the factor two chosen so $B(1)=1$, and the Metropolis factor $M(q)=\min(1,q)$. For both models use $b_{ij}B(q)$ for conversion and recombination. On scattering edges use $m_f b_{ij} f(q)$ for $f=B$ or $M$. Each factor satisfies $f(q)=q f(1/q)$, so each model obeys detailed balance with $\pi_i=w_i/\sum_j w_j$. In the off case normalize over the initial component only.

Set the multipliers by requiring
$$
 m_f\sum_i\pi_i\sum_{j:\,i\to j\ {\rm scatter}} b_{ij}f(w_j/w_i)=0.08 .
$$
This fixes $m_B\simeq0.97053185$ and $m_M\simeq1.00286034$ before evolution. It matches the **equilibrium** scattering activity, counting jumps in either direction. The two generators still differ edge by edge. The ratio of Metropolis to Barker scattering rates is
$$
 \frac{m_M}{m_B}\frac{1+\min(w_i,w_j)/\max(w_i,w_j)}{2}.
$$
Relative to Barker, Metropolis favors links between states of similar weight. The ratio is symmetric on an edge, preserving the forward-to-reverse ratio. At finite time the expected numbers of jumps need not match. Equilibrium measurements and a single mean rate cannot fix the transient sign. This is an existence example selected after exploring parameters, with no inference about how often a reversal occurs.

## Error calculation

The two independent implementations use column probabilities. In [calibrated.py](calibrated.py) the assembly starts with outgoing edges, inserts them by destination, and closes each source column to zero. It uses [the grid certificate](../HDBLAST_TRANSFER_20261215/grid.md) with $S=2^{80}$. All the following bounds are for the classical model just defined.

1. An edge amplitude is between its integer value divided by $S$ and that value plus $1/S$. Each detuning has radius $160/S$. Enclose each absolute gap with radius $320/S$, truncated below at zero. Bound $w_i$ using the two positive endpoints of $R-\delta_i$. Both rate factors are increasing in destination weight and decreasing in source weight. This gives lower and upper bounds for each unscaled rate rounded outward on the $1/S$ grid.
2. Enclose the equilibrium mean scattering rate by summing the lower and upper bounds for $w_i$ times each outgoing scattering rate, then dividing by the opposite bound for the sum of weights. Taking reciprocals and multiplying by $2/25$ encloses each multiplier. The widths are below $4\times10^{-22}$. Outward rounding of the scaled rates gives an interval per directed edge. The generator built from lower rates differs from the true one by at most $64000/S$ in induced 1-norm, counting the diagonal as well. Both preserve probability. Variation of constants costs at most $300\cdot64000/S$ in population 1-norm.
3. The outgoing sum is below four at every site. For the rounded generator $L$ the matrix $I+L/4$ is column stochastic. The [integer routine](../HDBLAST_TRANSFER_20261215/kinetic.py) takes 30 steps of duration 10 by averaging its powers with Poisson weights of mean 40. Each step conditions on powers 0 through 160. The discarded probability is bounded by $40^{161}/(161!(1-40/162))$ even without the exponential prefactor. Conditioning costs at most twice this bound. Each of 160 applications floors every component once, as does the final weighted average. This adds at most $331\cdot161/S$ per step. Stochastic contraction makes the errors additive even for this nonsymmetric generator.
4. Total population error is below $10^{-15}$. The observables are bounded by 20 with input errors below $320/S$. Each mean therefore has error below $10^{-13}$ before display rounding. After accounting for both runs the code certifies $\Delta E_B>0.0928$ and $\Delta E_M<-0.0383$.

The second computation uses [forward enumeration](../HDBLAST_TRANSFER_20261215/grid.py), assembles the rates directly with floating-point arithmetic, checks detailed balance and compares the sparse matrix exponential against the integer endpoints. Maximum absolute disagreement across the means was below $4\times10^{-13}$ in the reference run.
