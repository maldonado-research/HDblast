# Finite reservoir diagnostic for the massive B grid

[Study guide](README.md) · [Finite times](calibrated.md)

Run **python3 -I -B stationary.py** from this directory. Only the standard library and the neighboring [integer grid](../HDBLAST_TRANSFER_20261215/grid_exact.py) are needed. The [table](values.csv) includes both absolute and difference rows. The optional **python3 -I -B independent.py** uses the other [grid implementation](../HDBLAST_TRANSFER_20261215/grid.py) with SciPy and Decimal for an independent numerical check.

## Assumptions

Consider the same two donors and 331 occupation states as the massive B example. Let $\delta_i$ be the bare energy of configuration $i$ above the initial value $E_0=7.119239\ldots$. A hypothetical reservoir initially has energy $R>0$. When the system is in configuration $i$ it has $R-\delta_i$ left, with prescribed statistical weight $w_i=(R-\delta_i)_+$. Keep the initial vertex's connected component on sites of positive weight. Assume continuous time and suppose the rates on retained edges are positive, bidirectional, and satisfy detailed balance for these weights. For example one may take $k_{i\leftarrow j}=b_{ij} w_i$ for symmetric positive $b_{ij}$ on edges. Then $\pi_i=w_i/\sum_j w_j$ on this component is the unique stationary law. **This law is independent of such rate choices.** Relaxation time and finite-time outcomes can depend on all of them.

This changes the model. Projection noise in the dephasing calculation does not imply these weights. We have imposed a classical reservoir with a linear density of states, with no interaction energy in the balance. A microscopic realization, strong-coupling corrections and any work to decouple the system remain open.

## Findings

Use total expected count $N$, full daughter energy $E$, donor energy lost $L$, and energy supplied by the reservoir $W=\langle\delta\rangle$. Then $E=L+W$. Negative $W$ means the reservoir gains energy. Changes are scattering on minus off, without per-donor normalization.

| $R$ | Sites off/on | $\Delta N$ | $\Delta E$ | $\Delta L$ | $\Delta W$ |
|---:|---:|---:|---:|---:|---:|
| 0.1 | 9 / 123 | 0.097484 | −0.918076 | 0.570646 | −1.488722 |
| 1 | 11 / 135 | 0.197664 | −0.593591 | 0.921705 | −1.515297 |
| 2 | 15 / 155 | 0.161277 | −0.765135 | 0.766573 | −1.531709 |
| 5 | 16 / 219 | 0.095157 | −0.595965 | 0.410657 | −1.006622 |
| 10 | 16 / 299 | 0.076588 | 0.275063 | 0.165953 | 0.109110 |
| 20 | 16 / 331 | 0.109440 | 1.691845 | 0.218182 | 1.473663 |
| 100 | 16 / 331 | 0.132602 | 2.656066 | 0.263816 | 2.392250 |

Over **all $R>0$** the rational checks give $\Delta N>0.017$ and $\Delta L>0.16$. Each quantity below changes from negative to positive precisely once.

| Quantity | Bracket for its unique zero |
|:---|:---|
| $W_{\rm off}$ | (2.20313567558, 2.20313567559) |
| $W_{\rm on}$ | (8.37138432559, 8.37138432560) |
| $\Delta E$ | (8.54799175358, 8.54799175359) |
| $\Delta W$ | (9.44371352050, 9.44371352051) |

Between the last two crossings the daughters gain both number and energy while the reservoir supplies **less** energy. For instance at $R=9$, the changes in $E,L,W$ are approximately $+0.088182,+0.177510,-0.089328$. As $R\to\infty$ the weights approach uniform proportions, consistent with the stationary limit of the unital chain. As $R\downarrow0$ the initial site approaches zero weight. Setting $R=0$ directly would violate the preparation assumption.

A useful check comes from the uniform mean over a fixed set of accessible states. Write $\mu$ for the uniform mean detuning. For any observable $A$ the weighted mean is
$$
 \langle A\rangle_R=\overline A-\frac{\operatorname{Cov}_{\rm uniform}(A,\delta)}{R-\mu}.
$$
This follows by expanding the numerator $\sum_i A_i(R-\delta_i)$. Taking $A=\delta$ gives $dW/dR=\operatorname{Var}_{\rm uniform}(\delta)/(R-\mu)^2>0$ on each open interval. At least two distinct energies are accessible for every positive budget. New states enter with zero weight, as verified below. Each individual reservoir draw therefore increases continuously. The difference of the two draws needs a separate check.

## Proof method

1. The [grid certificate](../HDBLAST_TRANSFER_20261215/grid.md) uses $S=2^{80}$. Detunings are enclosed within $160/S$ and individual reported observables within $320/S$. The integer calculation checks that every nominally zero detuning corresponds to fermions at opposite labels $+3,-3$ and absent or stationary bosons. Each flavor then has exactly the initial donor energy. Other detunings are separated from zero. Within each unrestricted initial component the nonpositive-energy subgraph is connected. Every positive-detuning site has a neighbor lower in detuning by more than the combined error. Induction along these descending edges shows that every site in the unrestricted initial component with $\delta_i<R$ is accessible. Thus the total weight is continuous when a new threshold opens. The code also explicitly reconstructs the restricted components at the seven tabulated radii.
2. Work with integer-based nominal detunings. Taking the positive part is 1-Lipschitz, so even near nominal knots the total absolute weight error is at most $331\cdot160/S$. Nominal total weight exceeds 2 already at $R=0$. Normalizing the weights costs at most twice their absolute error divided by the nominal sum. All observables have magnitude at most 20, so the conservative bound $(320+2\cdot20\cdot331\cdot160)/S<10^{-17}$ controls each mean for every $R>0$.
3. On each nominal interval every mean is an affine numerator over a positive affine denominator. Bringing each difference to the common product denominator gives a quadratic numerator. The script subtracts the desired margin plus twice the error allowance after orienting the sign. For a finite interval $[a,b]$ it verifies positivity of all three Bernstein coefficients $p(a),p(a)+(b-a)p'(a)/2,p(b)$. The final unbounded interval uses positive coefficients in powers of $R-a$. These exact tests cover the full half-line except each individual observable's proposed crossing interval.
4. Opposite endpoint signs hold across each narrow bracket, and the energy enclosures exclude all actual detuning knots from those brackets. Hence the exact numerator on the bracket is one quadratic or lower-degree polynomial with opposite endpoint signs, which has exactly one interior zero. The independent 65-digit recomputation verified all eight endpoint signs and differed by at most $3\cdot10^{-24}$ over 56 means. This independent numerical agreement is separate from the rational proof.


The [finite-time test](calibrated.md) shows why specifying an equilibrium cannot settle what happens during a finite pulse. It uses a different, quadratic density of states.
