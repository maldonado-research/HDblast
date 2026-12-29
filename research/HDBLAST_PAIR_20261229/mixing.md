# What can a noisy drive imitate?

[All distances](mixing.csv) · [Verifier](mixing.py) · [Reduced spectra](schmidt.csv) · [Spring tests](limits.md)

A short change in spring stiffness can excite a quantum oscillator even when its mean position never moves. That observation alone cannot distinguish a coupled field from a prescribed modulation. The change in the **spectrum of the pump state** can.

## A null model with no restriction on the waveform

Take the same reduced pump state $\rho_0$ as in the joint ground. Draw a classical label independently of that preparation and apply any pump unitary for that label. This allows arbitrary stochastic offsets, arbitrary spring histories and even nonlinear Hamiltonians. There is no bound on the work provided. The resulting state belongs to

$$
 \mathcal C=\operatorname{conv}\{U\rho_0U^\dagger\}.
$$

We compare only the state at radius 4. A zero distance here is compatible with this set. It does not produce a waveform, explain the work budget or reproduce the trajectory.

Let $p,q$ be the decreasing spectra of the initial and final pump states, padded with zeros to the same finite dimension. In the pure joint calculation these are the squared Schmidt coefficients. With $D=\tfrac12\|\cdot\|_1$, the exact distance in the finite model is

$$
 \min_{\sigma\in\mathcal C} D(\rho_4,\sigma)
 =\max_{0\le k\le d} \sum_{i=1}^{k}(q_i-p_i).
$$

This is an application of [approximate majorization](https://arxiv.org/abs/1706.05264). For any rank $k$ projection onto the top final eigenvectors, the expectation on every member of the hull is at most the sum of the top $k$ initial eigenvalues. This gives the lower bound directly. For equality, write the distance as the maximum of $\operatorname{Tr}[E(\rho_4-\sigma)]$ over effects $0\le E\le I$. Interchange minimum and maximum by the finite-dimensional minimax theorem for bilinear forms on compact convex sets. With decreasing effect eigenvalues $e_i$, the largest overlap with the orbit is $\sum_i e_i p_i$ by eigenvalue rearrangement. The best alignment with the target gives $\sum_i e_i q_i$. Each decreasing effect spectrum is a convex combination of leading blocks of ones followed by zeros, including the all-zero vector. Maximization therefore gives the formula.

For a **single** deterministic history, the minimum instead equals $\sum_i |p_i-q_i|/2$ by the trace-norm eigenvalue inequality, attained by aligning eigenbases. Both values appear in the table. The verifier normalizes spectra, checks purities computed separately and includes examples in which the rank-one test misses a higher-rank obstruction and in which randomization succeeds.

## Which pulse can be imitated?

Pulse B, $g=10$. Distances are fractions of unit trace distance. Each row uses its own initial ground.

| Field cutoff and grid | Offset | Initial purity | Final purity | One unitary | Any mixture |
|---|---:|---:|---:|---:|---:|
| One level, base | 0 | 0.94451 | 0.97055 | 0.01359 | 0.01359 |
| One level, base | 1 | 0.94451 | 0.86178 | 0.04590 | below $10^{-12}$ |
| Two levels, wide | 0 | 0.79395 | 0.87401 | 0.04807 | 0.04807 |
| Two levels, wide | 1 | 0.79395 | 0.62046 | 0.12847 | below $10^{-12}$ |

The centered pulse **reduces entanglement** in the sense of the linear entropy of the pump. The largest population rises from 0.884601 to 0.932667 in the last centered example. No pump-only mixture with that preparation can do this. The shift of the largest eigenvalue already gives the entire mixture bound. Adjusting both states by trace distances $\epsilon_0,\epsilon_4$ can lower the bound by at most $\epsilon_0+\epsilon_4$, by contractivity and the triangle inequality. No rigorous bound on the physical truncation error is available. Under the offset pulse, the additional [restrictions of a linear spring](limits.md) still have force even when the arbitrary mixture test has none.

## An operational check with no choice of basis

A measurement of exchange symmetry on two independent copies of the pump has antisymmetric probability $(1-\operatorname{Tr}\rho^2)/2$. This follows from $\operatorname{Tr}[\mathrm{SWAP}(\rho\otimes\rho)]=\operatorname{Tr}\rho^2$. Convexity of purity forbids a decrease of that probability under the null. On the wide centered run the probability falls from 0.103024 to 0.062994.

For a preselected run, take $n$ independent pairs at launch and $n$ independent pairs at the endpoint, with fresh independent noise on each copy. Reject the null if the observed drop exceeds half the modeled drop $s>0$. Hoeffding's bound for the difference of the two means puts each one-sided error probability at most $\exp(-ns^2/4)$ under the null and the stated alternative respectively. Thus 7,479 pairs **per stage** suffice for this conservative 5% design in the wide example. The trials column gives $\lceil4\log(20)/s^2\rceil$ for drops above $10^{-7}$ and zero when the design is omitted. This is a thought experiment for repeated preparations. No cosmological measurement protocol is assumed.

A preparation correlated with the classical label, a bath, extra unmeasured degrees of freedom, measurements with feedback, or an initially purer pump changes the comparison. The test alone cannot identify a quantum field as the unique explanation. The model already starts entangled. Only the global state is pure throughout.
