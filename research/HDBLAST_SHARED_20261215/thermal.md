# Can the particle counts reveal the order of production?

[Study guide](README.md) · [Integer and rational checks](thermal.py) · [Collision law](verify.md) · [Clock error](clock.md)

Take 1,000 occupied donors, initially empty shared and outgoing modes, angle $\pi/64$ and complete transfer after each encounter. At the end, count the occupied outgoing modes among the first 500 ($i$) and among all 1,000 ($k$). The boson occupation also equals $k$ in the ordered reference sequence. One readout suffices. There are no intermediate measurements.

The first half contributes a mean of **2.32205716** particles, the second **7.62148097**. The boson count looks nearly thermal. Even allowing any distribution of the total, a model that treats the outgoing labels as interchangeable misses the distribution of the two counts by **48.31%** in total variation.

For probability laws $P,Q$ we use $d(P,Q)=1-\sum_x\min(P_x,Q_x)$. Equivalently, this is the largest difference in probability of an event. Any score valued in $[0,1]$ gives a lower bound via its expectation difference. All comparisons are between theoretical distributions. These are neither data fits to the sky nor significance levels.

## The most permissive test of order used here

Under exchangeability of the output occupation bits, every subset of $k$ slots is equally probable conditional on $k$. The induced law has the form

$$
 Q_{ik}=x_k h_{i|k},\qquad
 h_{i|k}=\binom{500}{i}\binom{500}{k-i}\bigg/\binom{1000}{k}.
$$

Allow **any** probability vector $x$, including the exact source count law. This class includes free equal-energy fermion modes in a permutation-symmetric thermal ensemble even with constraints on their total, or mixtures of such laws. It allows correlations with the boson. It excludes label-dependent couplings or energies that break this symmetry. A failure of the test cannot rule out every interacting or spatially inhomogeneous equilibrium.

### Lower bound from one specified score

Use $c=\sum_{i=0}^6 h_{i|16}=0.22539866204\ldots$. For each $k$ let $b_k$ be the first index where the cumulative conditional probability reaches $c$. Give score 1 below $b_k$, score 0 above, and score

$$
 w_{b_k,k}=\frac{c-\sum_{i<b_k}h_{i|k}}{h_{b_k|k}}
$$

on the boundary. Every exchangeable model has expected score exactly $c$. The ordered source has expected score above 0.70851159. This rewards samples with unusually few particles in early slots **relative to their own total**. The threshold was chosen by exploring conditional probability breakpoints of the model. The proof needs just this one witness and no optimization assumptions.

### Upper bound from a concrete comparison

Use the lower joint probabilities $P^-_{ik}$ described below. For $k\le240$ except $k=16$ take $x_k$ equal to $P^-_{b_k,k}/h_{b_k|k}$ rounded down to a multiple of $2^{-88}$. Set $x_k=0$ above 240 and assign all remaining mass to $k=16$. The code verifies this vector is nonnegative and sums to one. Its overlap with the source is at least the sum of the minima of $P^-_{ik}$ and the downward-rounded $x_k h_{i|k}$. Together the two bounds give

$$
 0.48311292 < \min_x d(P,Q) < 0.48311294 .
$$

This is sharp to the stated precision for the **two counts**. Keeping every output bit can only increase the minimum distance. The upper bound need not hold for that finer measurement.

## Two comparisons that discard order

**Boson alone.** Compare $p_k=\sum_i P_{ik}$ to $g_k=(1-q)q^k$, $q=\mu/(1+\mu)$, where $\mu$ is the exact mean. This is a harmonic oscillator Gibbs distribution with its temperature fitted by the mean. The reference distance lies in $(0.00608465,0.00608469)$. There is a mechanism for this proximity. In a [weak interaction limit](renewal.md), the stimulated birth rate becomes proportional to $m+1$, producing an exactly geometric marginal during growth.

**Independent species totals.** Write $L=n_\ell+\sum_j n_{d_j}$. Since $m=L$, the joint law is supported on the diagonal with weights $p_k$. The closest product law $a\otimes b$ maximizes $\sum_k\min(p_k,a_k b_k)$. Put $y_k=\sqrt{\min(p_k,a_k b_k)}$. Cauchy–Schwarz gives $\sum y_k\le1$. To maximize $\sum y_k^2$ under that budget and the caps $\sqrt{p_k}$, fill the largest caps in decreasing order, put the remainder in the next slot, then stop. Indeed the resulting vector dominates every other sorted vector in every partial sum, and squaring is increasing and convex on nonnegative arguments. Since $\sum\sqrt{p_k}\ge1$, choosing $a=b=y$ attains the bound. The minimum distance lies in $(0.73383887,0.73383888)$. This comparison penalizes the exact count constraint. The order test above avoids that objection.

## How rounding and the infinite tail are controlled

For this case the reference count increases by one with probability $r_m=\sin^2(\pi\sqrt{m+1}/64)$ and otherwise stays fixed. A first propagation gives $i$ at step 500. For each $i$ propagate that mass a further 500 steps to obtain $P_{ik}$. No count above $M=240$ can return. With $W=2^{88}$ the script performs the following checks.

1. Bracket $\pi$ using the alternating series for $16\arctan(1/5)-4\arctan(1/239)$. For $z=(m+1)\pi^2/1024<3$, $(1-\cos\sqrt z)/2$ is increasing. Alternating Taylor sums through powers 18 and 19 give lower and upper bounds at the respective endpoints.
2. Round **both** jump and stay probabilities down in units $1/W$. Round each new cell down after addition. Positivity implies entrywise lower bounds throughout. Lost mass $\tau=1-\sum P^-_{ik}<10^{-12}$ covers both rounding and truncation. Multiplying by 1,000 bounds the missing first moment. The score calculation discards missing mass and rounds fractional contributions down.
3. For the geometric overlap use the exact decimal mean 9.94353812816 as a center. At this center the omitted overlap is at most $\tau+(M+1)/W$, including geometric rounding. Moving to the actual mean costs at most the mean error in total variation. Couple both geometric laws by the same uniform quantile. Their counts are ordered, so the probability they differ is at most the expected absolute difference, equal to the difference of means in absolute value.
4. For the product calculation use the lower marginal as caps. The code brackets their square roots by adjacent integer multiples of $1/W$ and checks where the budget runs out. Restoring all lost mass increases optimal overlap by at most $\tau$, since this bound holds for every fixed product law.

## Finite clock and imperfect preparation

Distance to any fixed set of distributions is 1-Lipschitz in total variation. The [finite clock](clock.md) with carrier 32 changes final event probabilities by less than $10^{-8}$. The two-count distance therefore remains above 0.48311, and the product distance above 0.73383. The same-mean geometric comparison also pays for a shift in the mean of at most $10^{-5}$. Its distance remains below **0.00610**.

For general donor filling $f$ and transfer $s$, couple the ordered reference to the fully filled, fully cleared reference using identical conversion uniforms. Until the first discrepancy, the shared fermion starts each step empty. Only successful births on the full path can then create a discrepancy. Each requires both an occupied donor and a successful transfer to maintain agreement. Conditional on that full path, agreement has probability at least $(fs)^k$. Hence the change in the outgoing two-count law is bounded by $1-\mathbb E[(fs)^k]\le(1-fs)\mu$. Even at $fs\ge0.999$ the order distance exceeds 0.473 including the clock allowance. This robustness estimate concerns the output counts. It gives no such guarantee at low filling or after substantial scattering.
