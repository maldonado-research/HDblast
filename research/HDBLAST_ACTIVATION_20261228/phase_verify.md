# Independent check of phase averaging

Run **python3 phase_verify.py** with NumPy beside the four phase tables and [limits.csv](limits.csv). This checks all 16 equal-threshold comparisons using the saved mode ratios. It shares their physical assumptions and does not rerun the shell evolution.

## Fourier projection

In the final free region every occupied oscillator has even particle number. Let $J$ be half the total conformal energy, so a pair at level $n$ increments $J$ by $n$. For incoming-vacuum histories with final ratios $a_n,b_n$ in the same real harmonic basis, the coefficient of $w^j$ in
$$
 G_{ab}(w)=\prod_n
 \frac{[(1-|a_n|^2)(1-|b_n|^2)]^{n^2/4}}
 {(1-a_n\bar b_n w^n)^{n^2/2}}
$$
is the overlap $g_j=\langle A|\Pi_j|B\rangle$ in the energy block $J=j$. The diagonal products give its two probabilities $p_j,q_j$. The fractional powers continue from $w=0$ and each denominator base has positive real part for $|w|\le1$.

The [check](phase_verify.py) evaluates the products at 4096 roots of unity and applies an FFT. It groups indices modulo 4096, independently of the power-series recurrence in [decision.py](decision.py). With $L=4096$ and $t=0.02$, the omitted probability above $L-1$ is bounded by $e^{-Lt}G_{aa}(e^t)$ and likewise for B. The code checks convergence at $e^t$ and bounds below $10^{-22}$. Cauchy–Schwarz bounds the total absolute overlap folded back by the geometric mean of those two tails. Floating-point roundoff is separate.

## Four comparisons

* For each block use the vectors $\sqrt p(1,0)$ and $\sqrt q(c,\sqrt{1-c^2})$ with $c=|g|/\sqrt{pq}$ when $pq>0$. Diagonalize the difference of their outer products. Add one quarter of the summed absolute eigenvalues to $1/2$ for optimal equal-prior success after phase averaging. The vacuum and first pair each have one-dimensional support here. The code enforces their known overlap magnitudes and clips tiny numerical violations elsewhere after checking residuals.
* Before averaging use one block with $p=q=1$ and $g=\sum_j g_j$. For energy measurement alone instead sum $\max(p_j,q_j)/2$.
* For fully resolved number measurements compute the classical affinity $U=\sum_{\bf k}\sqrt{P_A({\bf k})P_B({\bf k})}$. Each level contributes a binomial series with shape $h=n^2/2$, term ratio $|a_n b_n|(k+h)/(k+1)$ and prefactor $[(1-|a_n|^2)(1-|b_n|^2)]^{h/2}$. This follows by multiplying the independent single-oscillator pair series. A geometric bound controls each remaining sum. Replacing the two states by coherent vectors of square roots of these probabilities gives an **upper bound** on number-only success, since measuring those vectors in the number basis recovers the classical probabilities.

Independent free propagation multiplies $g_j$ by $e^{2ij(\eta_A-\eta_B)}$. Only the unaveraged coherent sum can depend on those clock choices among the four tests. The script verifies this transformation and the three invariances for two unequal shifts. It also checks two sign superpositions with equal number probabilities. Phase averaging erases their distinction across different energies, while two orthogonal combinations inside one energy block stay perfectly distinguishable. This explains why a clock-independent test can outperform every number-only measurement. These are ideal measurement limits on a finite model field.
