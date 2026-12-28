# Can relative phases identify the source without an absolute clock?

[Decision limits](limits.csv) · [Frozen tests](witness.csv) · [Independent Fourier calculation](phase_verify.md) · [Number and energy distributions](counts.md)

**Yes, weakly in these examples.** At the lower shared threshold a coherent measurement limited to the first 64 levels beats the upper bound for counting all standing waves. At the original threshold the gain is tiny. These are global ideal limits on a single copy of a simulated field.

## Four measurement classes

Use the reference 320 cells and 512 levels. At $R=4$ compare the outgoing states of A and B with equal prior probabilities and a common receiver. Only the conformal quantum field is accessible. Both states are conditioned on their respective mean geometries. They are pure in this calculation. There is no measurement on the shells or any additional species. A common standing-wave basis is identified by the same radius, phase-space variables and free Hamiltonian.

| $r$ | Energy optimum | All occupation counts, ceiling | Coherent, no clock | Coherent, phase aligned |
|---|---:|---:|---:|---:|
| 1 | 50.0113% | 50.0808% | 50.0839% | 50.1207% |
| Lower match | 51.6542% | 57.5691% | 59.3438% | 59.8037% |
| 0.91 | 51.8494% | 53.5880% | 54.7156% | 58.3028% |
| Upper match | 51.3364% | 53.0157% | 53.6661% | 54.9409% |

The ceilings round up. The two right columns are optima over different measurements. The last column assumes a known reference for all phases at $R=4$. The penultimate allows arbitrary measurements commuting with the free conformal energy $H_0$. Unknown free evolution cannot change its result. It can still use coherences between configurations of equal energy. Dephasing **each oscillator separately** destroys that information. The occupation ceiling applies to processing counts in the given free basis with no coherent preprocessing.

## Calculation

For each real oscillator the evolved ratio $z=b/a$ obeys the [oscillator equations](../HDBLAST_SURFACE_FIELD_20261228/feedback.md). The state in the incoming convention is proportional to $\exp(\bar z c^{\dagger 2}/2)|0\rangle$, with normalization $(1-|z|^2)^{1/4}$. The occupation is $|z|^2/(1-|z|^2)$. Since the last interval is free, [phases.py](phases.py) undoes the free rotation by multiplying the final ratio by $\exp(-2in\int_4^{R_{\rm end}} d\eta)$ with $d\eta=d\tau/R$. The integral uses the emitter time and a spline for $(d\tau/du)/R$. Every accepted trajectory is checked for a final shutoff below 4. The simulation ends slightly beyond that radius. Altering that free rotation independently for the two sources affects only the phase-aligned optimum.

For ratios $a_n,b_n$ of the two states, write $a_j^{\rm block}=\Pi_{2j}|A\rangle$, $b_j^{\rm block}=\Pi_{2j}|B\rangle$, where $\Pi_e$ projects on conformal excitation energy $e$. Let $g_j$ be their inner product and $p_j,q_j$ their squared norms. Multiplying the paired-oscillator series with degeneracies $n^2$ gives

$$
G_{ab}(w)=\sum_{j\ge0}g_j w^j
=\prod_n\left[\frac{\sqrt{(1-|a_n|^2)(1-|b_n|^2)}}{1-a_n\bar b_n w^n}\right]^{n^2/2}.
$$

Use the analytic branch from $w=0$. The diagonal products give $p_j,q_j$. The [recursion](decision.py) uses $j g_j=\sum_{\ell=1}^j g_{j-\ell}\sum_{n\mid\ell} n^3(a_n\bar b_n)^{\ell/n}/2$ over retained levels. The $j=2500$ cutoff discards a probability bounded by $e^{-0.02(2501)}G_{aa}(e^{0.02})$ and analogously for B. Both bounds are below $2\times10^{-14}$ across the four grids. This analytic tail control is separate from floating-point error.

For equal priors a measurement with effect $0\le M\le I$ selecting A succeeds with probability $1/2+\operatorname{tr}[M(\rho_A-\rho_B)]/2$. Selecting the positive eigenspace maximizes this, giving the usual Helstrom value $1/2+\|\rho_A-\rho_B\|_1/4$. For a measurement commuting with $H_0$, discard the off-block entries of each state. The two remaining rank-one outer products in block $j$ differ by an operator with trace $p_j-q_j$ and two-dimensional determinant $|g_j|^2-p_jq_j\le0$. Hence

$$
 P_{\rm block}=\frac12+\frac14\sum_j\sqrt{(p_j+q_j)^2-4|g_j|^2},\qquad
 P_{\rm energy}=\frac12+\frac14\sum_j |p_j-q_j|.
$$

Without the energy restriction the whole state is one block, so $P_{\rm pure}=(1+\sqrt{1-|G_{ab}(1)|^2})/2$. For resolved counts replace the two vectors by square roots of their number probabilities. A number measurement reproduces those probabilities, so the unrestricted value for these replacement vectors bounds all count decisions. This is the [affinity bound](counts.md). Numerically compute $\log |G_{ab}(1)|^2$ as

$$
 -\tfrac12\sum_n n^2\log\left(1+\frac{|a_n-b_n|^2}{(1-|a_n|^2)(1-|b_n|^2)}\right).
$$

Replacing each ratio by its modulus gives the count ceiling. The bound does not include information from other fields.

## A specific measurement held fixed

Ignore all levels above $m$. The retained state remains pure before averaging because the mean-field calculation factorizes across levels. From the reference grid form $D_j=|a_j^{\rm block}\rangle\langle a_j^{\rm block}|-|b_j^{\rm block}\rangle\langle b_j^{\rm block}|$ on those levels. In the span of these two vectors let $P_j$ be its projector. Use the signed observable

$$
 S_j=\frac{2D_j-(p_j-q_j)P_j}{\sqrt{(p_j+q_j)^2-4|g_j|^2}} .
$$

Its two nonzero eigenvalues are $+1,-1$. Outside the span it is zero. Guess A with effect $(I+S_j)/2$. For nearly dependent or tiny blocks with $p_jq_j-|g_j|^2\le10^{-8}(p_j+q_j)^2$ or $p_j+q_j\le10^{-14}$, use $\operatorname{sign}(p_j-q_j)I$ instead. Above the energy cutoff use a fair coin. The [code](witness.py) computes each new state's projection from its two overlaps and the inverse reference Gram matrix. The reference observable stays fixed within each threshold comparison while the probe states change.

At the lower match $m=64$ gives 58.6720% on the reference grid and 58.6731% at 640 cells. Across temporal, spatial and level controls the advantage over the all-level counting ceiling exceeds 1.10 percentage points. For $m=128$ it exceeds 1.70 points. The 32-level test fails to clear the ceiling. The sizes and receiver choices were explored using the simulations. These are numerical stability checks, with common model assumptions throughout. They do not determine the lowest feasible number of levels, robustness to receiver uncertainty or the complexity of implementing the requisite many-mode projections.

The discriminator uses no external clock but relies on coherence within fixed-energy subspaces. Equality of the energy probabilities alone would not guarantee equal phases. An identical energy-preserving unitary applied to both outputs preserves the optimal block trace distance. It need not preserve the performance of the fixed measurement. Interactions, tracing out degrees of freedom or an uncertain clock **during** excitation could change the comparison.
