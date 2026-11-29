# Live pressure with two repaired collision laws

The phase-product and additive-$K$ prescriptions replace the opposite-charge spin-one partial wave across the simulated energy range. The gas, three electromagnetic fields and particle trajectories then evolve together. The comparison run uses the original additive spin amplitude with exactly the same incident pulse, birth tags, clock times and trial pairs. All three use the same-charge scattering law, fixed background geometry and prescribed incoming fields of the preceding study. [Field and particle evolution](https://github.com/maldonado-research/HDblast/blob/055e52c081850a9a37f9db82edbe347d88691fe5/research/HDBLAST_VECTOR_PULSE_20261129/live/README.md) · [Two partial-wave prescriptions](https://github.com/maldonado-research/HDblast/tree/055e52c081850a9a37f9db82edbe347d88691fe5/research/HDBLAST_VECTOR_PULSE_20261129/repair)

| At wall time 7.05, 32,768 particles | Additive control | Phase product | Additive $K$ |
|---|---:|---:|---:|
| Directional stress $Q$ | 0.45325 | 0.45147 | 0.45308 |
| Largest eigenpressure / gas energy density | 0.78703 | 0.78535 | 0.78687 |
| 20-cell distance from the matched thermal gas | 0.36310 | 0.35831 | 0.36338 |
| Accepted collisions | 63,382 | 63,678 | 63,525 |
| Fraction of net noncollision directional stress offset by collisions | 32.61% | 32.90% | 32.65% |

Here $Q=(P_{zz}-{\rm tr}P/3)/\rho$ uses the shell frame. In an isotropic gas $Q=0$ and each ultrarelativistic pressure approaches $\rho/3$. The offset fraction uses the signed comoving stress change of every accepted collision and the final gas stress, with zero initial particles. Seven independent collision seeds at the same coarser birth sample gave paired shifts of $+0.00006\pm0.00124$ and $-0.00121\pm0.00102$ in $Q$ for the phase and $K$ runs respectively. The uncertainties are sampling standard errors across those seven paired shifts. Their signs varied across seeds. Both repairs leave a pronounced preferred direction, and the sample gives no clear ordering of their relaxation efficiency. [Matched results](COMPARISON.json) · [Comparison code](compare.py)

## Reconstructing and sampling the angular law

The energy grid stores five complex components of $C=48\pi(a_{\rm new}-a_{\rm additive})/(g^2\beta x)$ at each node for each repair, with $x=\sqrt{s}/M$. The code interpolates $C$ linearly in $\log x$ and retains the baseline pole and full angle-dependent exchange analytically. It squares the corrected spin amplitudes after adding their components. Finite interpolation error is assessed by grid refinement. [Energy coefficients](dress_table.py) · [Angular spin reconstruction](dressed.hpp)

Let $B(z)$ bound the additive differential collision rate $d(v_{\rm M}\sigma)/dz$. Let $b$ bound the Frobenius norm of $C$ for both repairs. Convex interpolation permits using the largest norm at a node. The unpolarized mean square of the dimensionless **correction** alone is at most $x^2 b^2/4$ since every spin-one Wigner function has magnitude at most one. Multiplying by $F=g^4\beta/(64\pi E_1 E_2)$ converts it to a differential rate. For any $\epsilon>0$ a common positive envelope for the corrected differential rate is

$$
(1+\epsilon)B(z) + (1+1/\epsilon) F x^2 b^2/4.
$$

The extra term is uniform in $z$. Its angular integral before the $(1+1/\epsilon)$ factor is bounded by $G_\Delta=g^4 b^2/(32\pi M^2)$ using $s\le4E_1E_2$. The code sets $\epsilon=\sqrt{G_\Delta/G_B}$ where $G_B$ is the certified global additive bound. It uses a Poisson upper rate for the pair, then draws from the analytic mixture of the original angular envelope and the uniform term before accepting with the exact implemented density. All proposed angular and pair acceptance probabilities are checked. The sampler splits its random numbers into a global clock/pair sequence and one local sequence per trial. This keeps clocks and trial pairs matched even after different physical collisions change the particle trajectories. [Envelopes](envelope.hpp) · [Solver assembly](evolve.py)

The table covers $2m\le\sqrt{s}\le256M$. The conservative ceiling $2\max_i E_i/M$ is checked at every collision substep and after every accepted event. It stayed below 100.45 across all 33 nominal runs. The largest relative energy error in a single collision was below $9\times10^{-16}$. The field and gas energy residuals were below $1.4\times10^{-14}$ under the parent normalization. In four additional comparisons covering both prescriptions and two matched seeds, doubling the coefficient-grid density preserved all reported endpoint pressures, thermal distances and per-channel event counts on these particular trajectories. [Grid convergence](REFINEMENT.json) · [Matched-grid calculation](refinement.py)
