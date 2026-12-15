# Keeping the phase through 64 zero crossings

[Study guide](README.md) · [128 turn states](dirac.csv) · [Solver](dirac.py) · [Moment bounds](proof.md) · [High-momentum tail](uv.md)

**The comoving particle count can fall even if no particles decay.** We followed stable Dirac fields through 64 passages of the scalar through its minimum. In two freely expanding backgrounds the count fell on 21 and 25 of the 63 intervals between successive turning points. Erasing the relative phase at each turn removed all these decreases. This comparison uses the same transition probabilities in both calculations.

A later passage can undo part of an earlier excitation. The [one-species test with decay](../HDBLAST_CROSSING_20261215/return.md) used different couplings and found little surviving occupation at the second zero. Its result and the decreases here can coexist.

## A prescribed scalar trajectory

Take the smallest and largest first-crossing speed $U_*$ in the 40 histories with prior drag 0.30 in [the earlier table](../HDBLAST_CROSSING_20261215/crossings.csv). Both have pulse label 0-16384. The smaller speed has stretch 8 and initial charge parameter $1/3$. The larger has stretch 1 and parameter 0.60. The [weak coupling example](../HDBLAST_CROSSING_20261215/cap.md) uses $g=5.1\times10^{-7}$ and $N=160$ identical Dirac species with $h=\sqrt{8\pi g/N}$ and no bare mass. The prescribed scalar feels Hubble damping alone. There is no decay, scattering, plasma or backreaction.

Measure proper time in units of the inverse scalar mass, $\sigma=m_\phi(t-t_*)$, and write $M$ for the reduced Planck mass. The first zero has $S=\Phi/(\sqrt6M)=0$, $U=U_*>0$, $a=1$ and hidden density $w$ in units of $3M^2m_\phi^2$. With primes denoting derivatives in $\sigma$, evolve

$$
 S'=U,\qquad U'=-S-3yU,\qquad a'=ya,\qquad y^2=S^2+U^2+w/a^4 .
$$

At zero $j$ define $K_j=\sqrt{\mu |U_j|}$, $\mu=h\sqrt6M/m_\phi$, and $b_j=a_j K_j/K_1$. The comoving momentum in units of $m_\phi K_1$ is $k$. In units of the local formation momentum the physical momentum at that zero is $\kappa=k/b_j$. We keep $k$ fixed during evolution. $K_j$ falls from 14.61–14.73 to about 2.10 by passage 64. The assumption of a short linear sweep becomes less accurate at late passages.

## Three treatments of the same sequence

For each helicity, rescale the spinor by $a^{3/2}$. With $\sigma_x,\sigma_z$ denoting Pauli matrices, solve

$$
 i\psi'=(\mu S\,\sigma_z + kK_1\sigma_x/a)\psi .
$$

The mass is signed. At $\sigma=-12/K_1$ prepare the negative-energy state in the twice-rotated basis $B_2$ of [the first-passage study](../HDBLAST_CROSSING_20261215/mode.md). Both starting times are after the end of sustained acceleration. Evaluate the positive-state probability $n_j(k)$ at the first $U=0$ after each zero $j$. Use $B_2$ again, taking the mass, momentum and derivatives in the time units above. The interval for step one starts at preparation. Subsequent steps run from turn to turn.

1. **Coherent.** Propagate the spinor continuously. The projections at turns are diagnostics and leave the spinor intact.
2. **Dephased.** Compute the negative-to-positive transition probability $P_j$ for each interval using its full unitary propagator in the two endpoint bases. Set the off-diagonal elements of the density matrix to zero at each turn. Unitarity then gives $\bar n_j=P_j+(1-2P_j)\bar n_{j-1}$ starting from $\bar n_0=0$. This is also the mean for independent uniform relative phases at the turns.
3. **Gaussian.** Use the same dephased recurrence with $P_j$ replaced by $G_j=\exp(-\pi\kappa^2)$. This tests the local linear sweep approximation separately from phase erasure. For background on the single passage and phase dependence see [Greene and Kofman](https://arxiv.org/abs/hep-ph/0003018).

Normalize comoving number and momentum by the corresponding first Gaussian integrals. For each prescription the reported moments are

$$
 J_j=4\pi\int_0^8 k^2 n_j(k)\,dk,\qquad
 L_j=2\pi^2\int_0^8 k^3 n_j(k)\,dk.
$$

These are finite-band diagnostics. The table gives $J_j$.

| Initial speed | Turn | Coherent | Dephased | Gaussian |
|---|---:|---:|---:|---:|
| Smaller | 2 | 1.7309 | 1.5356 | 1.5335 |
| Smaller | 16 | 7.3768 | 8.6593 | 8.5643 |
| Smaller | 64 | 29.0233 | 27.0485 | 25.6589 |
| Larger | 2 | 1.3327 | 1.5379 | 1.5359 |
| Larger | 16 | 6.5665 | 8.7094 | 8.6143 |
| Larger | 64 | 26.0691 | 27.2445 | 25.8479 |

The coherent count ranges from 24.6% below to 20.5% above the dephased count across all turns. In the faster history at turn 16 the sampled peak of $k^2 n_j$ shifts from $k=1.322$ dephased to $k=1.590$ coherent. Momentum $L_j$ falls 14 and 16 times in the coherent runs and never in the dephased runs. Changing the final projection to $B_0$ or $B_1$ while keeping the initial state fixed gives the same number of decreases in $J_j$ and 14 and 15 decreases in $L_j$. These results warn against assuming monotone momentum addition. They concern particles defined at finite times on two trajectories.

## A pointwise test and an integrated test

Let $D_j=[n_j-n_{j-1}]_+$ with $n_0=0$. For the actual interval propagator $T_j$ in endpoint coordinates and positive projector $\Pi$, the eigenvalues of $T_j^\dagger\Pi T_j-\Pi$ are $\pm\sqrt{P_j}$. This follows from zero trace and determinant $-P_j$. Thus $D_j\le\sqrt{P_j}$ for any normalized incoming spinor. Substituting a model probability changes the bound.

For example, in the slower history at turn 64 and $k=2.1328125$ we obtain

$$
 \sqrt{G_{64}}=0.141818 < D_{64}=0.151445 < \sqrt{P_{64}}=0.151532
$$

to six decimals. This is a sampled counterexample to applying the Gaussian pointwise bound directly to the continuous spinor evolution. The momentum was selected after the scan to show the largest sampled excess for this history.

For the [integrated test](proof.md), the columns **I2** and **I4** use

$$
 I_{\ell,j}=
 \frac{\int_0^{8/b_j}\kappa^\ell D_j(b_j\kappa)\,d\kappa}
 {\int_0^\infty\kappa^\ell e^{-\pi\kappa^2/2}\,d\kappa}.
$$

Over all 128 turns $I_{2,j}<0.356$ and $I_{4,j}<0.238$. Normalizing the **first** passage to $\exp(-\pi\kappa^2)$ instead multiplies the ratios by $2^{(\ell+1)/2}$. At that passage the largest resulting ratios are 1.00072 and 1.00168 rounded upward. The positive part is taken before integration. Negative changes do not cancel positive ones in this test. The local upper integration limit stays above 4.17. The [high-momentum analysis](uv.md) bounds the omitted tail for these probes. Continuous production between turns and the absence of feedback preclude using these numbers as a proof for the kinetic model.

## Energy cost and verification

In the units above a particle's energy divided by $m_\phi K_1$ is $\omega=\sqrt{(k/a)^2+(\mu S/K_1)^2}$. Counting four states per Dirac field gives the diagnostic

$$
 \frac{\rho_{\rm probe}}{\rho_{\phi,\rm free}}=
 \frac{8g U_*^2}{\pi^2 a^3(S^2+U^2)}
 \,4\pi\int_0^8 k^2 n_j(k)\,\omega\,dk.
$$

It stays below 5.27 parts per million at the sampled turns. The background pays no energy to the probe. This estimate omits coherent terms and vacuum renormalization. A small energy ratio alone gives no guarantee that phase errors from neglecting feedback are small.

Run `python3 -I -B dirac.py` here to check the saved table, or add `--write` to regenerate it. The solver uses NumPy and SciPy. The main evolution combines a DOP853 background with the [fourth-order unitary substeps](../HDBLAST_CROSSING_20261215/mode.md) applied in the original spinor basis. On each interval the step times an upper bound on the instantaneous frequency is at most 0.30. The bound uses the initial values of $S^2+U^2$ and $1/a$, both nonincreasing.

* Halving the phase limit and tightening the background tolerance changed probabilities by less than $4.2\times10^{-7}$ on every eighth grid point. A direct DOP853 integration using polar scalar coordinates at $k=0.5,1,\ldots,4$ agreed within $3.5\times10^{-7}$. The replay checks norm, Pauli limits, the projector inequality and alternating zero-mode occupation.
* Simpson integration uses 4,097 points on $[0,8]$. Doubling the spacing changed the principal $J_j,L_j$ moments by less than $4\times10^{-10}$. Cutting off at 6 changed them by less than $5\times10^{-6}$. These comparisons use $B_2$ for the coherent and dephased cases.
* Positive parts produce corners. We interpolate the smooth signed changes using Fourier resampling of an even reflection with 16 times as many intervals, then clip and integrate. Reducing this factor to eight changed either ratio by less than $3.0\times10^{-6}$. Doubling the original grid spacing at fixed final spacing changed them by less than $2\times10^{-12}$. A cutoff of 6 changed them by less than $2\times10^{-9}$. These are refinement differences, without a rigorous error bound.

In [dirac.csv](dirac.csv), **sigma** and **a** refer to the turn, **K** and **width** to $K_j,b_j$ at the immediately preceding zero. **k_peak** locates the sampled maximum of $k^2n_j$, **occ** gives coherent occupations at four indicated momenta, and **k_test** tracks the momentum selected by the largest excess over $\sqrt{G_j}$ in each history. **change** is the signed difference at that momentum. **sqrt_actual** and **sqrt_gaussian** compare the two square roots there.
