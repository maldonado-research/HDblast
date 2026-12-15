# Do the expansion limits survive when the decay channels rotate?

Ricardo Maldonado · HDblast · 15 December 2026 · GitHub addendum to the [expansion study](README.md) in [Zenodo 25229469](https://doi.org/10.5281/zenodo.25229469) · [Checks](rotation.py)

**Yes for a specific model of time dilation.** A relativistic particle decays more slowly in the cosmological frame. If its mass differs slightly from its neighbours, this slowing affects the different species unequally. As their momenta redshift, the combinations that feed visible matter can change. All nine [lower limits](limits.csv) on the expansion required for 99% visible energy survive the rotation derived below.

The crucial assumption is that amplitudes within each block remain fully coherent in a common channel. Measuring which species decayed, even indirectly through distinguishable daughter energies, could change the conclusion. This is a test of how sensitive the earlier calculation is to one approximation. It supplies no observational evidence for the proposed origin of the universe.

## 1. Which combination decays?

Keep the [original setup and notation](README.md), including the common kinetic stress, signed shell map, Pauli condition $0\preceq F\preceq I$, mass grid $r_j$, dispersion $h_j=\sqrt{p^2+\mu^2r_j^2}$ in units of the field mass $m$, and $n=\log a$. Momentum in the same units redshifts as $p\propto e^{-n}$. Replace the fixed direction within each block by the normalized real vector

$$
 v_j=\frac{\sqrt{r_j}(r_j/h_j)^\alpha}{\sqrt{\sum_k r_k(r_k/h_k)^{2\alpha}}}.
$$

The exponent is constant. Zero gives the fixed direction. For $\alpha=1/2$, a rest width $\eta m\mu r_j$ times the inverse Lorentz factor $\mu r_j/h_j$ gives the diagonal lab width $\Gamma_j=\eta m\mu^2 r_j^2/h_j$. The rank-one matrix $\Gamma_{ij}=\sqrt{\Gamma_i\Gamma_j}$ has that diagonal and direction $v$. The coefficient of $vv^\dagger$ must equal $\sum_j\Gamma_j$. This choice saturates the positive matrix bound on the off-diagonal elements. Individual rates alone do not fix those elements.

Write $P$ for the sum of the three projectors and $Q=I-P$. Assume visible reactions affect the heavy gas directly only in the instantaneous coupled subspace, in the sense that the projected collision trace vanishes. Then between crossings

$$
 d=\mathrm{tr}(QF),\qquad d'=-i\,\mathrm{tr}(Q[h,F])/(gq)+\mathrm{tr}(Q'F).
$$

The additional term counts the change of the subspace itself. It does not measure heat. At a jump the projector is continuous, so the signed jump identity holds exactly as before.

## 2. Two bounds on the moving direction

Let $R=(2+\Delta)/(2-\Delta)$ be the extreme mass ratio. For $\alpha\ge0$ the new weights $v_j^2$ divided by the original $r_j/b$ are at most $R^{2\alpha}$. In fact $r/h$ increases with $r$ and its maximum to minimum ratio is at most $R$. Normalization divides out the weighted average of its power. For any observable on the grid, compare the weighted squared deviations from its **old** mean. Minimizing over the new center proves

$$
 \mathrm{Var}_{\rm new}\le R^{2\alpha}\mathrm{Var}_{\rm old}.
$$

Consequently the two dispersion bounds of the expansion study hold if $\rho^2\ge(54/156)R^{2\alpha}$. Use $\rho=0.62$ for $\Delta\le0.1$ and $0\le\alpha\le1/2$. For $\Delta\le10^{-4}$ one can retain $\rho=0.59$ even for $0\le\alpha\le1$.

Next let $u_j=p^2/h_j^2$. Normalizing the derivative gives $v_j'=\alpha v_j(u_j-\sum v_k^2 u_k)$. Thus $\|v'\|\le\alpha(\max u_j-\min u_j)/2$ by the variance bound for a bounded variable. Since $v^\dagger v'=0$, the derivative of a single projector has the two possible nonzero eigenvalues $\pm\|v'\|$. The Pauli condition bounds the absolute trace against $F$ by $\|v'\|$ per block. There is no factor of two.

For any positive comoving momentum, $u_j=-d\log h_j/dn$. Integrate the range of $u_j$ over the whole redshift trajectory. At infinite momentum $h_{\max}/h_{\min}\to1$ and at zero momentum it tends to $R$. Therefore the drift across all three blocks on **any** segment satisfies

$$
 \int |\mathrm{tr}(Q'F)|\,dn\le\frac{3\alpha}{2}\log R\le\frac{3\alpha}{2}(R-1).
$$

This controls any initial boost or expansion duration. For $\alpha=1/2$ and $\Delta=10^{-4}$ the upper bound is below $0.000076$ in summed occupation units for one momentum cell per spin and charge.

One can also combine the two effects exactly at each instant. In one block the Hermitian operator $Q'-i[Q,h]/(gq)$ has only off-diagonal terms between $v$ and the orthogonal vector $-v'-iQhv/(gq)$. Since $v$ and $h$ are real, its two possible nonzero eigenvalues are

$$
 \pm\sqrt{\|v'\|^2+\sigma_b^2/(gq)^2}.
$$

The positive eigenvalue is the largest possible increase of the projected count per e-fold over all instantaneous $0\preceq F\preceq I$ in this block. A single evolving state need not attain the maximum at successive times. The additive estimates below keep the integrals simple.

## 3. Retesting the integer limits

For $\Delta=0.1,0.01,0.001$ with $0\le\alpha\le1/2$, apply the original capacity bound with $\rho=0.62$. Charge the full integrated drift to every crossed shell. For a final scale factor $A$, a conservative upper bound on cumulative loss is

$$
 0.00515\Delta(3A^5-5A^3+2)
 +\frac{2(A^3-1)}{3N\,(1.477)}\,\frac34(R-1).
$$

At $A=12,19,30$ respectively this gives less than 380.39, 380.94 and 374.80. The required loss exceeds 384.

For the six smaller spreads and $0\le\alpha\le1$, set $\epsilon=0.000151$. The drift is below $\epsilon$ before crossing and also below $\epsilon$ afterwards. In addition, allow an additive residual $Z$ on the right of the projected equation, under the original energy and shell assumptions. This can include a projected collision term. Require the integrated positive part before crossing to be at most 0.60 on each shell $1\le y\le16$. Require the integrated negative part after crossing up to the stated $A$ to be at most the last column. The residual can be zero.

| Spread | Excluded through $A$ | Extra allowable loss $M$ per shell |
|---|---:|---:|
| $10^{-4}$ | 91 | 0.26 |
| $10^{-5}$ | 197 | 0.04 |
| $10^{-6}$ | 424 | 0.085 |
| $10^{-8}$ | 3,861 | 0.41 |
| $10^{-10}$ | 83,203 | 0.41 |
| $10^{-12}$ | 1,792,561 | 0.41 |

These are traces summed across 157 combinations for one cell per spin and charge. For example, an additional Hermitian phase Hamiltonian $B$ in units of $m$ contributes at most $\|QBP\|_* /(gq)$ per e-fold, where the star denotes the sum of singular values. To see this, decompose $QBP$ into singular pairs. For each pair of orthonormal left and right vectors, twice the magnitude of the corresponding off-diagonal element of $F$ is at most one. Sum this estimate in the commutator. This argument requires a separate accounting for any changes in stress or source law.

To check the margins, use the following steps from [the original proof](README.md).

* Before crossing add $(0.60+\epsilon)/160$ to the incoming occupation estimate. The result stays below 0.025, so $J(16)<111$ still follows.
* The phase space measure of all tracked shells is at most $C=2(16^3-1)/(3N\cdot1.477)$. Through 16 the baseline mass bound $5013\cdot10^{-4}(16^2-1)$ plus $C(0.60+\epsilon)$ is below 165.2. The early exclusion and the initial count above 400 at 16 survive.
* For later times the available loss before the tracked count reaches 400 is strictly greater than $2(157/160)(399-111)-400=165.2$. Subtract $C(M+\epsilon)$ from this budget. For the first three rows compare the result with the original momentum bound. For the last three compare with $66840\Delta A^{3/2}$ up to first contact. Each upper bound stays below the reduced budget, excluding the target throughout. For the first contact argument assume continuity of the integrated count after 16.

Run **python3 -I -B bound.py**, **python3 -I -B audit.py** and **python3 -I -B rotation.py** in this directory. The last script uses rational arithmetic to verify the nine inequalities. Separate floating-point integrations of the vector speed check the size of the arc in both block sizes. At spread $10^{-4}$ the estimated arc for block size 53 and exponent 1/2 is about $1.47\times10^{-5}$, below the one-block bound $2.51\times10^{-5}$.

This AI-assisted supplement has not received external peer review. Its assumptions do not establish that a realistic plasma preserves coherence, that the collision residual lies within these margins, or that the common stress and production jump are accurate. Those require a microscopic model.
