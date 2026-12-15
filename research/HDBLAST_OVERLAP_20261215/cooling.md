# The visible fraction from an empty start with inverse reactions

[Study guide](README.md) · [Thermal equation](first.md) · [First 0.01 e-fold](initial_bound.md) · [Exact tests](cooling.py) · [Independent audit](cooling_check.py)

**A self-heating rate model with no initial particles or radiation can still have a long delay before 99% of the nonhidden energy becomes visible.** At a fractional mass spread of $10^{-4}$ we exclude that threshold through a scale factor of **113**. The bath temperature changes with the energy it receives and returns. No fixed upper limit on the time resolution of a collision is imposed here.

This result uses the shared-channel choice of [the initial-value model](first.md), including $\eta=10^{-4}$, the positive energy kernel of [the warm construction](warm.md), the common production shell, no anomalous pair coherence at production, split free kinetic stress, $T=t_c V^{1/4}/a$, and initially empty particle and visible sectors. Use either the continuum in momentum or a finite cutoff $y_{\max}$ at least as large as the reported scale factor. The [existence and convergence proof](solution.md) gives the regular nonnegative evolution of this rate model and verifies energy conservation. The estimates are uniform in the upper cutoff under this condition.

The treatment of the bath as equilibrated is imposed from the start. The proof concerns the amount of energy, not the existence of that equilibrium. A nonthermal scattering bath, a finite production duration or additional contributions to the stress could give different results.

## 1. How much energy can inverse reactions take back?

Write $c=aT=t_c V^{1/4}$ for the comoving temperature parameter. At $n_*=\log a_*=0.01$ the [initial estimate](initial_bound.md) gives $V(n_*)>6\times10^{-8}$. We will show that $c$ cannot subsequently fall through a smaller positive value $c_0$. Choose two levels $c_1>c_0$ using the table below. Even the higher level satisfies $(c_1/0.53)^4<6\times10^{-8}$.

Suppose that a first crossing of $c_0$ occurs after $n_*$. Start at the **last** crossing of $c_1$ before that event. On the intervening interval $c\le c_1$. No monotonicity is needed. Use $m_-=\mu(1-\Delta_{\max}/2)$ in the chosen spread range. The power matrix $\mathcal W$ is positive semidefinite for this generator. Thus only the gain term in the heavy gas can remove energy from the bath in the lower estimate for $V'$. By $q\ge20/a^2$, $h_j\gamma_j=\eta\mu^2 r_j^2$ and the Fermi occupation bound, the [radiation equation](initial_bound.md) gives
$$
 -V'(n)\le 0.00138\, a^3 \int_0^\infty y^2
 \exp\!\left[-\frac{\sqrt{(\kappa y/2)^2+(a m_-)^2}}{c_1}\right]dy .
$$
The factor $0.00138$ bounds $2\kappa^3\eta\mu^2\langle r^2\rangle/(20\beta g)$ where the mean runs over the grid. The momentum integral extends the original cutoff only in a positive upper bound.

Integrate in $dn=da/a$. The integral increases if we extend it to the entire positive quadrant. With $x=\kappa y/(2c_1)$ and $z=a m_-/c_1$, polar coordinates give a maximum possible loss
$$
 L=0.00138\,\frac{8 c_1^6}{\kappa^3m_-^3}
 \underbrace{\int_0^\infty r^5 e^{-r}dr}_{120}
 \underbrace{\int_0^{\pi/2}\sin^2\theta\cos^2\theta\,d\theta}_{\pi/16}.
$$
The required loss would be $(c_1^4-c_0^4)/t_c^4$. It exceeds $L$ in each row, a contradiction. The gain estimate falls as the sixth power of the upper temperature level while the required energy loss at a fixed ratio falls only as its fourth power.

| Maximum spread | $c_1$ | $c_0$ | Loss below | Required loss above |
|---:|---:|---:|---:|---:|
| 0.1 | 0.0050 | 0.00375 | $4.746\times10^{-9}$ | $4.987\times10^{-9}$ |
| 0.0001 | 0.0054 | 0.0041 | $6.458\times10^{-9}$ | $6.627\times10^{-9}$ |

It follows that $T>c_0/a$ for the rest of each solution. The levels were selected for the proof. They are neither equilibrium measurements nor predicted cooling curves.

## 2. A transfer estimate for the actual thermal generator

The [warm rate inequality](warm.md) can be sharpened. With $x=h/(2T)$, the mixing angle used there has
$$
 |\alpha'(h)|=\frac{1}{4T\cosh x}=\frac{x}{2h\cosh x}\le\frac1{2h}.
$$
The two contributions to the squared angular spread therefore sum to at most $\sigma^2/(2m_-^2)$ with $\sigma=\|Qhv\|$. This bounds the absolute projected dissipative rate by $G\sigma/(\sqrt2\,m_-)$. For the real shared-channel seed the coherent correction is purely imaginary and antisymmetric under transposition. Its eigenvalues occur in opposite pairs. Its operator norm is at most its Frobenius norm divided by $\sqrt2$. Thus its projected commutator costs at most $G\sigma/(8T)$. The free commutator contributes at most $\sigma$.

On $a_*\le a\le A$, combine these estimates with $G\le54\eta\mu(1+\Delta_{\max}/2)$ to bound the absolute projected rate per block, before projector rotation, by $(1+B(A)/5)\sigma/(gq)$ per unit $\log a$, where
$$
 B(A)=5\cdot54\eta\mu(1+\Delta_{\max}/2)
 \left(\frac{0.708}{m_-}+\frac{A}{8c_0}\right).
$$
This number bounds a transfer rate in the units used in [the split-energy argument](split.md). It need not equal any physical window duration multiplied by a width.

On $1\le a\le a_*$ the instantaneous estimate is singular at the start. The [integrated collision allowance](initial_bound.md) is below $2.4\times10^{-6}$ per tracked shell $y\ge1$. Including projector rotation through the entire history adds at most $3\log[(2+\Delta)/(2-\Delta)]/4$ by the [moving direction bound](../HDBLAST_MIXING_BOUND_20261215/rotation.md). Their sum fits inside $e_\Delta$ in the split proof, which already reserves 0.006 plus at least $9(R-1)/4$ with $R=(2+\Delta)/(2-\Delta)$. This applies on each side of production. Free dispersion remains in the rate estimate on the whole interval. The singular initial point does not require a finite instantaneous cap.

## 3. Transferring the expansion proof

The actual normal jump gives $T^+=(1-s)T^-+s(N-T^-)$, where $T^\pm$ here denote occupation traces. If $T^-\le3+d_0$, this implies $T^+\ge s(157-d_0)\ge g_*(s)$ with the injection function in [the split proof](split.md). That proof can therefore use the same lower budgets here without assuming a particular joint production covariance. The energy weight of the jump is unchanged.

* For the wider grids $B(30)<1$. The three all-shell tests apply as written.
* For the narrower grids $B(16)<16$, so all refill, injection and early crossing checks through 16 hold. For any later endpoint $A$ use $k=1+B(A)/5$ throughout the subsequent loss estimates, including an overestimate on the earlier part. Those integrals are linear in $k$ and require no $B\le16$ after 16. The initial budget depends only on the smaller interval. The momentum, mass and expansion feedback tests are then monotone in the requested endpoint.

| Spread | 99% excluded through | Upper rate parameter used, rounded up |
|---:|---:|---:|
| $10^{-1}$ | 12 | 1 |
| $10^{-2}$ | 19 | 1 |
| $10^{-3}$ | 30 | 1 |
| $10^{-4}$ | 113 | 0.950 |
| $10^{-5}$ | 221 | 1.839 |
| $10^{-6}$ | 409 | 3.387 |
| $10^{-8}$ | 1,648 | 13.586 |
| $10^{-10}$ | 11,554 | 95.134 |
| $10^{-12}$ | 74,175 | 610.637 |

The tests use the unrounded expression in the six narrow rows. The numbers are sufficient exclusions, not expected crossing times. A large rate parameter weakens this proof at very late times. The narrow rows include checks at the next integer, which fails the selected sufficient inequalities. The wide rows test the original deadlines only.

Run **python3 -I -B cooling.py** and **python3 -I -B cooling_check.py**. The estimates do not derive a higher-dimensional source, establish a measured temperature, or test the model against observations.
