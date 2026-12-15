# Why the chain detects two donors

[Overview](README.md) · [Outgoing channels and phases](late.md) · [Level counts](states.md) · [Earlier existence argument](../HDBLAST_SLAB_20261215/source.md)

## Claim and scope

Consider a **single cell**, $K=5$, $L=9.7$, $\delta=1/8$ and either of the two spin settings and scattering choices below. Take any normalized incoming packet from the left, unconverted, in the dressed ground channel with energy support in $I=[4.98,5.02]$. We prove the following for the stated Hamiltonian.

* With zero or one donor the probability of propagation down the internal chain is zero.
* With two donors this probability lies strictly between zero and one. A freely reflected, converted part also has strictly positive probability, for one donor as well as two.
* In the two-donor guided part the mean interaction energy per guided outcome is at most $-0.855$ in the asymptotic comparison dynamics. A sudden removal of that interaction costs energy.

This is a statement for square-integrable packets. It does not guarantee a nonzero amplitude at every single energy or give a uniform numerical floor. The [separate numerical calculation](numerics.md) estimates sizes.

## Set-up

Put $M=4K$, $T=-\partial_x^2/M$, $\chi=\mathbf1_{[0,L]}$, and use the ground-subtracted chain $h$ with band $[49/8,81/8]$, normalized ground state $g$ and $\langle0|g\rangle=\sqrt{w}$, $w=63/64$. In the [rotated occupation basis](../HDBLAST_BAND_20261215/bath.md), the two-donor entries are ordered as unconverted, both converted, two orthogonal single-conversion combinations, and redirected. Thus $N=\operatorname{diag}(0,2,1,1,2)$. The real symmetric $C$ has only the block

$$
C_{\{2,3\},\{0,1\}}=\sqrt2
\begin{pmatrix}1&s\\0&\sqrt{1-s^2}\end{pmatrix}
$$

and its transpose, with zero-based indices and $s=3/4$ (A) or $1/4$ (B). Only $S_{14}=S_{41}=1$ are nonzero in $S$. Let $\ell=0,1$ turn redirection off or on. With one donor $N=\operatorname{diag}(0,1)$, $C$ interchanges the two entries and $S=0$. Set

$$
H_0=T+h-\delta N,\quad W=C(2|0\rangle\langle0|-1)+\ell S,\quad
\mathcal H=H_0+\chi W,\quad D_x=T-\delta N+\chi(-C+\ell S).
$$

Here $|0\rangle$ refers to the chain endpoint. Write $e_a$ for occupation vectors. The two prepared spin branches give equivalent matrices. We use the [channel decomposition](late.md), including its analytic continuations locally across real energies away from thresholds and isolated exceptions. Its construction does not require the incident density to be constant.

## A mode that can propagate

For one donor, the lower eigenvalue of the interior potential of $D_x$ is $-(1+\sqrt{257})/16$. The exterior potential is bounded below by $-1/8$, and $T\ge0$. Thus the bottom of the chain continuum plus any spatial energy is at least

$$
49/8-(1+\sqrt{257})/16 > 5.02 .
$$

The zero-donor channel is uncoupled. With two donors the first Dirichlet sine on the slab, extended by zero, times $(e_0+e_2)/\sqrt2$ gives

$$
-13/4\ \le\ \beta_1=\inf\sigma(D_x)
\ \le\ \frac{\pi^2}{ML^2}-\sqrt2-\frac1{16} < -1.47 .
$$

The lower estimate uses $\|C\|\le2$ and $\|S\|\le1$. This ground level lies below the spatial essential spectrum starting at $-1/4$. The interval $I-\beta_1$ lies strictly inside the chain band. Existence of this route alone would leave the excitation question open.

## A mode that is actually fed

Change the sign of $e_4$ when $\ell=1$, or omit the decoupled fifth entry when $\ell=0$. The off-diagonal spatial potential is now nonpositive on a connected graph. Replacing every component of a ground minimizer by its absolute value cannot raise its energy. For this nonnegative minimizer $y_1$, each active component obeys

$$
(T-\delta n_a-\beta_1)y_{1,a}=\chi\sum_{b\ne a}d_{ab}y_{1,b},\qquad d_{ab}\ge0 .
$$

The inverse on the left has strictly positive exponential kernel. A nonzero component cannot vanish identically in the slab, by the decaying exterior equation and continuity. Connectivity then propagates strict positivity, including at $x=0$. In particular $y_1(0)^\dagger C e_0>0$.

Let $J$ restrict the field to the slab at chain site zero. For $\operatorname{Im}z>0$ take the unit incoming plane solution $p_z=e^{i\sqrt{Mz}x}g\otimes e_0$ with the upper square root. The analytic outgoing field on the slab is the restriction of

$$
\Psi_z=p_z-(\mathcal H-z)^{-1}\chi Wp_z .
$$

Only the compactly supported forcing is acted on by the resolvent. By the resolvent identity this is the same solution as in the [endpoint equation](late.md), obtained by first scattering from $\chi(-C+\ell S)$ and then from $J^*2CJ$. Consider the scalar function

$$
F(z)=\langle y_1,2CJ\Psi_z\rangle_{[0,L]} .
$$

The second argument is linear. At $z=-r$ below all spectra use continuation from above, with $\kappa=\sqrt{Mr}$. The resolvent correction on the slab has norm $O(r^{-1}\kappa^{-1/2})$ since $\|\chi p_z\|\le(2\kappa)^{-1/2}$ and $W$ is bounded. Therefore

$$
\lim_{r\to\infty}\kappa F(-r)
 =2\sqrt{w}\, y_1(0)^\dagger C e_0>0 .
$$

In fact $\kappa e^{-\kappa x}dx$ concentrates at the left edge. So $F$ is not identically zero in the upper half-plane. Its continuation from above across each regular real subinterval can have only isolated zeros, by the identity theorem. The threshold and exceptional energies also have zero measure. The flux factor multiplying $|F(E)|^2$ in the lowest guided mode is strictly positive throughout $I$. Thus **any** normalized incoming energy density of the specified kind gives positive guided probability. This uses the half-line geometry and the particular incident state. Coherent input from both sides would be a different test.

## A competing free exit

Choose an occupation $a$ with $n_a=1$ and $C_{a0}\ne0$. In the free ground component the reflected plane amplitude follows from the outgoing kernel of $H_0$. At $z=-r$ write $\kappa_a=\sqrt{M(r-\delta n_a)}$. The continuation gives

$$
b_a(-r)=-\frac{M}{2\kappa_a}
\int_0^L e^{-\kappa_a x}
\langle g\otimes e_a,W\Psi_{-r}(x)\rangle\,dx .
$$

The first term uses $\langle g,(2|0\rangle\langle0|-1)g\rangle=2w-1$. The error estimate just used, with Cauchy–Schwarz against the second exponential, gives

$$
\lim_{r\to\infty}r b_a(-r)=-\tfrac14(2w-1)C_{a0}\ne0 .
$$

The same local continuation applies to this amplitude. For example the ground spatial field is the reference solution minus the outgoing spatial resolvent applied to the endpoint source. Both have the continuation in [the channel derivation](late.md). The positive velocity factor at physical energies preserves strict positivity of the integrated probability. This proves the upper bound on guided probability, and proves nonzero free conversion even when only one donor is present.

## Consequences

**Filling.** Let $q$ be the initial joint probability of both donors in a classical mixture with the same incident packet in each case. Denote the full-cell guided probability by $P_2$ and its probability-weighted chain gain by $H_2$. The exact means are

$$
P=qP_2,\qquad \langle h\rangle_{\rm out}=q H_2,\qquad
\frac{\langle h\rangle_{\rm out}}P=\frac{H_2}{P_2}\quad(q>0).
$$

Independent filling with probability $p$ gives $q=p^2$. At the same marginal $p$, correlated filling can give any $q$ between $\max(0,2p-1)$ and $p$. Perfect pairing gives a linear dependence. The signal is sensitive to joint occupancy. It need not track the production of daughters, which can occur with one donor. The statement concerns repeated preparations of one cell. A common source acting on several cells may exchange energy between them.

**Cost to separate.** In the normalized outgoing guided component the total energy is at most $5.02$, even if selection shifts its mean. Its chain excitation is at least $49/8$, and $T\ge0$, $\delta N\le1/4$. Hence at every time in this comparison channel

$$
\langle V_\infty\rangle_{\rm guided}
\le 5.02-49/8+1/4=-0.855,\qquad V_\infty=\chi(-C+\ell S).
$$

The exact evolution approaches this channel description with vanishing error. Instantaneously deleting the remaining coupling with the state held fixed adds $-\langle V_\infty\rangle$ to the energy in this branch. An arbitrary separation ending with a free source, the same occupation bounds and the chain entirely in its band requires at least that **0.855 minimum** in net added energy per such isolated guided preparation. This latter statement follows by comparing the minimum possible final free energy $49/8-1/4$ with the initial upper bound. It does not constrain a process that de-excites the chain, borrows energy from other cells, or selects a different subensemble without accounting for its cost. A large energy conditioned on entering the chain is therefore insufficient evidence for freely available heat.
