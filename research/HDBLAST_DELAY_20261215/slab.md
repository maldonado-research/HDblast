# Does the shared-boson effect survive a larger box?

[Study guide](README.md) · [Two selected modes](volume.md) · [Lattice calculation](slab.py) · [Interference example](overlap.md)

Keeping only two discrete momentum points as the box grows would suppress the coupling by construction. Instead, hold an entire three-dimensional region of momenta fixed. The bound on total emission then stays finite. The change in count probabilities caused by sharing bosons still goes to zero for **three fixed incoming plane-wave donors, a fixed duration and the stated vertex budget**. This limit is dilute. It leaves the finite-density question open.

## Fixing the accepted modes

Take the [same rescaled momenta and expansion interval](volume.md). Put $d=1/98$, $\mathbf q_A=7d\hat z$, $\mathbf q_B=-7d\hat z$. Let the comoving side of the cubic box be $2\pi m/d$ for positive integer $m$. Write $V_m$ for its volume. The comoving lattice pitch is $h=d/m$. Retain all boson momenta in
$$
 \mathcal R=\{\mathbf k: 23d\le k=|\mathbf k|\le25d,\quad |k_z|\le d\}.
$$
This is an illustrative acceptance, fixed across boxes, with radial half-width about the inverse conformal duration. It is not an energy-conserving delta function. The two families' fermion longitudinal momenta lie in $[6d,8d]$ and $[-8d,-6d]$. Thus fermion labels remain disjoint and every retained boson can be shared. Couplings to modes outside the acceptance are set to zero. This defines a truncated Hamiltonian. An unrestricted source followed by a detector cut would be different.

## Total coupling and probability budgets

For each donor $j$, the squared norm of its vector of retained coefficients is bounded by $|Y_j|^2 B_m$, where
$$
 B_m=\frac1{V_m}\sum_{\mathbf k\in\mathcal R}\frac1{2k}
 \longrightarrow B=\int_{\mathcal R}\frac{d^3 k}{2k(2\pi)^3}
 =\frac{d^2}{2\pi^2}.
$$
Indeed $d^3 k=2\pi k\,dk\,dk_z$ after azimuthal integration. With $\sum_j |Y_j|\le1$ and $U<98.064$, the limsup of the integrated area is below $0.225227$. As before, [the ordered product bound](volume.md) gives
$$
 \limsup_{m\to\infty}\mathbb E N_{\rm pairs}<0.104056,\qquad
 \limsup_{m\to\infty}\Pr(N_{\rm pairs}=3)<2.901\times10^{-5}.
$$
The estimates give upper limits. The donor spin overlap, phase oscillations and reverse transfer can lower the actual probabilities. The use of limsup does not presuppose convergence of the evolved states.

There is a direct finite-size check. Center a cube of side $h$ at every included lattice point. Each cube changes radius by at most $a d$, $a=\sqrt3/(2m)$, and longitudinal component by at most $b d$, $b=1/(2m)$. The union contains the region with both half-widths reduced by these margins and lies inside the corresponding enlarged region. The ratio of the center integrand to the local one is between $1-a/23$ and $1+a/23$. Therefore
$$
 (1-a/23)(1-a)(1-b)\le B_m/B\le(1+a/23)(1+a)(1+b).
$$

## Comparing common and independent bosons

Compare two unitary evolutions under the same coefficients. One uses a common boson for both families at each label. The other gives each family its own bosons of the same momenta and energies. The [occupation encoding](capacity.md) maps the two invariant spaces to the same fermion space. Independent bosons give unit factors. Common bosons replace them by $1+\delta n_{{\rm other},i}$, $\delta=\sqrt2-1$. The two evolutions then have the same initial vector and the same measurements of total pair count in this space.

For an A contact the other family has at most one particle. In a block with that occupation fixed, the norm of the Hamiltonian difference is at most $\delta\max_i |g_{ji}|$. For a B contact, at most two A labels can enhance the vector, giving $\delta\sqrt2\max_i|g_{ji}|$. These are exchange norms of the difference of the two coupling vectors, including their reverse terms. The bound on each contact holds on the full invariant space, even though the spectator occupations can change under **other** contacts. The freely evolving phases are included in $g$.

The unit-spinor vertex gives $\max_i |g_{ji}|\le |Y_j|/\sqrt{2(23d)V_m}$. Duhamel's formula bounds the final state-vector difference by the integrated Hamiltonian difference. Total variation of any common count measurement is at most the trace distance, itself at most this vector norm. Thus
$$
 \boxed{d_{\rm TV}(P_{\rm shared},P_{\rm separate})
 \le \frac{(\sqrt2-1)U}{\sqrt{23d\, V_m}}
 <\frac{0.005488}{m^{3/2}} .}
$$
Total variation is the largest absolute difference in probability assigned to an event. This result bounds the effect of sharing on count statistics. It does not identify the complete physical states on two different boson spaces. The difference in mean count is at most three times the displayed bound because the count ranges from zero to three.

| Side multiplier $m$ | Boson momenta | $B_m/B$ | Upper bound on count distance |
|---:|---:|---:|---:|
| 1 | 896 | 1.490393 | 0.005488 |
| 2 | 6,040 | 1.253670 | 0.001941 |
| 4 | 43,536 | 1.128182 | 0.000686 |
| 8 | 327,832 | 1.061646 | 0.000243 |
| 16 | 2,547,756 | 1.031239 | 0.00008575 |
| 32 | 20,074,016 | 1.015631 | 0.00003032 |

[slab.py](slab.py) counts lattice points by integer squared radii, sums the scalar norm budget and checks the inequalities. It does not evolve 20 million interacting modes. The count-distance guarantee follows analytically from the operator comparison. A separate numerical check evolves both Hamiltonians in the 18-state sector for 32 complex drive sequences and tests the operator norm and count-distance bounds at each step.

For a larger supply the same norm argument replaces $\sqrt2$ in the B-contact comparison by the square root of the maximum number of A labels occupied, and conversely for A. If that number scales with volume, the small factor need no longer survive. Many momenta can also share fermions, breaking the encoding. This is why the three-donor result cannot settle the onset of a dense plasma.

## A stronger bound for probabilities

We can improve the vector estimate by tracking the probability of reaching a mode occupied by both families. On the encoded space let $R$ project onto configurations with at least one such mode. Let $H_\lambda=H_{\rm separate}+\lambda D$, with $D=(H_{\rm shared}-H_{\rm separate})/(\sqrt2-1)$ and $0\le\lambda\le\sqrt2-1$. For this section write $h_*=(23d V_m)^{-1/2}$. The preceding norm calculation implies
$$
 \|D\|\le h_*,\quad (I-R)D(I-R)=0,\quad
 \|RH_\lambda(I-R)\|\le(1+\lambda)h_*.
$$
Indeed, every term of $D$ creates or removes a fermion on a label occupied by the other family. A transition from no common occupation to any common occupation must create one of these. Its block of $H_\lambda$ equals $(1+\lambda)RD(I-R)$.

Start with the empty daughters and write $\Psi_\lambda(t)$ for the normalized evolved state. Variation of constants on the $R$ subspace, using the unitary generated there by $RH_\lambda R$, gives $\|R\Psi_\lambda(t)\|\le(1+\lambda)h_*t$. For a count event with projector $M$, propagate the normalized vector $(2M-I)\Psi_\lambda(U)$ backwards to $t$ and call the result $\Phi_\lambda(t)$. Since $M$ commutes with $R$, the same estimate backwards yields $\|R\Phi_\lambda(t)\|\le(1+\lambda)h_*(2U-t)$.

The event probability is one half plus one half the expectation of $2M-I$. Differentiate the propagator in $\lambda$ using Duhamel's formula. The two derivative terms compensate the factor one half. Using $D=RD+(I-R)DR$ gives
$$
 |\partial_\lambda \Pr_\lambda(M)|
 \le \int_0^U|\langle\Phi_\lambda(t),D(t)\Psi_\lambda(t)\rangle|\,dt
 \le 2(1+\lambda)h_*^2 U^2.
$$
Integrating from zero to $\sqrt2-1$ and maximizing over events proves
$$
 \boxed{d_{\rm TV}\le U^2/(23d V_m)<0.00017551/m^3 .}
$$
This stronger **probability** bound uses the empty initial state and commutation of the final measurement with $R$. The table above reports the earlier, more general vector estimate. At $m=32$ this refinement gives a distance below $5.36\times10^{-9}$.

[The finite-density calculation](density.md) changes the scaling by increasing the donor population with volume. It also allows shared fermions. It gives a coefficient at short times, with no extrapolation of that series to the full interval.
