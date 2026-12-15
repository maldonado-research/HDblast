# How many channels can two fixed couplings reach?

[Study guide](README.md) · [Three-pair example](overlap.md) · [Commutator checks](area.py) · [Geometry and sign checks](walsh.py)

In the selected resonant model, two fixed coupling patterns can approach complete transfer from an arbitrarily large set of donors. There is a substantial cost. With $K$ equal A amplitudes and one reusable B donor, near-complete transfer needs a total pulse area growing at least as $K^{3/2}$. The argument below separates an existence result with unlimited time from a speed limit. We give no efficient schedule at large $K$.

## Assumptions

Extend the [two-momentum example](overlap.md) to $K\ge2$ labels with boson modes $b_i$ and distinct fermion modes $c_{Ai},c_{Bi}$. Both families share the bosons. Keep all frequencies resonant and start from empty daughters. There are $K$ independently addressable filled A donors at the same momentum, all with equal pair amplitudes $u_i=1/\sqrt K$ after rephasing. There is one filled B donor $d$ with fixed pair amplitudes $v_i$, $\sum_i|v_i|^2=1$. The only drives are the indicated conversion and its adjoint. A unit-area generator for donor $a$ is

$$
 H_{\alpha,a}=\sum_i g_{\alpha i}c_{\alpha i}^\dagger b_i^\dagger a+\mathrm{h.c.},
 \qquad g_A=u,\quad g_B=v.
$$

Integrate the absolute scalar strengths of all A drives and sum to get $L_A$. Define $L_B$ likewise. Pulse area is dimensionless. The mean number of pairs is $S=\langle N_A+N_B\rangle$. It equals the mean boson number. All free energies balance as in the small example. No additional mode rotations, scattering or changes of the angular coupling profiles are allowed.

## A cost that survives at zero frequency spread

On the invariant sector $n_{b_i}=n_{Ai}+n_{Bi}$, retain the fermion occupations and infer the boson numbers. This identifies the physical basis isometrically with the corresponding fermion basis. In these coordinates the creation term of $H_{\alpha,a}$ becomes
$$
 \sum_i g_{\alpha i} c_{\alpha i}^\dagger (1+\delta n_{\bar\alpha i}) a,
 \qquad \delta=\sqrt2-1 ,
$$
since boson creation on an empty fermion label has matrix element $\sqrt{1+n_{\bar\alpha i}}$. The bar denotes the other family. This identity includes the stimulated amplitude and the reverse term by taking the adjoint. Conservation gives $N_B+n_d=1$.

Let $Q=I-uu^\dagger$, $D=c_A^\dagger Qc_A$ on this encoded space, and $d_*=\langle D\rangle$. This counts A combinations orthogonal to the original contact **in the encoded basis**. In the physical basis moving one such amplitude also moves a boson. Because $D$ has eigenvalues $0,\ldots,K-1$ and at most one A particle can occupy $u$,
$$
 S\le2+d_*,\qquad (K-1)\Pr(m=K+1)\le d_* .
$$

Put $\kappa=\delta\sqrt{K-1}/K$. Each Hermitian current $i[H_{\alpha,a},D]$ has norm at most $\kappa$.

* The part independent of $\delta$ commutes with $D$. For an A interaction, fix the B occupation. If a B fermion is at label $i$, the enhanced commutator is a two-mode exchange between the donor and the direction $Qe_i$ with norm $\delta |u_i|\|Qe_i\|=\kappa$. If B is absent the current vanishes.
* For a B interaction, the commutator maps the occupied donor into mutually orthogonal B labels and back. Its forward blocks have magnitudes controlled by $\delta|v_i|\|[D,n_{Ai}]\|$. The one-particle commutator of $Q$ and $e_i e_i^\dagger$ is a skew exchange of strength $|u_i|\|Qe_i\|$. On Fock space only the singly occupied part of this two-mode exchange contributes, so its norm is unchanged. Squaring the stacked forward map and using $\sum_i|v_i|^2=1$ gives norm at most $\kappa$. The Hermitian off-diagonal block matrix has this same norm bound.

Consequently $d_*\le\kappa(L_A+L_B)$. This limits the mean and the full-transfer probability even for overlapping drives. To get a sharper endpoint bound, observe that A creation changes $D$ by zero or one and the B density factor can change it by at most one. Taking the commutator eliminates all components preserving $D$. Each current therefore interchanges even and odd $D$. If $p$ is the probability of odd $D$, Cauchy–Schwarz between parity sectors gives
$$
 \left|\frac{d d_*}{dL}\right|\le2\kappa\sqrt{p(1-p)}
 \le2\kappa\sqrt{z(1-z)},\qquad
 z=\min(d_*,K-1-d_*,1/2),\qquad L=L_A+L_B.
$$
The first inequality holds also for mixtures by purification. For the second, odd probability is at most $d_*$, and the probability of parity opposite to that of $K-1$ is at most $K-1-d_*$. The count is constant where the drives vanish. Integrating from zero to $K-1$ gives the necessary condition for deterministic completion
$$
 \boxed{L_A+L_B\ge\frac{K-2+\pi/2}{\kappa}} .
$$
The two endpoint integrals each contribute $\pi/4$ before division by $\kappa$. One may regularize the denominator as in the [short-time bound](short.md). The same lower limit holds for the liminf of areas along a sequence whose success probability tends to one at fixed $K$. For $K=2$ this requires at least 7.584 in area, compared with 13.321 in the explicit construction. At any fixed nonzero success probability, the simpler $d_*$ bound already forces order $K^{3/2}$ area. With a bound on the sum of instantaneous strengths this also gives a lower bound on duration.

## Existence with unlimited pulse area

For each $K$ a power of two, there are fixed choices of $v$ for which the supremum of $S$ is $K+1$. The equality is a supremum over schedules. We do not assume an exact simultaneous return at large $K$.

**Conditional rotation.** Consider an ideal intermediate state with $n$ A pairs, no B pair and the B donor occupied. In a branch with A subset $I$ of size $n$, the B pulse rotates between that state and one normalized combination with a B pair at frequency
$$
 r_I=\sqrt{1+\sum_{i\in I}|v_i|^2}.
$$
Different subsets have orthogonal A occupations. If the frequencies for that $n$ are rationally independent, the continuous flow $\theta\mapsto(\theta r_I\bmod 2\pi)_I$ is dense in the torus by Kronecker's theorem. Indeed no nonzero integer character is constant on the flow. Positive times suffice by recurrence on a compact group. One pulse can therefore return the B donor to within arbitrary error while giving each A subset an independently chosen sign, by approaching angles zero or $\pi$ modulo $2\pi$.

**Filling the next direction.** Write $K=2^h$ and label the modes by binary vectors $i\in\{0,1\}^h$. The Walsh basis has columns $w_a(i)=(-1)^{a\cdot i}/\sqrt K$ with the dot product taken modulo two. The flat A contact is column 0. With no B pair the A composites act as canonical fermions. Use a full A swap to occupy column 0. Given an ideal Slater determinant occupying $n<K$ Walsh columns, choose an unoccupied column $a$. Impose the sign $\prod_{i\in I}(-1)^{a\cdot i}$ on each subset $I$ by a B return pulse. This multiplies each occupied orbital by the same sign pattern and translates the set of occupied column indices by binary addition of $a$. Column 0 is now empty. A fresh full A swap fills it. Continue until all A labels are filled. A final B pulse of area $\pi/(2\sqrt2)$ transfers the last donor.

**Errors.** If each of the $K-1$ return pulses misses its desired angles by at most $\epsilon$ radians, the norm error on its ideal input is at most $\epsilon$ by orthogonality of the subset blocks. Unitarity carries forward earlier errors without increasing their norm. Hence the final probability of $K+1$ pairs is at least $1-(K-1)^2\epsilon^2$. Only the ideal inputs require the specified B rotation. Residual B amplitudes along an imperfect trajectory need no separate assumption. The pulse areas from recurrence could be extremely large.

## Compatible angular weights on a finite momentum lattice

Keep $\mathbf q_{A,B}=\pm7\hat z$ and the same mass and daughter energies. Enumerate the $K$ labels by $j=1,\ldots,K$. Choose
$$
 t_j=4^{-j},\quad c_j=\frac{2t_j}{1+t_j^2},\quad
 y_j=\frac{1-t_j^2}{1+t_j^2},\qquad
 \mathbf k_j=24(c_j,y_j,0).
$$
These rational coordinates lie on the unit circle before scaling, so a sufficiently large periodic box accommodates all momenta. Each $c_{j+1}/c_j\le17/64<1/3$. Consequently all subset sums $C_I=\sum_{j\in I}c_j$ are distinct, since the first differing term exceeds the entire tail.

As in the [spin calculation](overlap.md), choose the A spin along the axis. For B take $\mathbf s_B=(s,0,\sqrt{1-s^2})$, $0<s<1$. This gives
$$
 |v_j|^2=\frac{1+\lambda c_j}{K+\lambda C_{\rm all}},
 \qquad \lambda=\frac{24s}{25+7\sqrt{1-s^2}} .
$$
For fixed $n$ the frequencies have the common denominator $\sqrt{K+\lambda C_{\rm all}}$ and numerators $\sqrt{K+n+\lambda(C_{\rm all}+C_I)}$. As functions of $\lambda$ these numerators are linearly independent. Their derivatives at zero through order $\binom K n-1$ form a Vandermonde matrix in the distinct slopes, with each row multiplied by a nonzero constant. Every nonzero integer relation therefore has only isolated zeros on the allowed open interval. Excluding a countable set of $\lambda$ suffices simultaneously for all $1\le n<K$. This is an existence argument, with no claim that a floating-point choice proves rational independence.

The free energies do not separate these channels. It is the occupation-dependent enhancement in a common boson mode that distinguishes their histories. The construction still requires selected outgoing labels, spin control, many separate A donors, a reusable B donor and coherence over the sequence. It gives no evidence that these controls arise from expansion or that this state is thermal.
