# Can the four pulses fit inside a short expansion interval?

[Study guide](README.md) · [Pulse sequence](overlap.md) · [General cost](capacity.md) · [Arithmetic check](volume.py)

The [three-pair construction](overlap.md) allows arbitrary pulse areas. A local coupling to a few box-normalized modes can be far weaker. In the example below the chance of producing all three pairs is less than $1.058\times10^{-12}$ even with arbitrary timing and phases. The suppression concerns **only two selected boson modes in the stated box**. A continuum sum or a different incoming wave packet changes the question.

## A specified normalization

Rescale all momenta and masses in the four-pulse example by $1/98$ so the initial parent energy is $49/98=0.5$. Use a cubic box of comoving side $2\pi\cdot98$ and volume $V=(2\pi\cdot98)^3$. Its momentum spacing is $1/98$. Keep only the two modes $\pm(24/98)\hat x$ and their four fermion partners for the two momenta $\pm(7/98)\hat z$. The comoving scalar energy is $k=24/98$. This box and the number of selected modes are inputs.

Use the [expansion history](expansion.md) over $\Delta\log a=0.001$, conformal duration $U<98.064$. This changes the parent mass and momentum relative to that note's moving example, while keeping the same background. Work in the free interaction picture, suppressing processes other than conversion and its inverse. For each of the three donor modes $j$, let $Y_j(\eta)$ multiply the dimensionless Yukawa vertex. Assume the pointwise budget $\sum_j|Y_j(\eta)|\le1$. No value of this budget has been measured for HDblast.

The [unit-spinor matrix element](expansion.md) bounds either selected amplitude by $|Y_j|/\sqrt{2kV}$. Denote the two-component vector for donor $j$ by $g_j(\eta)$, including all phases. The total absolute area obeys
$$
 L=\int_0^U\sum_j\|g_j(\eta)\|_2\,d\eta
 \le\frac{U}{\sqrt{kV}}
 =\frac{U}{98\sqrt{24(2\pi)^3}}<0.012970 .
$$
A change of detuning or spin direction cannot increase this norm bound. An ideal sequence with the specified areas uses about 13.321. Even allowing arbitrary schedules, the following direct estimate limits particle production.

## A bound for a small integrated coupling

On the invariant sector, use the [fermion representation](capacity.md). To bound the norm of one conversion Hamiltonian, fix the occupations in the other family. Each amplitude is multiplied by $\sqrt{1+n_{{\rm other},i}}\le\sqrt2$. What remains is the exchange of a single donor with one normalized fermion combination times the length of that weighted vector. This exchange has norm one, including its adjoint. Taking the maximum over occupation blocks and then summing the three operator bounds gives
$$
 \int_0^U\|H_I(\eta)\|\,d\eta\le\sqrt2 L .
$$

Each insertion of $H_I$ changes the pair count by one in either direction. Starting from empty daughters, project the final state onto at least $j$ pairs. Iterating the integral evolution equation $j$ times annihilates every lower-order term under this projection. The remainder contains an ordered product of $j$ Hamiltonians acting on the exact evolved state at the earliest insertion time. Its norm is bounded by the product of the norms integrated over the time-ordered simplex. The exact state has unit norm. Thus, without discarding any higher orders,
$$
 \Pr(m\ge j)\le \frac{(2L^2)^j}{(j!)^2}.
$$

There are at most three pairs. Summing the first three tail bounds with the unrounded area estimate gives
$$
 \boxed{\mathbb E m<0.000336421,\qquad
 \Pr(m=3)<1.058\times10^{-12}.}
$$

[volume.py](volume.py) checks the inequalities with rational arithmetic and tests the operator estimate against the many-body matrices. This is an upper bound for the specified normalization. It does not estimate a volume-independent density. In a larger box, retaining only two momentum points discards a growing number of states. A physical prediction would need a fixed physical acceptance or wave packets, the full available momentum measure, and convergence with box size.
