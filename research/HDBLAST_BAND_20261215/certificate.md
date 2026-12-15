# Certifying the isolated cell with an infinite environment

[Study](README.md) · [Integer evolution](bounds.py) · [Environment](bath.md) · [Extension to a lattice](lattice.md)

## Which Hamiltonian is being tested?

There are two donor families per cell. With $\hbar=1$ the conversion amplitude sets the energy unit and its inverse sets the time unit. A donor $a_f$ of energy $2+\delta$ converts to $b_f,c_f$, each of energy one. The conjugate term permits their return. An optional scattering term converts $c_1c_2$ to $d_1d_2$ and back at amplitude $\ell=1$ (on) or $0$ (off). There is no separately prescribed reaction rate. The spatial lattice and the operator ordering appear in [the lattice proof](lattice.md). This page sets the hopping $J=0$.

A spin and one half-line channel per cell are permanently coupled. In the spin sector $Z=z=\pm1$ the channel starts at level 0 and extends to $n=1,2,\ldots$ in its **internal coordinate**. The diagonal of $H_z$ is $(0,\Omega,\Omega,\ldots)$, with bonds $(z,1,1,\ldots)$. Each cell starts in an equal mixture of the two spin-conditioned ground states. The conditional vector for $z=+$ is

$$
g_n=\sqrt{1-\Omega^{-2}}(-1/\Omega)^n,\qquad E_g=-1/\Omega .
$$

The other vector is $Rg$ where $R=2|0\rangle\langle0|-I$. Thus a controlled reflection in the negative spin branch gives $H_+$ for both and inserts $R$ on each spin flip. The spectrum, boundary response and a test of ground-state projection are derived [here](bath.md).

Each conversion acts on this spin by $U_1=X$ or $U_2=sX+\sqrt{1-s^2}Y$ for the two families. These are transverse Pauli matrices of unit norm. The relative orientation is $s=3/4$ for A and $1/4$ for B. Either conversion on its own gives identical particle statistics at both orientations, as a rotation about $Z$ leaves the preparation and free evolution invariant. The two orders have relative product phase $2\arccos s$ up to sign. They interfere when both families are present. These choices specify a microscopic model. They do not follow from a measured cross section.

For two donors in one cell there are five configurations. Label them 0 (neither converted), 2 (both converted), 1 and $1'$ (one or the other), and D (both redirected). In this order put $N=\mathrm{diag}(0,2,1,1,2)$ and let $S$ exchange 2 and D and vanish on the other states. The conserved initial spin label is the current spin sign times $(-1)^{N}$. For the positive initial label the conversion operator $C$ takes 0 and 2 to the columns

$$
v_0=(1,e^{i\phi}),\qquad v_2=(e^{i\phi},1),\qquad \phi=\arccos s
$$

in the single-conversion plane. The reverse block is their adjoint. A consistent fermion convention orders creation operators by family. All reactions preserve the number of fermions per family and the signs of the two orders agree. Conjugating the columns for the negative branch leaves their Gram matrix unchanged. Hence both branches have the same dynamics in column coordinates and identical endpoint means. Removing a scalar, the Hamiltonian is

$$
H=I\otimes H_+ +(-\delta N+\ell S)\otimes I+C\otimes R.
$$

In the basis $(0,2,v_0,v_2,\mathrm D)$ the forward block is the identity and the return block is $G=\left(\begin{smallmatrix}2&2s\\2s&2\end{smallmatrix}\right)$. The physical metric is identity except for $G$ on the column pair. Its eigenvalues lie in $[1/2,7/2]$. For a single donor only 0 and one converted state are used, with unit coupling and identity metric. This embedding has three unused coordinates.

## Energy ledger

Write $e,l,a,w$ for expectations divided by **four**, also when there is just one donor. The operators on one cell are

$$
e=N/2,\qquad l=(1+\delta/2)e,\qquad
a=(H_+-E_g)/4,\qquad w=a-\delta e/2.
$$

The same letters below denote means. In the two-donor cell, divide these by $1+\delta/2$ for fractions of initial energy. Total work includes switching. The initial mean interaction vanishes. Removing the pulse changes the mean energy by minus its interaction expectation just before removal. The environment has no initial excitation, so $a\ge0$. At exact matching $\delta=0$, $w=a$. Work can be negative at positive detuning because the donors then lose more energy per conversion than the daughters receive. No cyclic engine is assumed.

## Error budget for the infinite channel

All bounds here cover $\Omega=3,8$, $0\le\delta\le1.5$ at the tested eighth-integer values, $T\le11.8$ and the two choices of $s,\ell$. The Hamiltonian, including a cut version, lies between $-1/\Omega-2\delta-3$ and $\Omega+2+3$ because $\|C\|=\sqrt{2+2s}\le2$ and $\|S\|=1$. Thus $\|H\|\le13$ in the physical metric. The ground lower bound persists under compression.

1. **Infinite tail.** Keep the first 32 components of $g$ without renormalizing. The omitted norm is at most $3^{-32}$. Cut the bond from 143 to 144. In an interaction picture with all on-level terms in the free evolution, the remaining nearest-level hopping has norm at most 2 in either chain. Starting below level 32 the Dyson polynomials agree through order 112. A path to 144 requires at least 113 steps. Unitarity in the integral remainder bounds the additional state error by $2(24^{113}/113!)$.
2. **Integer updates.** Store real and imaginary parts in units $1/P$ with $P=2^{49}$, leaving out the common prefactor $\sqrt{1-\Omega^{-2}}$ until the quadratic forms. Floor each scaled seed component. For step $1/b$ use terms $u_k=(-i\,8H)u_{k-1}/(8bk)$, flooring each real component after division. The matrix $8H$ is integral. Floor error in physical norm is below $80/P$ since there are $2\cdot5\cdot144$ real components and metric norm below 4. The integer code checks magnitudes before each operation. Absolute row sums of $8H$ are below 160, so the guard $2^{54}$ on inputs keeps partial products, sums and sign changes below $2^{63}$. The final inner products use arbitrary-precision integers and rational normalization.
3. **Step errors.** Sum through degree 31. With $b=5$ or $500$, $\|H\|/b\le2.6$. The error of an exact Taylor step on a state of norm at most 2 is at most $2(2.6)^{32}/32!$ by the unitary remainder. Each floor error in the recurrence contributes at most $e^{2.6}<15$ times itself to that step's total. There are fewer than 32 such errors measured as vectors. The exact propagator preserves norm between steps, so the errors add. At most 58 coarse and 100 fine steps give total state error below $10^{-7}$ including the seed and cut. This also closes the induction on norm. Each ledger operator has norm below 3. Its grid mean therefore has absolute error below $10^{-6}$.
4. **Between nodes.** Let $H'=H-E_g$. On the exact initial state $\psi$, $\|H'\psi\|\le\sqrt2$ and $\|H'^2\psi\|\le14\sqrt2$. These norms are constant under the pulse. Each ledger operator $Q$ can be centered to norm at most 2, since even the work width is at most $(8+2+1/8)/4+3/4$. Differentiating the exact expectation twice bounds its curvature by $2(14\sqrt2+2)\cdot2<88$. On spacing $1/500$ the error from linear interpolation is at most $88/(8\cdot500^2)$. Including the grid error costs **0.00005 per mean**, twice that for a difference.

[The code](bounds.py) uses fractions for all sign decisions. The separate floating-point calculations and displayed decimal rounding do not enter the bounds.

## What the checks establish

At $9.6\le T\le9.8$ for $\delta=0,1/8$ and $11.6\le T\le11.8$ for $\delta=3/2$, all twelve isolated two-donor contrasts have $|\Delta e|>0.063$. All 24 individual work means have $|w|>0.0056$. Signs are in the [study table](README.md). The stronger bounds at the centers feed the [smooth pulse test](ramps.md).

For $\Omega=8$, $\delta=1/8$ throughout its window, $0.004<w_1<0.005$ for one donor and $-0.039<w_2<-0.0056$ for two. With scattering on, $w_2<-0.035$ in A and $w_2>-0.014$ in B. These bounds supply the filling test. At $J=0$ the exact positive zero is $p_*=2w_1/(2w_1-w_2)$. At $T=9.7$ the estimated zeros for A off, A on, B off, B on are respectively 0.48074, 0.20104, 0.30214 and 0.44342. The [lattice argument](lattice.md) proves existence and uniqueness for sufficiently slow motion without assuming the same numerical thresholds.
