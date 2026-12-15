# Why the bounds hold at fixed density

[Study guide](README.md) · [Integer calculation](bounds.py) · [Independent calculation](independent.py) · [Variance and volume limit](volume.md)

## Particle and memory model

Take an even periodic hypercubic lattice of side at least four, dimension $d=1,2,3$, degree $D=2d$, and $M$ cells. One cell contains two families of fermions $a,c,d$ and bosons $b$ along with a single two-state memory. Here the species $d$ is distinct from the dimension. The two families share the local memory. Different cells have separate memories. The free Hamiltonian is

$$
H_0=2N_a+N_b+N_c+N_d+JK,\qquad
K=\sum_{\langle y,z\rangle,f}(c_{yf}^\dagger c_{zf}+c_{zf}^\dagger c_{yf}).
$$

Each undirected nearest-neighbor edge occurs once. The free $c$ band has energy $1+2J\sum_i\cos k_i$ at lattice spacing one. Its center is exactly matched for conversion. We use small $|J|$ and positive band energies. Other species have flat dispersion. No conservation of momentum beyond lattice translation symmetry is assumed. Independent local random kicks need only preserve translation symmetry in distribution.

During the square pulse $0<u<T$ add $V=\sum_y V_y$ where, suppressing the cell index,

$$
V_y=\sum_{f=1,2} b_f^\dagger c_f^\dagger a_f\otimes U_f
+\ell\,d_1^\dagger d_2^\dagger c_2 c_1\otimes I+\mathrm{h.c.}
$$

Use $\hbar=1$, conversion strength one and $\ell=1$ or $0$ for scattering on or off. With the Pauli matrices $X,Y,Z$ take

$$
 U_1=(Z+X)/\sqrt{2},\qquad U_2=(Z+\cos\phi\, X+\sin\phi\,Y)/\sqrt{2}.
$$

Only $\phi$ differs between A and B. Set $s=(1+\cos\phi)/2$, respectively $3/4$ and $1/4$, with nonnegative sine. All entries of each $U_f$ have modulus $1/\sqrt{2}$ in this basis. The relative orientation determines $U_1U_2+U_2U_1=2sI$. Particle measurements on an isolated conversion with maximally mixed memory cannot measure this relative orientation.

Each donor mode starts independently occupied with probability $p$. All daughter modes are empty and each memory independently has state $I/2$. Independent Poisson clocks of rate $r$ at each cell apply a uniform random choice from $I,iX,iY,iZ$ to that cell's memory. This is an imposed noise model. Upon averaging each event replaces that memory by $I/2$ and removes its correlations with everything else. Denote this projection by $\mathcal P_y$. The extra generator is $r\sum_y(\mathcal P_y-I)$.

## Energy and work

At every cell and for each family, $n_a+n_b$ is conserved. Therefore the boson can occupy at most one quantum even though its statistics are bosonic. Each total fermion flavor count is conserved globally. On the prepared subspace $N_b=N_c+N_d$ and the change in donor energy is $-2N_b$. Rest energy $H_0-JK$ is conserved. The outgoing energy of all daughters after switching off is $2N_b+JK$.

In fact **mean hopping energy and mean external work vanish**. In the real occupation basis take the antiunitary operator given by complex conjugation followed by $iY$ on every memory and the parity

$$
G=(-1)^{N_{d_1}+\sum_{y\ \mathrm{odd},f}(n_{a,yf}+n_{c,yf}+n_{d,yf})}.
$$

Odd sites are one sublattice. Each conversion reverses sign from spin time reversal of its traceless $U_f$. Redirection reverses sign from $N_{d_1}$. Hopping reverses sign because it crosses sublattices. The prescribed four memory rotations are invariant under this antiunitary. Removing the commuting rest energy, the Hamiltonian changes sign and so does $i$. Thus the propagator, including any scheduled rotations, commutes with the antiunitary. The initial mixture is invariant, so the real expectations of $V$ and $K$ equal their negatives at all times. This applies to each schedule. It does not imply that every measured work value is zero or that a physical controller would be costless.

Write $O_y=(n_{b,y1}+n_{b,y2})/2$. The mean fraction of the **initial mean** donor energy in daughters is

$$
F=\frac{\langle 2N_b+JK\rangle}{4pM}
=\frac{1}{pM}\sum_y\langle O_y\rangle .
$$

The same identity holds for donor loss in mean. Write $\Delta F=F_{\ell=1}-F_{\ell=0}$. The sign comparison concerns a finite duration of interaction. Once the interaction ends the measured total daughter energy is conserved.

## How much can motion between cells change the sign?

At $J=0$ scattering can act at a cell only when both donors are present initially. If $g(s,r,T)$ denotes the contrast in $O_y$ conditional on this event, then $\Delta F=p\,g(s,r,T)$. At nonzero hopping the following bound holds at every volume,

$$
\boxed{\left|\Delta F-p\,g(s,r,T)\right|\le 4D(|J|T)^2/p.}
$$

To see it, disconnect only the bonds incident on the measured cell. Keep every other term, including all other hopping, in the background evolution. Condition on the kicks and on an initial occupation pattern. Let $P$ project onto the two initial values of the local fermion counts $n_{a,f}+n_{c,f}+n_{d,f}$ at that cell, and $Q=I-P$. The disconnected evolution preserves $P$. The measured $O_y$ in this interaction picture commutes with $P$.

Write $JB(u)$ for the omitted incident hopping in this picture. Each flavor couples the central mode to the normalized sum of its $D$ neighbor modes. The hopping norm per flavor before multiplication by $J$ is $\sqrt D$ by the fermionic anticommutation relations. The two flavors take $P$ into orthogonal charge sectors. Thus $PBP=0$ and $\|QBP\|\le\sqrt{2D}$, also after conjugation.

Use a pure initial representative $\psi_0$ in $P$, then average. Unitary evolution inside $Q$ and integration of the source from $P$ give

$$
\|Q\psi(u)\|\le\sqrt{2D}|J|u,\qquad
\|P\psi(T)-\psi_0\|\le D(|J|T)^2 .
$$

Center $O_y$ by subtracting $I/2$. The norm becomes $1/2$ and there are no cross terms between the two subspaces. The difference of the two $P$ expectations costs at most $D(|J|T)^2$ and the $Q$ expectation at most the same. Averaging and subtracting the two experiments gives the boxed bound. No independence of the moving fermions after the start is assumed.

## Exact local calculation

For an isolated cell with both donors present use the [five configurations](../HDBLAST_MEMORY_20261215/coherent.md) in order $0,2,1,1',d$, denoting neither conversion, both, first only, second only and redirected. Rotate the memory basis so $U_1=Z$ and $U_2=sZ+uX$ with $u=\sqrt{1-s^2}$. This is possible because the two Pauli vectors have scalar product $s$. Complete depolarization is basis invariant. Rephase the last three site amplitudes by $i$ to get a real equation with skew matrix $R$,

$$
 B=\begin{pmatrix}U_1&U_2\\ U_2&U_1\\0&\ell I\end{pmatrix},
 \qquad R=\begin{pmatrix}0&-B^T\\ B&0\end{pmatrix},\qquad
 \mathcal L\rho=R\rho+\rho R^T+r(\mathcal P-I)\rho .
$$

Initially only the first two diagonal entries are nonzero at $1/2$. The measured site weights are $(0,1,1/2,1/2,1)$. Each matrix element of the density with unequal memory indices has an implicit factor $u$. Flipping one of the indices therefore introduces either 1 or $u^2$ in the stored coefficients. At sampled rates the matrix $400\mathcal L$ in these coordinates has integer entries. [bounds.py](bounds.py) propagates twice the initial density by integer powers, evaluates the difference with twice the observable, then divides by four and the common Taylor denominator. This calculation treats all numbers used for decisions as integers or exact fractions.

In physical coordinates the Hilbert–Schmidt norm of the evolution is contractive. The commutator is skew and $\mathcal P$ is an orthogonal projection. The matrix $B^TB$ reduces to the two-by-two matrix with diagonal $2,2+\ell^2$ and off-diagonal $2s$, tensored with memory identity. Thus $\|\mathcal L\|\le2\sqrt{4.5}+1<6$ for $0\le r\le1$. The integral Taylor remainder after degree 255 contributes at most $4\cdot60^{256}/256!<10^{-40}$ per mean, using $T\le10$, initial norm at most one and observable norm below four.

## Between sample points

We evaluate all times from 9.6 to 9.8 spaced by 0.01 and the rates in each stated interval spaced by 0.01. For the time derivative, the dissipator and redirection leave $O_y$ unchanged. Each conversion contributes commutator norm at most $1/2$ because it connects weights differing by $1/2$ with unit amplitude on each active pair of subspaces. Thus $|\partial_T g|\le2$. The nearest time costs at most 0.01.

To interpolate in rate, condition on the number of memory events. The times given that number are ordered uniform samples independent of rate. The contrast is a Poisson average with parameter $rT$ of numbers in $[-1,1]$. Two derivatives in $r$ give $T^2$ times the Poisson average of their second forward differences, of magnitude at most four. Linear interpolation of spacing $h$ therefore costs at most $4T^2h^2/8$, at most 0.004802 here. After both deductions and the Taylor error the strict bounds are

| Reset rate | A | B |
|---|---:|---:|
| $0\le r\le0.1$ | $g>0.30$ | $g<-0.23$ |
| $0.75\le r\le1$ | $g>0.07$ | $g>0.07$ |

Together with the hopping estimate these imply the [reported intervals](README.md). On every finite lattice the contrast is continuous in reset rate by finite matrix evolution. The [locality argument](volume.md) gives convergence uniform in $r$ at fixed finite duration, so continuity also holds in the volume limit. Thus B has at least one zero between 0.1 and 0.75. This argument gives no uniqueness in rate.

## A limit where the gain disappears

The positive bound at moderate reset rates cannot hold uniformly up to infinite rate. Define $I_y=i[V_y,O_y]$. Its norm is at most one and $\mathcal P_y I_y=0$ since all conversion matrices are traceless. Its mean starts at zero and obeys a damping equation with rate $r$. The undamped derivative is bounded by $2(3+2\sqrt D|J|)$ from the norm of the three local reaction terms and the two incident hopping sums. Rest energy commutes with the current. Integration gives, for each run and $r>0$,

$$
0\le F\le\frac{(6+4\sqrt D|J|)T}{pr}.
$$

Here “run” means the ensemble at one setting of $\ell$. In particular both gains vanish as $r$ grows at fixed duration. The bound gives no conclusion about jointly taking long times and rapid resetting.
