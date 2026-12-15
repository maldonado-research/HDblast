# Particle motion, dilution and the work budget

[Study](README.md) · [Rational hopping bounds](lattice.py) · [Isolated enclosures](bounds.py)

How far can a result for one initially occupied cell be carried over to a lattice? The key point is that the scattering contrast requires **two donor families somewhere in the region contributing to the measurement**. They can start in different cells. Counting that region keeps the hopping error proportional to $p^2$ even at very low filling.

## Energy measurements

Take $M$ cells on a periodic hypercubic lattice of even side at least four and degree $D=2d$ in dimension $d=1,2,3$. The two families $f$ have local fermions $a,c,d$ and a boson $b$. Each cell has its own permanently coupled spin and chain, with Hamiltonian $h_y$ and ground energy $E_g=-1/\Omega$ for $\Omega>2$ and unit couplings. Write $A_y=h_y-E_g$. We use $0\le A_y\le R I$ with $R=\Omega+2+1/\Omega$ from the ground energy and the absolute row sum bound in each spin sector. Each spin and chain pair starts in the equal mixture of the two dressed ground states, independently across sites. Donor occupations are independent of these pairs and of each other, each with probability $0<p\le1$. The daughters start empty.

Only $c$ hops. Define

$$
K=\sum_{\langle y,z\rangle,f}(c_{yf}^\dagger c_{zf}+c_{zf}^\dagger c_{yf}),
\qquad H_0=(2+\delta)N_a+N_b+N_c+N_d+JK+\sum_y A_y .
$$

Each undirected bond occurs once. Assume $D|J|<1$ and $\delta\ge0$. During the square pulse add $V=\sum_y V_y$ with cell indices suppressed,

$$
V_y=\sum_f b_f^\dagger c_f^\dagger a_f\otimes U_f+
\ell\,d_1^\dagger d_2^\dagger c_2c_1+\mathrm{h.c.},
\qquad U_1=X,\quad U_2=sX+\sqrt{1-s^2}\,Y .
$$

At each site and for each family $n_a+n_b$ is a constant, initially zero or one. Thus all operators are bounded on the prepared sectors. The global fermion count of each family is conserved, so $N_b=N_c+N_d$. Removing a conserved constant gives the pulse generator $-\delta N_b+JK+\sum_y A_y+V$. In units of $4M$ define

$$
O=\frac{N_b}{2M},\quad B=\frac{JK}{4M},\quad
E=O+B,\quad L=(1+\delta/2)O,\quad
A=\frac{\sum_y A_y}{4M},\quad W=E+A-L .
$$

These are commuting final observables for daughter energy $E$, donor loss $L$, dressed environment gain $A$ and external work $W$. The initial energy measurement leaves the mixture unchanged. Its value equals $(2+\delta)(N_a+N_b)$ in each prepared sector since hopping and the shifted environment energies annihilate the preparation. That quantity remains sharp and commutes with $H_0$. Thus two measurements of $H_0$ bracketing the pulse give the distribution of $4MW$ for their difference. Conservation during the pulse gives $\langle W\rangle=-\langle V(T^-)\rangle/(4M)$ since initially $\langle V\rangle=0$. To normalize by the initial **mean** donor energy, divide each displayed fraction by $p(1+\delta/2)$.

## Bounds uniform in volume

Write $\Delta$ for the difference of the means at $\ell=1$ and $\ell=0$. Let $g_X$ be this contrast for a single isolated cell initially holding both donors, with the same normalization ($M=1$). At $J=0$ we have $\Delta X=p^2g_X$ since scattering cannot occur without both families. For motion define

$$
z=|J|T,\quad q=4Dz,\qquad
H=\frac{q^2}{2D(1-q^2)},\qquad
G=\frac{|J|q(1+q^2)}{(1-q^2)^3},\qquad
C=D z^2,\quad F=D J^2T/2.
$$

The middle column requires $q<1$. The last column holds for either scattering setting separately at full filling. It bounds the absolute error of a signed mean, including the work spent or extracted.

| $X$ | $\lvert \Delta X/p^2-g_X\rvert$ at any $p>0$ | $\lvert \langle X\rangle_J-\langle X\rangle_0\rvert$ at $p=1$ |
|---|---:|---:|
| $O$ | $H$ | $2C$ |
| $B$ | $G$ | $F$ |
| $E$ | $H+G$ | $2C+F$ |
| $L$ | $(1+\delta/2)H$ | $(2+\delta)C$ |
| $A$ | $RH/2$ | $RC/2$ |
| $W$ | $(R+\delta)H/2+G$ | $(R/2+\delta)C+F$ |

For example, at $T\le11.8$, $D\le6$ and $|J|\le1/2000$, the error in the daughter contrast is below $0.0018p^2$. The work bound uses $W=A+B-\delta O/2$ so that the shared part of $E$ and $L$ cancels exactly.

### Why the hopping energy is quadratic

At site $y$ let $S_{yf}$ be the sum of the $D$ hopping terms incident on that site for family $f$. Its norm is $\sqrt D$ since it couples one mode to the normalized sum of its neighbors with that amplitude. Condition on an initial occupation pattern and a pure component of the mixture. Remove just $JS_{yf}$ and use the remaining dynamics as the interaction picture. It preserves the local parity of $n_a+n_c+n_d$ for family $f$. The omitted term reverses that parity even after conjugation. The norm of the opposite-parity part of the state is at most $\sqrt D z$ by integration. Only cross terms enter the expectation, so $|\langle S_{yf}\rangle|\le 2Dz$. As $K=\tfrac12\sum_{y,f}S_{yf}$, this gives $|\langle B\rangle|\le F$.

For a single-site observable remove both incident sums and let $P$ fix the two initial local fermion counts, $Q=I-P$. The background preserves $P$. The omitted sum $S$ in its interaction picture has $PSP=0$ and $\|QSP\|\le\sqrt{2D}$ since the two families reach orthogonal sectors. Integrating the source from $P$ with unitary propagation inside $Q$ gives $\|Q\psi(t)\|\le\sqrt{2D}|J|t$. A second integration gives $\|P\psi(T)-\psi(0)\|\le C$. A local observable commuting with $P$ and of spectral width $r$ can be centered to norm $r/2$. The two $P$ terms in the expectation difference cost at most $rC$ together, and the $Q$ term costs at most $rC$. With the site disconnected, its mean is the isolated mean. Use widths $1$ and $R/4$ for $O_y=(n_{b,y1}+n_{b,y2})/2$ and $A_y/4$, respectively. This proves the last column.

### Why the contrast retains two powers of filling

Use an interaction picture removing all on-site evolution, leaving hopping terms of norm $|J|$ indexed by an edge and a family. Expand the final observable in nested commutators. At order $k$ the integral for a fixed sequence costs at most $(2z)^k/k!$ times its initial observable norm. Starting with that observable and moving outward through the commutators, each edge must touch the union so far because disjoint fermion-even operators commute.

Each endpoint parity of that family is reversed by the hopping term. The initial state has sharp local parities conditional on occupations, and the on-site evolution preserves them. Thus in a nonzero expectation each vertex must have even degree in each family, including the edge of an initial hopping observable if present. The last edge and family are uniquely determined if possible, since they must repair exactly two odd parities of the same family. Both endpoints already occur in the union. The total edge count must be even by summing degrees over one sublattice.

On this union the two scattering settings give identical matrix elements unless both donor families are represented initially. Indeed the total fermion count of a missing family stays zero in all operations on the union. For a site observable at $y$ and $k\ge1$, at most $(2D)^{k-1}(k-1)!$ sequences survive, since the first $k-1$ choices start from one site and each adds at most one. The union has at most $k$ sites. Let $m_y$ count initial donors at $y$ and $I$ indicate both families represented in the union. Independence gives $\mathbb E[m_y I/2]\le k p^2$ by pairing each local donor with any donor of the other family.

The width of $O_y$ in this occupation sector is at most $m_y/2$. Centering halves the width and subtraction of the two settings costs a factor two. Thus the contribution to $|\Delta O|$ at each even $k\ge2$ is at most

$$
(2D)^{k-1}(k-1)!\,\frac{(2z)^k}{k!}\, k p^2
=\frac{p^2q^k}{2D}.
$$

Summing gives $p^2 H$ beyond order zero. For $A_y/4$ the width is at most $R/4$ regardless of filling. When $m_y=0$, conversion at $y$ is impossible and the environment energy there commutes with all remaining terms. Every positive-order commutator then vanishes. The resulting estimate uses $R m_y/4$ in place of $m_y/2$. This gives the factor $R/2$ relative to $O$.

For $B$ start from one of the $DM$ hopping terms of unit norm before multiplying by $J/(4M)$. Now $k$ is odd, at most $(2D)^{k-1} k!$ sequences survive per term and their union has at most $k+1$ sites. Both families are represented with probability at most $(k+1)^2p^2$. Hence

$$
|\Delta B|\le \frac{p^2 |J|}{4}
\sum_{k\ge1,\ k\ {\rm odd}} (k+1)^2 q^k=p^2 G .
$$

## A unique change of work sign with filling

Fix the pulse parameters and one scattering setting. Let $w_1$ and $w_2$ be the isolated mean work divided by four for one donor and two donors, respectively. Either single donor gives the same $w_1$. With just one family the azimuth of its conversion matrix can be removed by a spin rotation around $Z$, which leaves the preparation and the environment Hamiltonian invariant. For $p>0$ put

$$
w(p)=\frac{\langle W\rangle}{p}=2(1-p)w_1+p\,w_2+\epsilon(p).
$$

The first two terms come from independent filling at $J=0$. With $q<1$ the correction satisfies

$$
|\epsilon(p)|\le (2-p)RC/2+\delta C+G/4,
\qquad
|\epsilon'(p)|\le (R+\delta)H+2G.
$$

For the first inequality use the disconnected-site argument with widths $m_y/2$ for $O_y$ and $R/4$ for $A_y/4$ when $m_y>0$. Their errors after division by $p$ are at most $2C$ and $(2-p)RC/2$ since $\Pr(m_y>0)=2p-p^2$. In the hopping expansion of $B$ each term requires at least one donor of the family of its starting edge within its union. Otherwise that family has zero fermions throughout the union and the edge acts as zero. The probability is at most $(k+1)p$. The single-setting error after division by $p$ is at most $|J|\sum_{k\ {\rm odd}}(k+1)q^k/8\le G/4$.

For the derivative, if an occupation-dependent term $f$ vanishes without any of a designated set of donors, write $m$ for their occupied count and set $f/m=0$ at $m=0$. Then

$$
\frac{\mathbb E_p f}{p}=
\sum_{i\ {\rm designated}}\mathbb E_p[f/m\mid i\ {\rm occupied}].
$$

This follows by summing the occupation indicators. The derivative of a conditional average with $n$ remaining independent donor bits is a sum of $n$ differences between fixing a bit to one and to zero. Its magnitude is at most $2n\sup |f/m|$.

Apply this to each commutator expectation after removing the norm factors $2^k$ and $|J|^k$. For the local work term $A_y/4-\delta O_y/2$ designate the two donors at $y$. Centering as above gives $|f/m_y|\le(R+\delta)/8$. There are at most $2k-1$ remaining bits. The derivative cost at each positive even $k$ is at most

$$
\frac{q^k}{2Dk}\cdot 2\cdot2(2k-1)\frac{R+\delta}{8}
\le (R+\delta)\frac{q^k}{2D}.
$$

For the hopping term designate all donors of the starting family in the union, at most $k+1$ donors. Here $|f/m|\le1$ with at most $2(k+1)-1$ remaining bits. The cost at odd $k$ is bounded by $|J|q^k\,4(k+1)^2/8$. Summing proves the derivative bound. These summable estimates permit termwise differentiation and pass to the volume limit because each fixed order stabilizes.

At $\Omega=8$, $\delta=1/8$, $9.6\le T\le9.8$, $D\le6$ and $|J|\le1/2000$, for $s\in\{1/4,3/4\}$ and $\ell\in\{0,1\}$ use the isolated enclosures $0.004\le w_1\le0.005$ and $-0.039\le w_2\le-0.0056$. The isolated slope is at most $-0.0136$, while $|\epsilon'|<0.0122$. Thus **$w(p)$ decreases strictly**. The first inequality gives $w(0.10)>0$ and $w(0.85)<0$, so each setting has precisely one positive-filling work zero between them. Different settings can have different zeros.

In particular, with scattering on, $w_2\le-0.035$ at $s=3/4$ and $w_2\ge-0.014$ at $s=1/4$. Substitution gives **negative work for $s=3/4$ and positive work for $s=1/4$ throughout $0.26\le p\le0.29$**. The bounds are affine in $p$ so checking both endpoints suffices. The sign is for the ensemble mean. Negative work means the switching source receives energy.

### Scattering moves the threshold in opposite directions

The work contrast admits a sharper bound than the table gives. At order $k=2$ in the environment calculation, each sequence uses at most two cells. With a nonzero contribution, at least one donor is at $y$ and both families occur in the union. There are at most **three** choices of an initial pair with these properties, counting the pair at $y$ just once. The event therefore has probability at most $3p^2$. The width of $A_y/4$ is at most $R/4$ on the event. This replaces the order-two estimate $(q^2/(4D))R p^2$ by three quarters of its value. The other orders and the derivative argument stay unchanged. Hence

$$
\left|\frac{\Delta W}{p^2}-g_W\right|
\le (R+\delta)H/2+G-\frac{R q^2}{16D}.
$$

In the same $\Omega=8$, $\delta=1/8$ window the right-hand side is below $0.0046$. The isolated work contrast is below $-0.0052$ at $s=3/4$ and above $0.0052$ at $s=1/4$. These strict signs hold throughout $0<p\le1$. At the zero of the scattering-off work, scattering-on work is therefore already negative at $s=3/4$ and still positive at $s=1/4$. By strict decrease of the work divided by filling, switching on scattering **lowers the zero in filling at $s=3/4$ and raises it at $s=1/4$**.

## Large volume and low filling

For $q<1$ the operator series itself has a summable tail. Starting with one or two sites, at most $(2D)^k(k+1)!$ sequences occur before parity restrictions. Truncation at order $n$ therefore costs at most $\sum_{k>n}(k+1)q^k$ times the starting norm. It keeps each local energy term within distance $n+1$ of its central site. At fixed order the expectation stabilizes as the side grows. For two centers at distance $r\ge3$ choose $n=\lfloor(r-3)/2\rfloor$. The truncated expectations factorize on disjoint supports, so the covariance is bounded by a constant times this exponentially decaying tail. Summing over separations gives variance $O(1/M)$ for each measured spatial average at fixed controls. The independent half-lines cause no additional spatial propagation.

At fixed order the occupation average of a contrast is a polynomial divisible by $p^2$. The middle-column estimates bound the tails even after division by $p^2$, uniformly on any closed range $q\le q_*<1$ of the benchmarks. Consequently the mean contrast divided by $p^2$ has commuting low-filling and large-volume limits and is continuous in pulse duration. The unscaled contrast still vanishes at zero filling. Concentration relative to that shrinking signal would require a separate estimate.
