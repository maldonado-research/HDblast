# Scattering by a static interaction region

[Overview](README.md) · [Rational checks](verify.py) · [Numerical tests](numerical.md) · [Reference cell](../HDBLAST_BAND_20261215/certificate.md)

## Set-up and observables

Use a single cell at $\Omega=8$, $\delta=1/8$, $J=0$ with either one or two donors. Take either initial spin branch after the controlled reflection of the [channel calculation](../HDBLAST_BAND_20261215/bath.md). The conjugate branch gives the same results because its conversion columns have the same Gram matrix. Set

$$
B_0=H_+-E_g-\delta N,\qquad V=C\otimes R+\ell S,\qquad B_1=B_0+V .
$$

Tensor identities are implicit. The prepared internal state $\psi$ has $B_0\psi=0$. All operator norms refer to the physical Hilbert space. We have $\|V\|\le3$, $0\le H_+-E_g\le81/8$ and $\|B_j\|\le 14$. The infinite half-line channel has a unique ground vector $g$ in this branch. All other channel energies above ground belong to $[49/8,81/8]$.

Introduce a particle moving along an auxiliary coordinate $x$ with mass $2K>0$ and use the time-independent Hamiltonian

$$
\mathcal H=-\frac{1}{4K}\frac{d^2}{dx^2}+B_0+\mathbf 1_{[0,L]}(x)V .
$$

It is self-adjoint on the vector-valued Sobolev domain $H^2$ and bounded below. A source approaches from the left. Its incident kinetic energy $E$ equals the conserved total energy in this convention. The parameter $K$ is fixed in each apparatus. The incident speed would be one at $E=K$. Energy and time use the conversion units of the reference cell, with $\hbar=1$. This is a nonrelativistic model.

We compare incoming and outgoing free packets including **both** reflected and transmitted parts. The commuting internal endpoint observables are

$$
e=N/2,\quad a=(H_+-E_g)/4,\quad w=B_0/4=a-e/16 .
$$

The internal energy gain $4\langle w\rangle$ is exactly the loss of mean kinetic energy of the source, because the interaction vanishes in the packet limits below. Calling this quantity work refers only to the energy ledger. Neither entropy preservation nor recovery of an uncorrelated source state is implied. The reference pulse has final state $e^{-iLB_1}\psi$ up to free propagation.

## High incident energy

Take $K\ge 16384$, $|E-K|\le1$ and $9.6\le L\le9.8$. Every spectral channel is open. Define the dimensionless velocities and wave numbers

$$
P_j=\sqrt{(E-B_j)/K},\qquad Q_j=2K P_j,\qquad
m=0.999,\qquad M=1.001 .
$$

Both $P_j$ lie between $mI$ and $MI$ by the bounds on $B_j$. At an interface from $i$ to $j$, continuity of the field and derivative gives the reflected field $r=(P_i+P_j)^{-1}(P_i-P_j)$ and transmitted field $I+r$ for unit input. Products are ordered as written. With amplitudes normalized to probability current these become

$$
R_{ij}=P_i^{1/2}rP_i^{-1/2},\qquad
T_{ij}=P_j^{1/2}(I+r)P_i^{-1/2}.
$$

The current $\operatorname{Im}\langle u,u'\rangle/(2K)$ is continuous. Opposite directions have opposite signs and their cross terms cancel. The two-sided interface map therefore preserves the sum of incident squared norms. In particular $\|T_{ij}\|\le1$.

For positive operators $A,B\ge mI$, the identity $AX+XB=A^2-B^2$ at $X=A-B$ and the integral $\int_0^\infty e^{-tA}(A^2-B^2)e^{-tB}dt$ give $\|A-B\|\le\|A^2-B^2\|/(2m)$. Apply this to the velocities, then to their square roots with lower bound $\sqrt m$. Thus

$$
\|P_i-P_j\|\le\frac{3}{2Km},\quad
\|r\|\le\frac{3}{4Km^2},\quad
\|R_{ij}\|<1/K,\quad
\|T_{ij}-I\|\le(1+\sqrt{M/m})\frac{3}{4Km^2}<2/K .
$$

Put $U=e^{iLQ_1}$. The right-moving interior amplitude at the entrance and the two outgoing amplitudes are the operators

$$
D=(I-R_{10}U R_{10}U)^{-1}T_{01},\qquad
T=T_{10}U D,\qquad F=R_{01}+T_{10}U R_{10}U D .
$$

The inverse converges in norm. This sums all internal reflections. Conservation at both faces gives $\|Th\|^2+\|Fh\|^2=\|h\|^2$ for every incident vector $h$. Expanding the inverse about identity and using the contractions yields

$$
\|T-U\|<4/K+1/(K^2-1)<5/K,\qquad
\|F\|<1/K+(1/K)/(1-1/K^2)<3/K.
$$

### A phase estimate on the actual incident state

Write $d=E-K$. For a spectral value $b$ of $B_1$, the derivative in $b$ of $2\sqrt{K(E-b)}+b$ is $1-[1+(d-b)/K]^{-1/2}$. Its absolute value is at most $|d-b|/(2Km^3)$. Integrate from zero to $b$, bound the absolute phase difference before averaging and use the spectral theorem. This gives

$$
\|(U-e^{2iL\sqrt{KE}} e^{-iLB_1})\psi\|
\le\frac{L}{4Km^3}
\left(\|B_1^2\psi\|+2|d|\|B_1\psi\|\right).
$$

Here $\|B_1\psi\|\le\sqrt2$. The terms $V^2\psi$ and $B_0V\psi$ in $B_1^2\psi$ lie in the even and odd conversion sectors respectively. Redirection annihilates a single conversion. In the two-donor case the first term has coefficients $2,2s$ in the unconverted and doubly converted states, hence norm at most $5/2$. Its one-donor norm is one. The commutator $[H_+,R]$ has norm 2 since only the first link contributes. Thus $\|B_0V\psi\|\le\sqrt2(2+1/8)$, and $\|B_1^2\psi\|<4$. The phase estimate is below $17/K$.

Combining both outgoing sides, the normalized vector $(T\psi,F\psi)$ differs from $(e^{2iL\sqrt{KE}}e^{-iLB_1}\psi,0)$ by at most $D_* = 23/K$. The two entries label outgoing directions. The means of $e$ differ by at most $D_*$ by centering to norm $1/2$. For $a\ge0$ of norm at most $h=81/32$, the triangle inequality applied to its square root bounds the difference by $2\sqrt{h\langle a\rangle_{\rm pulse}}D_*+hD_*^2$. [The arithmetic check](verify.py) establishes $\langle a\rangle_{\rm pulse}<0.017$ over the full window for the one-donor and four two-donor preparations, with interpolation and infinite-tail errors. Therefore

$$
|\langle w\rangle_{\rm out}-\langle w\rangle_{\rm pulse}|
\le (2\sqrt{0.017h}+1/16)D_*+hD_*^2 <0.00069 .
$$

These are fixed-total-energy channel comparisons. The next step explains exactly which means they bound for physical packets.

## Passing to incoming and outgoing packets

For each exterior direction, integrate a flux amplitude $u(E)$ against

$$
(2\pi)^{-1/2}e^{-iEt}e^{\pm iQ_0(E)(x-x_0)}P_0(E)^{-1/2}\,dE .
$$

Use $x_0=0$ on the left and $L$ on the right. On the whole line this transform is isometric on the energy interval in question. In the spectral representation $B_0=b$ substitute $k=2\sqrt{K(E-b)}$ so $dE=P_0\,dk$, then apply Plancherel. The same argument applies to expectations of bounded observables commuting with $B_0$. The opposite directions have disjoint momentum supports.

Each free packet has vanishing norm on the wrong side in the corresponding time limit. For smooth compactly supported energy amplitudes times fixed internal vectors, integrate by parts in $E$. The phase derivative $\pm(x-x_0)/P_0-t$ grows at least proportionally to $|x-x_0|+|t|$ on that side, uniformly in the allowed $b$. One integration gives an integrable squared bound there. Density and the isometry extend the conclusion to all square-integrable amplitudes. The same reasoning works for two spatial derivatives since the momenta are bounded at fixed $K$ on this energy window.

Choose any normalized scalar $f(E)$ supported in the window and take incoming amplitude $f(E)\psi$. Superpose the matched solutions, with internal forward and backward waves on the finite interval. Their coefficients are uniformly bounded operators at fixed $K$. On the interval the packet and its first two spatial derivatives tend to zero in norm as $t\to\pm\infty$ by the vector Riemann–Lebesgue lemma. Continuity of the field and first derivative at each face makes the assembled packet globally $H^2$. Differentiation under the integral gives the autonomous Schrödinger equation. The incoming asymptote is the stated free packet. The outgoing asymptote is the sum of the free packets with amplitudes $fF\psi$ and $fT\psi$. Convergence holds in $H^2$, so kinetic means also converge. No assumption of asymptotic completeness for every state of the apparatus is needed.

Consequently the final ledger means are the averages of the fixed-energy means with weight $|f(E)|^2$. The error estimates survive this average. They do not compare the entire reduced internal density matrix to a pulse. Recoil can retain information about different final energies.

## Low incident energy

For **any** fixed mass parameter $K>0$ take a packet supported in $0<E<23/8$. Let $P$ now project onto all allowed cell occupations times the environment ground vector $g$ and let $Q=I-P$. The exterior energy on $Q$ is at least $49/8-2/8=47/8$. Even in the interaction region,

$$
Q\mathcal H Q \ge (47/8-3)Q=(23/8)Q
$$

on its own subspace. We need this second estimate because a channel could carry amplitude to large internal distances while the source remained near the interaction region.

Here is an explicit construction of the outgoing limit. Let $J_c$ denote restriction to $[0,L]$ and $J_c^*$ extension by zero. On the $P$ slab, eliminate $Q$ with the bounded operator

$$
W(z)=V_{PP}-V_{PQ}J_c(Q\mathcal H Q-z)^{-1}J_c^*V_{QP}.
$$

This is analytic off the upper spectral cut $[23/8,\infty)$. In each exterior $P$ channel with occupation $n$, the free outgoing Green kernel restricted to the slab is

$$
G_n(z;x,y)=\frac{2Ki}{k_n}e^{ik_n|x-y|},
\qquad k_n=2\sqrt{K(z+n/8)} .
$$

Choose roots positive on the open interval. On the complex plane cut along $(-\infty,0]$ and $[23/8,\infty)$ the restricted operator $G$ is compact and analytic because there are finitely many $P$ channels and the kernels are square integrable on the slab. The operator $I+GW$ is invertible in the upper half-plane. Indeed a nonzero kernel element $u$ would give a nonreal eigenvector of the self-adjoint Hamiltonian. Its $P$ component is the full-line free resolvent applied to $-J_c^*Wu$, restricting back to $u$, and its $Q$ component is $-(Q\mathcal H Q-z)^{-1}J_c^*V_{QP}u$. Fredholm index zero then gives surjectivity. The analytic Fredholm theorem leaves at most isolated exceptional real energies in the open interval.

Away from them, use $u=(I+GW)^{-1}J_c p_{\rm in}$ for the incident plane wave $p_{\rm in}$. Its full $P$ field is the incident wave minus the outgoing kernel applied to $J_c^*Wu$ and its $Q$ field is the resolvent expression above. On compact subintervals avoiding the exceptions this last field is uniformly bounded in global $H^2$ by the resolvent estimate and boundedness of the potential. After packet integration it vanishes in $H^2$ by the vector Riemann–Lebesgue lemma. The $P$ fields have the free asymptotes by the packet argument above. The outgoing map is isometric by conservation of norm. Energy amplitudes supported on these compact sets are dense because the excluded energies have measure zero. By isometry and unitarity the free limits extend to every normalized packet on the stated open interval. Bounded energy support and the bounded internal potential also control the kinetic energy in this extension.

Thus the environment ends in its ground sector and **$w=-e/16\le0$ in the outgoing means**. Ground-sector conversion is energetically allowed. The source cannot provide positive mean energy. This result is independent of the spin orientation and filling. We make no corresponding claim throughout the intermediate window from $23/8$ to $47/8$, where the exterior threshold alone would be insufficient.

## Why a reflecting cutoff can mislead at energy 5

Take $K=5$, $L=9.7$ and both donors. Far along the internal chain, $R=-I$. The Hamiltonian there separates into a uniform chain with band $[49/8,81/8]$ and the operator

$$
D_x=-\frac{1}{4K}\frac{d^2}{dx^2}-\delta N+\mathbf 1_{[0,L]}(x)(-C+\ell S)
$$

acting on the source and the five occupations. Its essential spectrum begins at $-1/4$ since the bounded potential has finite support and finitely many occupation components. Indeed its product with the free resolvent is compact by local Sobolev compactness.

Use the normalized first Dirichlet sine on $[0,L]$, extended by zero, as a quadratic-form trial state. Multiply it by $(|0_{\rm occ}\rangle+v_0/\sqrt2)/\sqrt2$, where $v_0=C|0_{\rm occ}\rangle$ is the single-conversion column. The expected scattering operator vanishes. For either orientation the trial energy is

$$
\frac{\pi^2}{4KL^2}-\sqrt2-\frac{1}{16} < -\frac{9}{8}.
$$

The bottom eigenvalue $\beta$ thus satisfies $-13/4\le\beta<-9/8$, the lower bound following from $\|V\|\le3$. The band $[\beta+49/8,\beta+81/8]$ contains 5 strictly inside. For the corresponding real wave number take the product of the bound source eigenvector and a normalized plane wave on an increasingly long block running off to infinity in the chain. The edge residual is of order one over the square root of the block length. This is a Weyl sequence for the full Hamiltonian, with the source localized in $x$.

In other words, the system admits waves that propagate along the internal coordinate at this energy even though no excited environment state can travel to spatial infinity as a free source channel. A finite reflecting chain removes that way out. The argument proves the presence of this spectral channel. Its excitation probability for the incident state remains **undetermined**. One must resolve the internal outgoing flux before inferring a kinetic balance from the exterior amplitudes alone.

### Outgoing packets along the chain

To check propagation separately from spectral inclusion, take the comparison Hamiltonian $H_{\rm tail}$ on the **bilateral** uniform chain tensor the source and occupations. In chain momentum it is $D_x+65/8+2\cos k$. Use the normalized bound vector at $\beta$ times smooth Fourier data supported near the solution of $\beta+65/8+2\cos k=5$ with group velocity $-2\sin k>0$. Restrict the comparison space to $n\ge0$ by $J_+$. The defect $\mathcal H J_+-J_+ H_{\rm tail}$ on this packet is bounded in norm by a constant times the norms of its amplitudes at $-1,0$. Only the end site and its missing neighbor differ.

In forward time the packet has Fourier phase $kn-t(\beta+65/8+2\cos k)$. On $n\le0$ the phase derivative has magnitude bounded below by a positive constant times $t+|n|$. Two integrations by parts give amplitudes of order $(t+|n|)^{-2}$ for $t\ge1$. The lost norm on the negative half-line thus tends to zero and the defect at the end is integrable in time. Integrating the derivative of $e^{it\mathcal H}J_+e^{-itH_{\rm tail}}$ on the chosen data gives a norm limit as $t\to+\infty$, isometric on this packet subspace. The resulting exact outgoing states stay localized in the source coordinate asymptotically while propagating to large chain index. This construction does not determine their overlap with a source incident from the left.
