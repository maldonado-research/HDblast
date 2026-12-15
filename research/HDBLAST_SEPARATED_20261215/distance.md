# What survives an arbitrarily long gap?

[Overview](README.md) · [Outgoing channels](../HDBLAST_PARTITION_20261215/late.md) · [Single-slab selection argument](../HDBLAST_PARTITION_20261215/selection.md)

The first donor can convert and the source can continue to the right. The source then reaches the second donor with an extra $1/8$ of kinetic energy. That shift opens a guided channel at the second slab. Multiple reflections can interfere with this first arrival. We show that they cannot erase its contribution to the large-distance **packet** limit.

## Statement

Use $M=4K=20$, $T=-\partial_x^2/M$, $\delta=1/8$, $L=9.7$ and one shared ground-subtracted half-line chain $h$. Its ground state $g$ has endpoint weight $w=63/64$ and its band is $\mathcal B=[49/8,81/8]$. Let $R=2|0\rangle\langle0|-1$ act on the chain. On occupation bits $ab$ let $N=N_A+N_B$ count converted donors and $X_i$ flip bit $i$. For a gap $d\ge0$ put

$$
U_d=\mathbf1_{[0,L]}X_A+\mathbf1_{[L+d,2L+d]}X_B,\qquad
H_d=T+h-\delta N+R U_d .
$$

For incidence from the left in $g\otimes e_{00}$ write $P_d(E)$ for the total probability of escape down the chain. Let $f$ be any fixed normalized energy amplitude supported in $I=[4.98,5.02]$. For an isolated **one-donor** slab with the same constants and unconverted input, let $q(E)$ denote the probability of free transmission with conversion and $p(E)$ the guided probability. Then

$$
0<\int_I |f(E)|^2 q(E)p(E+\delta)\,dE
\ \le\ \lim_{d\to\infty}\int_I |f(E)|^2 P_d(E)\,dE
\ <1 .
$$

At each finite $d$ the outgoing packet limit in time is taken first. The assertion gives neither a monochromatic distance limit nor a uniform numerical lower bound over all packets.

## Separating the two ways to cross the gap

Write $D_{\rm free}=T-\delta N$, $D_d=D_{\rm free}-U_d$. Subscripts A or B in place of $d$ designate the corresponding isolated slab, retaining both occupation bits. Let $J_d$ restrict a spatial field to the two slabs, translating each to $[0,L]$, and set $X=\operatorname{diag}(X_A,X_B)$ there. Thus $U_d=J_d^*XJ_d$. For $\operatorname{Im}z>0$ define

$$
F_d(z)=J_d(D_{\rm free}-z)^{-1}J_d^*,\qquad
G_d(z)=J_d b(z-D_d)J_d^*,\qquad
b(z)=\int_{\mathcal B}\frac{\rho(\lambda)}{\lambda-z}\,d\lambda ,
$$

where $\rho(\lambda)=\sqrt{1-((\lambda-65/8)/2)^2}/(8\pi\lambda)$ is the continuous endpoint density of $h$. We use boundary values from above. The free ground field crosses the gap through $F_d$. The band part of the chain enters through $G_d$.

In fact let $u$ denote the ground component on the slabs, and $j$ twice $X$ times the chain endpoint field there. If $u_{\rm in}$ is the freely incident ground wave, the equations are

$$
\begin{aligned}
u&=J_d u_{\rm in}+F_d(Xu-\sqrt w\,j),\\
j&=2X(\sqrt w\,u-G_d j).
\end{aligned} \tag{1}
$$

To see this write $H_d=h+D_d+2|0\rangle\langle0|U_d$. The band field is driven by the negative endpoint source in the resolvent of $h+D_d$. Its endpoint value is $-G_d j$. The ground equation uses the free spatial resolvent with source $J_d^*(Xu-\sqrt w\,j)$. That same source gives the two exterior waves.

For each fixed geometry (1) is regular apart from a null set in $I$. Here and below the [outgoing channel proof](../HDBLAST_PARTITION_20261215/late.md) applies with restriction to a finite union of intervals and a bounded matrix on each. In detail, $F_d$ has the outgoing free kernels. For $G_d$ separate the finite set of bound levels $\beta<-1.10$ of $D_d$, whose essential spectrum starts at $-1/4$. Each contributes a restricted spectral projection times $b(z-\beta)$, locally continuable through the real axis from above away from the shifted band edges. The remainder is analytic near $I$ since $49/8-1.10>5.02$. Both restricted operators are compact by local Sobolev compactness. The left side after moving unknowns in (1) is an invertible triangular matrix plus a compact operator. For $\operatorname{Im}z>0$ a homogeneous solution would reconstruct a square-integrable solution of $(H_d-z)\Psi=0$ and hence vanish. Analytic Fredholm inversion gives the stated regularity. The packet proof gives flux conservation for arbitrary simultaneous incident ground amplitudes from either side, by linearity and isometry. In particular $P_d$ equals one minus the outgoing free probability for unit incidence.

**The band term decouples in norm.** For real $E$,

$$
G_d(E+i0)\ \longrightarrow\ G_A(E+i0)\oplus G_B(E+i0), \tag{2}
$$

where the right side uses the two isolated slabs. The function $b$ extends continuously from above to the entire real axis and vanishes at infinity. For example, extend $\rho$ by zero and subtract $\rho(x)$ in the integral over $|\lambda-x|<1$ at $z=x+i\epsilon$. The difference integrand is bounded by a constant times $|\lambda-x|^{-1/2}$ and the constant part tends to $i\pi\rho(x)$. This also gives continuity at the edges. Hence $b(E+i0-\cdot)$ belongs to $C_0(\mathbb R)$, with uniform convergence from above.

For every nonreal $\zeta$, the off-diagonal slab blocks of $F_d(\zeta)$ tend to zero in norm by exponential decay of the free kernels. Therefore

$$
J_d(D_d-\zeta)^{-1}J_d^*=(1-F_d(\zeta)X)^{-1}F_d(\zeta)
$$

converges to the direct sum of the isolated restricted resolvents. The limiting inverse exists by self-adjointness and the resolvent identity. The closed linear span of $(x-\zeta)^{-1}$ for nonreal $\zeta$ is $C_0(\mathbb R)$. Indeed products reduce to differences or their uniform limits, conjugation preserves the family, and Stone–Weierstrass applies. The spectral theorem and $\|J_d\|=1$ extend this convergence to every such continuous function, proving (2). This argument includes nearly coincident bound levels without choosing a basis in their joint subspace.

**The free term retains phases.** In an occupation with $n$ conversions, the ground kernel at $E$ is

$$
\frac{iM}{2k_n}e^{ik_n|x-y|},\qquad k_n(E)=\sqrt{M(E+\delta n)} .
$$

Its cross-slab blocks factor through the diagonal matrix $Z$ with entries $z_n=e^{ik_n d}$ on the $N=n$ subspaces. Each passage through the gap contributes one $Z$. In particular $10$ and $01$ carry the same phase. We first allow $(z_0,z_1,z_2)$ to vary freely on the three-torus.

## Two facts about an isolated slab

Measure waves at the respective slab faces, multiplying plane amplitudes by $\sqrt{2k_n/M}$ to normalize flux. At almost every $E\in I$ let

$$
S_i=\begin{pmatrix}r_i&t_i\\ t_i&r_i\end{pmatrix},\qquad
C_i=(1-S_i^*S_i)^{1/2},\qquad i=A,B .
$$

The input pair is ordered left, right. Reflection symmetry gives the block form. The outgoing free map is a contraction, so $\|C_i(a,b)\|^2$ is the guided probability for those inputs of unit total flux.

**Almost everywhere the transmission matrix is invertible and $q(E)>0$.** Continue the plane transmission matrix $\widetilde t$ into the upper half-plane before flux normalization. For $z=r+\mathrm i$, $r\to\infty$, the full free internal operator $B_0=h-\delta N$ is bounded. The free kernel

$$
\frac{iM}{2}Q^{-1}e^{iQ|x-y|},\qquad Q=\sqrt{M(z-B_0)}
$$

has norm $O(r^{-1/2})$ on the slab, using roots with positive imaginary part. The free resolvent equation with bounded potential $RX_i$ gives the incident plane plus an $O(r^{-1/2})$ correction in slab norm. For occupation indices $a,b$ write $k_a=k_{n(a)}(z)$. Reading the right-going ground wave at $L$ gives

$$
e^{-ik_b L}\widetilde t_{ba}(z)
=\delta_{ba}-\frac{iML}{2k_b}(2w-1)(X_i)_{ba}+O(r^{-1}).
$$

Indeed the incident part of the source contains $\langle g,Rg\rangle=2w-1$ and $\int_0^L e^{i(k_a-k_b)x}dx=L+O(r^{-1/2})$. The determinant and the flipped entry are thus nontrivial analytic functions. By (1) they continue locally from above across regular real energies. Their zeros there are isolated. Flux normalization preserves these conclusions. In finite dimension $r_i^*r_i+t_i^*t_i\le 1$ now gives $\|r_i\|<1$ almost everywhere.

**The spectator shift opens a channel.** At slab B the A bit is conserved. With input $00$ the one-donor bound $D_B\ge -(1+\sqrt{257})/16$ in this sector gives $p(E)=0$ on $I$. With input $10$ the active one-donor energy is $E+\delta$. The lowest one-donor spatial energy $\beta$ obeys

$$
-\frac{1+\sqrt{257}}{16}\le\beta\le
-\frac{1+\sqrt{257}}{16}+\frac{\pi^2}{ML^2}
$$

by the interior matrix minimum and the first Dirichlet sine times its minimizing vector. Thus $E+\delta-\beta$ lies strictly inside $\mathcal B$ throughout $I$. The [excitation argument](../HDBLAST_PARTITION_20261215/selection.md) works here with the single flip. Taking componentwise absolute values cannot increase the spatial ground form. A nonnegative ground state $y$ has both components strictly positive at the left face by the positive scalar resolvent kernels in its coupled equations. For unit unconverted incidence at active energy $-r$ the one-donor endpoint source satisfies

$$
\sqrt{Mr}\,\langle y,j(-r)\rangle \longrightarrow 2\sqrt w\, y_1(0)>0 .
$$

Indeed the incident exponential concentrates at the left face after this scaling and the resolvent correction has slab norm $O(r^{-1}(Mr)^{-1/4})$. Analytic continuation as above and the positive band density give $p(E+\delta)>0$ almost everywhere. Equivalently $C_B(e_{00},0)=0$ and $\|C_B(e_{10},0)\|^2=p(E+\delta)$.

## The limiting scattering problem

For a fixed regular energy replace $G_d$ in (1) by its limit (2). The resulting equations are exactly two isolated scattering problems joined by free ground waves. Indeed the other slab's ground source generates an incident plane wave at the facing edge by the factored free kernel. The original free incident wave at B is included in the wave transmitted by A. Put $e=e_{00}$ and let $x$ leave A to the right and $y$ leave B to the left. Then

$$
x=t_A e+r_A Zy,\qquad y=r_B Zx,\qquad
x=(1-r_A Zr_B Z)^{-1}t_A e .
$$

This inverse exists uniformly in the phases since $\|r_A\|\|r_B\|<1$. The full limiting system (1) is invertible as well. It is the direct sum of invertible local systems plus finite-rank ground cross terms. For zero external input the gap equations force $x=y=0$, then local uniqueness gives zero fields. Its inverse is bounded uniformly on the compact torus by continuity.

By (2) and stability of inversion the exact slab fields therefore differ by $o(1)$ from these limiting fields evaluated at the actual gap phases, for this fixed energy as $d\to\infty$. The incident restrictions and the free exterior amplitude maps are uniformly bounded in the phases. Subtracting the two outgoing free probabilities from one yields

$$
P_d(E)=P_*(E,Z(E,d))+o(1),\qquad
P_*(E,Z)=\|C_A(e,Zy)\|^2+\|C_B(Zx,0)\|^2 .
$$

The expression follows by adding the local flux identities. The internal gap fluxes cancel because $Z$ is unitary. In particular $0\le P_*<1$ since $t_B Zx\ne0$. This derivation uses only the total free deficit and does not assume separate chains at finite distance.

## Packet averaging and strict positivity

Let $d\mu$ be normalized Haar measure on the three-torus. The limit is

$$
\int_I |f(E)|^2\int_{\mathbb T^3} P_*(E,Z)\,d\mu(Z)\,dE .
$$

First, the $o(1)$ term disappears by dominated convergence along any sequence of distances tending to infinity, discarding the union of their null exceptional sets. Next, $P_*$ is measurable in energy and continuous in the phases at almost every energy. Its Fejér polynomials in the three phases converge uniformly there, with the error bounded by two. Integrated against $|f|^2$, the uniform error thus tends to zero independently of $d$. A nonconstant Fourier character has phase $d\sum_{n=0}^2 m_n k_n(E)$ for a nonzero integer vector $m$. The sum is analytic and nonconstant. Otherwise expanding its derivative at large $E$ gives $\sum m_n n^j=0$ for $j=0,1,2$, forcing $m=0$. There are only finitely many critical points on $I$. On each monotone piece a change of variable and the Riemann–Lebesgue lemma eliminate this character for any integrable weight. Only the torus average remains.

Finally, expand $x$ in its convergent geometric series. Under $Z\mapsto e^{i\theta}Z$ the successive terms of $C_B(Zx,0)$ acquire degrees $1,3,5,\ldots$ and so are orthogonal in the phase average. Keeping just the first gives

$$
\int_{\mathbb T^3} P_*(E,Z)\,d\mu(Z)
\ \ge\ \int_{\mathbb T^3}\|C_B(Zt_A e,0)\|^2\,d\mu(Z)
\ =\ q(E)p(E+\delta).
$$

Only $00$ and $10$ leave A on this first transmission, and the first has zero guided probability at B. Both factors on the right are positive almost everywhere. This proves the claimed bounds while retaining interference between paths with the same accumulated phases.
