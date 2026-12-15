# Two independent chains at full coupling

[Study overview](README.md) · [Prior shared-chain limit](../HDBLAST_SEPARATED_20261215/distance.md)

**Result.** Each chain has strictly positive outgoing probability for every finite gap, including contact. The two probabilities add to strictly less than one. As the gap grows, their **packet** limits equal the two local contributions in the earlier shared-chain calculation. These contributions now describe distinguishable exits.

Thus the common moving particle can link the two reactions even when each region has its own environment. Neither the finite-gap probabilities nor the signal for a monochromatic input have been equated between the two models.

## Model and scope

Let $T=-\partial_x^2/M$, $M=20$, $\delta=1/8$, $L=9.7$. A and B denote intervals $[0,L]$ and $[L+d,2L+d]$ with $d\ge0$. Write $J_i$ for spatial restriction to interval $i$ in local coordinates and $J_i^*$ for zero extension. Write $\chi_i=J_i^*J_i$. The bit occupations $N_A=a$ and $N_B=b$ have sum $N$ and flips $X_A,X_B$. The Hamiltonian is

$$
H=T-\delta N+h_A+h_B+\sum_{i=A,B}\chi_i X_i R_i,\qquad
R_i=2|0_i\rangle\langle0_i|-1 .
$$

Each $h_i$ acts on a separate half-line with unit bonds and diagonal $1/8,65/8,65/8,\ldots$. The site-zero vector is cyclic. Use its [spectral representation](../HDBLAST_BAND_20261215/bath.md) in $L^2(\mu)$ with site zero represented by the constant one, and ground state $g=\mathbf1_{\{0\}}/\sqrt w$. Here

$$
w=63/64,\quad \mathcal B=[49/8,81/8],\qquad
d\mu(s)=w\,d\delta_0(s)+\rho(s)\,ds,\qquad
\rho(s)=\frac{\sqrt{1-((s-65/8)/2)^2}}{8\pi s}
$$

on the band and zero density elsewhere. Put both chains in their ground states. Take any fixed normalized energy amplitude $f$ supported on $I=[4.98,5.02]$, incident from the left in state $e_{00}$. The outgoing time limit precedes the distance limit. We prove results for this input without assuming completeness for every possible incoming channel.

## Which chain escapes?

Define the operators

$$
D=T-\delta N-\chi_A X_A-\chi_B X_B,\qquad
K_i=D+h_i+2\chi_i |0_i\rangle X_i\langle0_i| .
$$

When a disturbance travels away along chain A, its amplitude at site zero vanishes at late times. The rest of the state then evolves under **$K_B$**, including the B chain and the static term $-\chi_A X_A$. In particular, replacing the B chain with its ground expectation would generally change the outgoing modes.

All operators are self-adjoint on the kinetic domain. Both $D$ and $K_i$ are bounded below by $-5/4$ since the intervals have disjoint interiors. Each has only finitely many levels below $-1.10$. For $D$ this follows from its essential threshold $-1/4$. For $K_i$, split the chain into ground and band. The band compression is bounded below by $49/8-5/4$. The ground compression is a finite-channel spatial operator with bounded, compactly supported potential and essential threshold $-1/4$. The off-diagonal terms are relatively compact with respect to this direct sum. They restrict to a finite interval through finite-rank chain maps after resolvents bounded into the spatial $H^2$ domain. Local Sobolev compactness applies.

For plane incidence of amplitude one at energy $E$, let $\Psi_E$ be the outgoing stationary solution with this input. Define the endpoint source on slab $i$ by

$$
j_i=2X_i J_i\langle0_i|\Psi_E\rangle .
$$

Its remaining chain index is the other chain's energy. Let $\Pi_\beta(K_j)$ be the orthogonal projection onto a bound level of $K_j$, with $j$ the other region. Set $v=2\sqrt{ME}/M$. We will prove the flux formula

$$
P_i(d,E)=\frac{2\pi}{v}\sum_{\beta<-1.10}
 \rho(E-\beta)\,
 \big\|\Pi_\beta(K_j) J_i^* j_i\big\|^2 .
\tag{1}
$$

All quantities are taken at the specified gap. Only terms with $E-\beta\in\mathcal B$ contribute since $E-49/8\le-1.105$. The projection in (1) uses an outgoing boundary value. Individual stationary fields in the spectator variable need not be square integrable on the real band. The contour prescription below includes their pole contributions.

## Endpoint equations and the outgoing contour

Use $z$ in the upper half-plane and the branch of the free kernel with decaying outgoing waves. Write $s,t$ for the A and B energies. Let $u=w\Psi(0,0)$ be the normalized ground component in space, and set $F=(T-\delta N-z)^{-1}$. The equations in the ground channel and off it are

$$
\begin{aligned}
u &= u_{\rm in}+F\sum_i J_i^*(X_i J_i u-wj_i(0)),\\
\Psi(s,t)&=-(D+s+t-z)^{-1}
 \left(J_A^*j_A(t)+J_B^*j_B(s)\right),\quad (s,t)\ne(0,0).
\end{aligned}
\tag{2}
$$

Here $u_{\rm in}=e^{i\sqrt{Mz}x}e_{00}$. For $j_A(t)$ integrate $\Psi(s,t)$ against $d\mu(s)$ and apply $2X_A J_A$. Use the exchanged rule for $j_B$. In the first line solve only for the slab restrictions, recovering the exterior fields afterward.

Deform each continuous integration interval to the same simple arc $C$ from the low to the high edge strictly below the real line in its interior. One choice is $65/8+2\cos(k+i\alpha\sin k)$ for $k$ descending from $\pi$ to zero, $0<\alpha<1$. This keeps real parts within the band since $|\cos k|\cosh(\alpha\sin k)\le1$ by $\tanh u\le u$ for $u\ge0$. Use the continuation of $\rho$ from inside the band, integrating $\rho(s)\,ds$ with its complex sign. Keep the atom at zero fixed. Write $d\mu_C$ for this combined rule. For large positive $\operatorname{Im}z$ the substitution follows directly by iteration. In (2) all resolvents are small uniformly on the swept contours, apart from the direct algebraic dependence of $j_i(0)$ on $u$, which is triangular. Each integral in the convergent expansion deforms by Cauchy's theorem, with integrable edge behavior. The same argument applies with one spectator variable held real.

For clarity, the atom equation on slab A reads

$$
j_A(0)=2X_A\left[J_Au-J_A b(z-D)J_A^*j_A(0)
-\int_C J_A(D+s-z)^{-1}J_B^*j_B(s)\rho(s)\,ds\right],
\quad
b(\xi)=\int_{\mathcal B}\frac{\rho(s)}{s-\xi}\,ds .
$$

The ground component contributes $J_Au$ here because the spectator coordinate is fixed at zero, and the active ground atom has weight $w$. We give details of invertibility and continuation, since shifting the energy by a spectator can encounter a bound pole.

Use $L^2$ in the slab variables and $L^2(C,|\rho(t)\,dt|)$ for the continuous spectator variables. For $t\in C$ the multiplier on $j_A(t)$ after moving its own term to the left is

$$
1+2X_A W_A(t),\qquad
W_A(t)=J_A\int (D+s+t-z)^{-1}\,d\mu_C(s)\,J_A^* .
$$

The integration defining $W_A$ can be returned to the physical spectrum, since two band energies have sum at least $2(49/8)$ in real part. With $L_A=J_A\langle0_A|$, the inverse is

$$
1-2X_A L_A(K_A+t-z)^{-1} L_A^* .
$$

This is the resolvent identity for the endpoint perturbation. Both expressions are regular for $\operatorname{Im}z>0$. They remain uniformly bounded in $t$ in a neighborhood of any real $E\in I$ excluding the shifts of $D$ and $K_A$ levels by the two band edges. At the ends of $C$ one uses $E-t<-1.10$. In its interior $\operatorname{Im}(E-t)>0$. The B rule is identical.

For the atom spectator, the diagonal band term uses $J_A b(z-D)J_A^*$, with $b$ continued from above. This is compact and locally analytic across the same regular energies by the contour formula. The restricted ground resolvent uses the outgoing kernels of $F$. It is compact and continues across $I$.

All off-diagonal endpoint integrals use spatially restricted resolvents of $D$ with at least one band argument. These are compact on slab space and continuous in operator norm in the contour parameters. Hence the corresponding integral operators, including maps to or from the discrete atom, are compact by approximation with finite sums of finite-rank kernels. The direct dependence of $j_i(0)$ on $u$ is kept in the triangular part. After inverting this part and the continuous multipliers the system is identity plus compact.

Analytic Fredholm inversion now continues the solution from large imaginary energy through the upper half-plane and locally across $I$ except for finitely many thresholds and isolated exceptional points away from them. For the physical field the continuation in the open upper half-plane is fixed by the restriction of $p_z-(H-z)^{-1}(H-T+\delta N-h_A-h_B)p_z$, where $p_z=u_{\rm in}g_Ag_B$. The forcing in the resolvent is compactly supported. The contour expressions for physical quantities agree with this solution for large imaginary energy, hence throughout by continuation. Statements at real energies below use only regular points.

## Reconstructing the escaping packets

For real $t$ on the B band write

$$
\begin{aligned}
M_A(t,z) &= \int_C J_A(D+s+t-z)^{-1}J_B^* j_B(s)\rho(s)\,ds ,\\
F_A(t,z)(s) &=
 -\mathbf1_{\{0\}}(s) J_B^* j_B(0)
 +J_A^*2X_A M_A(t,z),\\
U_A(t,z)&=(K_A+t-z)^{-1}F_A(t,z).
\end{aligned}
\tag{3}
$$

The second term of $F_A$ is constant in the A energy $s$. Exchange the letters and variables to define $U_B(s,z)$. The physical field away from the double ground component is precisely

$$
\mathbf1_{\mathcal B}(t)U_A(t,z)(s)+\mathbf1_{\mathcal B}(s)U_B(s,z)(t).
\tag{4}
$$

Indeed for large imaginary energy first return the contours to the real bands. In the sector $t>0$, allocate to $U_A$ the term from $j_A(t)$ in (2) for all $s$, and the term from $j_B(s)$ only at $s=0$. This gives $j_A(t)=2X_A(L_A U_A-M_A)$, and substitution gives (3). The other allocation accounts for exactly the remaining terms. The continuation argument above proves (4) for the physical solution in the upper half-plane. This step avoids mistaking poles of $D$ for final outgoing modes.

Near a regular real energy the numerator $F_A(t,z)$ is smooth in real $t$ and analytic in $z$. The only singular terms in $U_A$ come from the finitely many denominators $\beta+t-z$ below the cutoff. The remaining resolvent has a uniform gap of at least $49/8-1.10-5.02=0.005$. For each contributing $\beta$, at $t=E-\beta$,

$$
\Pi_\beta(K_A)F_A(t,E)=-\Pi_\beta(K_A)J_B^*j_B .
\tag{5}
$$

To see this, a normalized bound vector $y$ of $K_A$ at $\beta$ has on the A band

$$
y(s)=-(D+s-\beta)^{-1} J_A^*2X_A L_A y.
$$

Pair this with $J_B^*j_B(s)$ using $d\mu_C(s)$. Continue the **bra** from the real interval, using the displayed resolvent at $s$ in the row vector, without conjugating the contour parameter. This continuation has no singularity in the deformation region. The continuous part of the pairing is $-\langle 2X_A L_A y,M_A(E-\beta,E)\rangle$. The atom contributes $w\langle y(0),J_B^*j_B(0)\rangle$. These are exactly the negative of the two terms in (3) projected on $y$. More generally this contour pairing coincides with the upper boundary of the physical projection since they agree for large imaginary $z$.

**Site expansion check.** Equivalently one can evaluate the bra by summing over sites of the remaining chain. Write $y_n$ for the site amplitudes of the same exact bound state. Away from site zero they satisfy

$$
y_{n+1}+(D+65/8-\beta)y_n+y_{n-1}=0.
$$

Since $D+65/8-\beta\ge7.975$, the spectral theorem and square summability select the decaying root in each fiber, so $\|y_n\|\le0.128^n\|y_0\|$. On the deformed arc, the site polynomials $p_n$ representing $|n\rangle$ in $L^2(\mu)$ have $p_0=1$, $p_1=s-1/8$ and $p_{n+1}=(s-65/8)p_n-p_{n-1}$. With $s=65/8+2\cos\theta$ they equal $U_n(\cos\theta)+8U_{n-1}(\cos\theta)$, using second-kind Chebyshev polynomials and $U_{-1}=0$. Their finite exponential sums imply $|p_n|\le(n+1+8n)e^{n\alpha}$. At the atom $p_n(0)=(-1/8)^n$. Thus $\sum_n p_n(s)\langle y_n|$ converges absolutely in norm on the contour, and by continuation agrees with the displayed bra. This controls expansion of the exact mode. Errors in finite-section eigenvectors require separate checks.

## Packet limits and energy normalization

For smooth $f$ supported compactly in regular energies, superpose the stationary fields with weight $e^{-iE\tau} f(E)/\sqrt{2\pi v(E)}$ at time $\tau$, using upper boundary values. For a smooth compactly supported numerator $a(E)$, the integral of $e^{-iE\tau}a(E)/(b-E-i0)$ tends to zero in the past and equals $2\pi i e^{-ib\tau}a(b)+o(1)$ in the future. This follows by writing the denominator's inverse as $i\int_0^\infty e^{i(E-b)u}du$ with convergence factor and using Fourier inversion. The tail errors are uniform for the compact family in (3) by the bounds on energy derivatives. Smooth remainder terms decay in norm by integration by parts.

Thus (4) vanishes in norm in the past. In the future its first term is the sum of outgoing B-chain packets with A bound under $K_A$. Each term is the projected numerator in (5) at $E=\beta+t$, multiplied by $2\pi i e^{-i(\beta+t)\tau} f(\beta+t)/\sqrt{2\pi v(\beta+t)}$. Distinct levels here are orthogonal. The other term gives outgoing A-chain packets with B bound under $K_B$. The escaping part has vanishing norm at any fixed site of its outgoing chain by Fourier decay on a bounded band. The two families become orthogonal in the limit. Their cross products occur only on the double band and integrate an $L^1$ function against $e^{i(t-s)\tau}$ up to a constant phase depending on the two levels. Apply the Riemann–Lebesgue lemma. Neither family has any double ground component.

The first line of (2) has the usual free packet limits, by integration by parts on the wrong exterior side for each plane wave and decay on the finite interior. This superposition solves the Schrödinger equation. In detail the stationary equations hold distributionally in energy on every compact spatial set by the upper limits above. The integrals and their time derivatives are square integrable globally by the pole bounds and the exterior free Fourier formulas. The equation then puts the packet in the kinetic domain, since the remaining operators are bounded. Uniqueness and the incoming norm limit identify the exact evolution. Squaring these amplitudes against $\rho(t)\,dt$ gives (1), and norm conservation for arbitrary such $f$ gives the pointwise identity almost everywhere

$$
P_A(d,E)+P_B(d,E)+P_{\rm free}(d,E)=1 .
\tag{6}
$$

Here $P_{\rm free}$ sums the two exterior probabilities with velocity factors. Density extends the limits and integrated identities to every normalized $f$ specified above. **An operational meaning of escape.** Let $Q_{i,m}$ project onto sites $n>m$ in chain $i$ and let $\psi(\tau)$ be the packet. Then

$$
\lim_{m\to\infty}\limsup_{\tau\to\infty}
\left|\,\|Q_{i,m}\psi(\tau)\|^2
 -\int_I |f(E)|^2 P_i(d,E)\,dE\right|=0,\qquad
\lim_{m\to\infty}\limsup_{\tau\to\infty}
 \|Q_{A,m}Q_{B,m}\psi(\tau)\|^2=0 .
$$

Each emitted packet leaves every fixed finite set on its outgoing chain. On the other chain it stays within the finite span of the remaining-system bound states, whose site tails vanish uniformly on the unit ball of that span. The free part has both chains in their ground states. These facts give the two statements by the triangle inequality. The limsup allows residual oscillations at fixed cutoff. Simultaneous occupancy of the two spectral bands is possible despite zero asymptotic probability of escape down both chains in one outcome.

## Both chains are excited with positive probability at finite distance

We prove that the lowest level of $K_B$ is fed by the A endpoint source. Swapping A and B gives the other exit. Write $\beta=\inf\sigma(K_B)$. A first Dirichlet sine on A, the minimizing A-bit vector, the B bit converted and the B chain in its ground state give

$$
-5/4\le\beta\le -(3+\sqrt{257})/16+\pi^2/(ML^2)<-1.18 .
$$

Consequently $E-\beta$ lies strictly inside the band throughout $I$. To show this mode couples we need a nonzero projection, including the B chain's internal structure.

**Positivity at the incident face.** Change signs on alternate sites of B so that its bonds are $-1$ and $g(n)=\sqrt w\,8^{-n}$. Reverse the sign of the converted B bit so the B interaction is $-\chi_B R_B X_B$. Use the two $X_B$ coordinates $v_+,v_-$ chosen so that the occupation components of a vector $y$ in the new sign convention are

$$
y_{b=1}=(v_++v_-)/\sqrt2,\qquad y_{b=0}=(v_+-v_-)/\sqrt2 .
$$

In these coordinates $-\delta N_B$ has all four entries $-\delta/2$. All off-diagonal terms of $K_B$ are now nonpositive, including the A flip. There is a ground minimizer nonnegative componentwise by taking absolute values. Its components are strictly positive at all finite positions. To verify this, move the diagonal spatial terms to a common operator $T+c$ with $c$ large enough to leave nonnegative forcing in each equation at energy $\beta$. Its strictly positive kernel makes any nonzero component positive everywhere. The graph of site bonds, B mixing and the A flip on an interval of positive length is connected.

For site index $n$ let $v_n$ denote all four components there. The diagonal site block $D_n$ of $K_B$ includes the kinetic operator and the bit mixing. For $n\ge1$, $D_n-D_0$ is diagonal with entries at least $8-2=6$. We have $(D_0-\beta)v_0=v_1\ge0$. On the tail $n\ge1$ the sequence $c_n v_0$, $c_n=4^{-n}$, is therefore a supersolution with boundary $v_0$ at zero, since $6c_n\ge c_{n-1}+c_{n+1}$. The tail compression minus $\beta$ has positive lower bound by the chain band bottom and the potential norm. Its inverse preserves nonnegativity, for example by minimizing the strictly convex quadratic functional for nonnegative forcing and taking absolute values. This proves $v_n\le4^{-n}v_0$ componentwise. In particular, for each A bit,

$$
\langle g,R_B y_{b=1}\rangle
\ \ge\ \sqrt w\,y_{b=1}(n=0)
\left(1-\sum_{n\ge1}32^{-n}\right)>0.
$$

Return to the equation for $b=0$ and project on $g$. The resulting A-bit vector $u_0=\langle g,y_{b=0}\rangle$ satisfies

$$
(T-\delta N_A-\chi_A X_A-\beta)u_0
=\chi_B\langle g,R_B y_{b=1}\rangle .
$$

The left operator is positive since the spatial one-bit minimum is bounded below by $-(1+\sqrt{257})/16>\beta$. Its inverse preserves positivity, by the same form argument, and both components are strictly positive everywhere by the scalar kernels. In particular the overlap of $y$ with $g_B X_A e_{00}$ at A's left face is nonzero. This overlap is unchanged by the converted B sign choice.

**Coupling the wave to the level.** Let $\ell_i$ be the left face coordinate of slab $i$. For the lowest bound vector of $K_j$ with $j\ne i$, consider the scalar analytic function

$$
\mathcal F_i(z)=\langle y,J_i^*j_i\rangle
$$

in the upper half-plane, using physical energies for the spectator in this inner product. The preceding contour argument gives local continuation from above through regular real energies. To see it is nontrivial even if $i$ is the second slab, continue to $z=-r$ well below the spectra and put $\kappa=\sqrt{Mr}$. The free kernel on the whole finite interaction region is

$$
\frac{M}{2}Q^{-1}e^{-Q|x-y'|},\qquad
Q=\sqrt{M(r+h_A+h_B-\delta N)} .
$$

Since the internal operator is bounded, $Q=\kappa+O(\kappa^{-1})$ in operator norm. Conjugation by $e^{\kappa x}$ on $[0,2L+d]$ bounds this kernel by $O_d(1/\kappa)$ uniformly. Inverting the resulting small integral operator for fixed $d$ shows that throughout both slabs

$$
\Psi_{-r}(x)=e^{-\kappa x}
  \big(g_A g_B e_{00}+O_d(1/\kappa)\big)
$$

in internal norm. The continuous bound vector at the left edge then gives

$$
\lim_{r\to\infty}\kappa e^{\kappa\ell_i}\mathcal F_i(-r)
=2\sqrt w\,\langle y(\ell_i),g_j X_i e_{00}\rangle\ne0 .
$$

Thus the scalar can vanish only at isolated regular energies. The flux weight in (1) is strictly positive for this level. This proves strict positivity in both chains for every normalized packet, with no uniform numerical lower bound from this argument. The free probability is also positive almost everywhere. For example the plane transmission amplitude in the unchanged occupation, with its free phase removed, tends to one at $z=r+i$ as $r\to\infty$ by the $O_d(1/\sqrt r)$ free kernel estimate on the same finite interval. Its continuation cannot vanish identically. Together with (6) this gives the strict upper bound on the sum.

## The large-gap limit at full coupling

The full finite-gap problem uses a separate chain for each region. We now show where the earlier [three-phase formula](../HDBLAST_SEPARATED_20261215/distance.md) enters. In this section a fixed regular $E$ excludes the thresholds and isolated exceptional energies of the isolated slab problems, including levels shifted by spectator band edges. This discards only a null set.

**Convergence on the deformed contour.** On a non-ground crossing the spatial resolvent of $D$ in (2) has parameter in the compact set

$$
\mathcal S_E=(E-C)\cup(E-C-C).
$$

Every point here is separated from the spectrum of $T-\delta N$ and from those of the isolated operators $D_i=T-\delta N-\chi_i X_i$, after the stated exclusions. Indeed nonreal parameters are in the upper half-plane, and the only real ones are at sums of endpoints or single endpoints. Let $J$ restrict jointly to the two translated intervals, $X=\operatorname{diag}(X_A,X_B)$ and $F_d(\xi)=J(T-\delta N-\xi)^{-1}J^*$. Then

$$
J(D-\xi)^{-1}J^*=(1-F_d(\xi)X)^{-1}F_d(\xi).
$$

The free cross terms vanish exponentially, uniformly on $\mathcal S_E$, by the decaying spatial kernels. The limiting inverse exists uniformly on this compact set by the isolated resolvent identities. In particular even at real endpoints, for sufficiently large $d$ the same inversion constructs the full resolvent there. The restricted resolvents converge in operator norm to their isolated diagonal blocks with vanishing cross terms.

At the continuous spectator arguments this also gives norm convergence of the diagonal multipliers. Their limiting inverses exist by the isolated versions of the $K_i$ identity, retaining the other bit and removing the distant interaction. The atom equations keep the same local contour integrals as for one slab with one active chain. All cross terms except the both-ground free kernels go to zero in operator norm. In the limiting system the continuous spectator fields solve homogeneous, invertible equations, hence vanish. The ground and atom equations reduce to the two isolated physical scattering systems joined by free ground propagation.

**Connecting the free waves.** Let $r_i,t_i$ be the flux-normalized matrices for reflection and transmission at isolated slab $i$ with the other bit fixed in each sector. The other chain stays in its ground state there. Slab symmetry gives the free scattering matrix and defect operator

$$
S_i=\begin{pmatrix}r_i&t_i\\t_i&r_i\end{pmatrix},\qquad
C_i=(1-S_i^\dagger S_i)^{1/2}.
$$

These are precisely the isolated objects in the [shared-chain proof](../HDBLAST_SEPARATED_20261215/distance.md). The norm squared of $C_i$ applied to the pair of incident vectors gives outgoing chain flux. At almost every $E$, $t_i$ is invertible and $\|r_i\|<1$ by the isolated high-energy transmission and contraction argument there. Define

$$
e=e_{00},\qquad Z=\operatorname{diag}(z_0,z_1,z_1,z_2)
$$

in order $00,01,10,11$, with $z_n=e^{id k_n(E)}$, $k_n=\sqrt{M(E+\delta n)}$. The pure ground kernels factor across the gap with this phase matrix. Allow the three phases to range over their full torus. The right-going and left-going vectors in the gap are

$$
x=(1-r_A Zr_B Z)^{-1}t_Ae,\qquad y=r_B Zx .
$$

The limiting system is invertible uniformly over the phases. It is an invertible local system plus finite-rank ground cross terms, and homogeneous inputs force both gap waves to vanish by the reflection norm bound, then all fields vanish by local uniqueness. Continuity on the compact torus gives uniformity. Consequently the exact endpoint fields converge to the limiting ones evaluated at the actual phases, with an $o(1)$ error at fixed regular $E$. In particular $j_i$ on the continuous spectator contour tends to zero in the stated $L^2$ norm. The atom $j_i(0)$ approaches the solution of the isolated atom equation with local inputs $(e,Zy)$ at A or $(Zx,0)$ at B, using the same incoming normalization throughout. For plane amplitude one in $e_{00}$ these local flux vectors acquire the common factor $\sqrt v$.

**Identifying the limit separately for each chain.** In (1) for chain $i$ the continuous part of the spectator pairing tends to zero. To bound all levels at once, let $j$ again be the other slab. There is a uniform bound on the number of $K_j$ levels below $-1.10$, counting multiplicity. To see it, impose Neumann cuts at the interval faces and use the form lower bound $T+h_j-5/4$ on each slab and $T+h_j-1/4$ outside. Only finitely many Neumann modes tensored with the ground state on two intervals of fixed length and the four bits can lie that low. Each normalized bound vector on the spectator contour is bounded in spatial norm uniformly in $d$ and $\beta$ by its band representation after (5). Indeed $\operatorname{Re}(D+s-\beta)$ is strictly positive there, and $\|L_j\|\le1$. Cauchy–Schwarz bounds the contribution from the continuous spectator integral by a constant times the vanishing contour norm. These estimates also control the mixed terms after squaring.

It remains to evaluate (1) replacing $j_i$ with $\mathbf1_{\{0\}} j_i(0)$ in the spectator variable. Write $B_i a=g_j J_i^* a$ and extend $\rho$ by zero off the band. The result for plane amplitude one is

$$
P_i(d,E)=\frac{2\pi w}{v}
\langle j_i(0), B_i^*\rho(E-K_j) B_i j_i(0)\rangle + o(1).
\tag{7}
$$

On the support of this spectral weight only the listed bound levels can occur. In the coordinates of slab $i$,

$$
B_i^*\rho(E-K_j) B_i \longrightarrow J_i\rho(E-D_i)J_i^*
$$

in norm. For nonreal resolvents compare $K_j$ to $D_i+h_j$. Their difference is a potential of norm one on the distant slab $j$. The map $(D_i+h_j-\xi)^{-1}B_i$ has ground spectator and is compact by spatial localization of the input and adjoint local Sobolev compactness. Restriction of its output to the receding slab therefore has norm tending to zero. The resolvent identity gives convergence of the compressed resolvents. The spectral calculus now gives the claim since $\rho(E-\cdot)$ is continuous and vanishes at infinity, and the span of nonreal resolvents is uniformly dense in that class by Stone–Weierstrass. This avoids tracking individual modes through nearby thresholds or degeneracies.

In the isolated limit $\sqrt{w}\,j_i(0)$ is exactly the one-chain endpoint source, since the spectator ground wave has value $1/\sqrt w$ at its atom. By the [single-chain flux formula](../HDBLAST_PARTITION_20261215/late.md), (7) thus gives

$$
P_A(d,E)=\|C_A(e,Zy)\|^2+o(1),\qquad
P_B(d,E)=\|C_B(Zx,0)\|^2+o(1).
\tag{8}
$$

The local vectors here use unit incident flux, equivalently dividing all plane-amplitude-one currents by $v$. Equation (8) retains the actual gap phases. It makes no assertion that either right-hand side settles at one energy.

## How quickly can the nonpropagating correction shrink?

A sharper comparison at fixed regular energy follows from the same argument. Define

$$
\kappa(E)=\sqrt{M(49/8-E-1/4)},\qquad \epsilon_d=e^{-\kappa(E)d} .
$$

This rate compares the full probability to the ground-channel cascade **at the actual gap phases**, with all local interactions retained.

For $\xi\in\mathcal S_E$, the free cross kernels are $O_E(\epsilon_d)$ in operator norm. Indeed every spatial decay exponent $\sqrt{M(-\xi-\delta n)}$ has real part at least $\kappa(E)$ since $n\le2$. In the restricted resolvent formula the diagonal blocks of $F_d$ do not depend on $d$. Expand about the direct sum after factoring out the uniformly bounded isolated inverses. Each cross term uses at least one crossing, and a correction to a diagonal block requires at least two. Thus the restricted resolvent of $D$ has cross blocks $O_E(\epsilon_d)$ and diagonal errors $O_E(\epsilon_d^2)$ uniformly on this set.

Group the unknowns into the free field restrictions and atom sources on one side, continuous spectator sources on the other. Each coupling between the two groups uses a cross resolvent. The continuous equations have no direct incident term and their inverse stays bounded. Eliminating them adds an $O_E(\epsilon_d^2)$ correction to the first group. Its local contour terms already have diagonal errors of this order, and ground propagation retains its exact phases. Uniform inversion of the limiting system yields $O_E(\epsilon_d^2)$ errors in the atom sources and free outputs and $O_E(\epsilon_d)$ continuous sources. By (6) the total probability differs from the sum of the two leading terms in (8) by $O_E(e^{-2\kappa(E)d})$. For a shared chain the corresponding [endpoint equations](../HDBLAST_SEPARATED_20261215/distance.md) have a direct cross resolvent integrated over the band, giving an $O_E(e^{-\kappa(E)d})$ bound by this method. These are upper bounds. Neither exponent is claimed to be optimal.

The independent bound also holds for each probability in (8). First, in the continuous part of the projection in (1), the bra restricted to the opposite slab contains $J_i(D+s-\beta)^{-1}J_j^*$ by the formula after (5). This cross resolvent is $O_E(\epsilon_d)$ uniformly for $s\in C$, $-5/4\le\beta\le-1.10$, by the same argument at parameters $\beta-s$ far below the spectrum. Combined with the continuous source bound this makes the error in (7) quadratic.

Second, for the compression in (7) use $\rho(E-K_j)=\pi^{-1}\operatorname{Im} b(E+i0-K_j)$ by the continuous density and spectral calculus. Deform the integral for $b$ to $C$ from above. To justify the limit and estimate the integral, repeat the restricted resolvent argument at $\xi=E-s$, $s\in C$, with free operator $T-\delta N+h_j$ and local potentials $-\chi_i X_i,\chi_j X_j R_j$. Its free cross bound remains $O_E(\epsilon_d)$ by the spectral theorem for $h_j\ge0$. The isolated operators are $D_i+h_j$ and the isolated $K_j$ with the distant interaction removed. Their inverses at these parameters are uniformly bounded by the same regular-energy exclusions, including the exclusions at $E-49/8$ and $E-81/8$ for both isolated operators. The isolated restricted inverses follow from their resolvent identities even with infinite chain multiplicity. The block expansion therefore gives a uniformly bounded full restricted resolvent for sufficiently large $d$ and a diagonal error $O_E(\epsilon_d^2)$. The same holds in the contour integral compressed at slab $i$. This gives the claimed separate estimates.

All constants may depend on energy. Near thresholds or singular inverses this proof supplies no uniform prefactor. It gives no exponential rate for averaging propagation phases over a packet.

## Averaging a fixed packet

Let $P_{*,i}(E,Z)$ denote the squared norm in (8) and let $d\nu$ be normalized Haar measure on the three-torus. Then

$$
\lim_{d\to\infty}\int_I |f(E)|^2 P_i(d,E)\,dE
=\int_I |f(E)|^2\int_{\mathbb T^3}P_{*,i}(E,Z)\,d\nu(Z)\,dE .
$$

In fact (6) bounds the errors for dominated convergence along any sequence of gaps going to infinity, discarding the union of its null exceptional sets. The limiting norms are continuous in the phases at almost every energy and bounded by one by flux conservation at the two slabs. Approximate them by the three-variable Fejér means, with integrated uniform error tending to zero by dominated convergence. Every nonconstant character has phase $d\sum m_n k_n(E)$ for a nonzero integer triple. The sum is analytic and nonconstant. Otherwise its derivative expanded at high energy gives $\sum m_n n^j=0$ for $j=0,1,2$, an invertible Vandermonde system. On the finitely many monotone subintervals, a change of variables and the Riemann–Lebesgue lemma eliminate this character. The equality of the two single-conversion phases is essential.

Both packet limits are positive. For B the first transmission term alone gives the earlier strictly positive lower bound $q(E)p(E+\delta)$ in the phase mean almost everywhere. Here $q$ is the isolated free transmission probability with conversion and $p$ the one-donor guided probability. The first traversal is orthogonal in the phase mean to all later ones by total phase degree. For A, incidence $e$ alone gives no guided amplitude, since one donor at $E$ is below the opening. The first return term is $C_A(0,Zr_B Zt_A e)$. Its $z_0z_1$ coefficient comes only from unchanged transmission through A followed by reflection with B converted. The other first-transmission state $10$ cannot reflect at B into $00$. This coefficient has squared norm

$$
|(t_A)_{00,00}|^2 |(r_B)_{01,00}|^2\,p(E+\delta)>0
$$

almost everywhere by the isolated transmission, [reflected conversion](../HDBLAST_PARTITION_20261215/selection.md) and shifted-channel results. Later returns have higher total degree. The sum of the two limiting probabilities is strictly less than one since the free output $t_B Zx$ is nonzero at every phase for regular energies with both transmissions invertible.

Adding the two limits recovers the **same total large-gap packet limit** as for the shared chain, although the finite-gap operators differ. The proof takes no small-coupling expansion. It needs neither dephasing after each crossing nor a claim of arbitrarily fast propagation. It supplies no numerical convergence distance or lower bound uniform over incident packets.
