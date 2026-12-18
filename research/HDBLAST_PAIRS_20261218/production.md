# A freely separating pair can leave either donor

HDblast · 15 December 2026 · Preliminary scattering argument · [Hamiltonian and confinement estimate](mobile_bounds.md)

**Claim.** In the mobile model, each of four outcomes has strictly positive outgoing probability for every normalized incident energy packet in $[4.999,5.001]$. Pick A or B as the donor of the only pair and pick reflection or transmission of the moving source. In each outcome the pair separates freely in its relative coordinate, the other donor is unchanged, and both environment chains are in their free ground states. Even a chosen smooth, nonnegative outgoing relative momentum profile inside an open band suffices, as specified below.

This holds for any fixed finite gap and fixed finite $J>0$. In particular, for $J\ge0.0615$ it coexists with the exponential confinement of the two environment coordinates. The theorem provides no useful lower bound on size. It does not identify a temperature or a macroscopic plasma.

## Setting and normalization

Use the [mobile Hamiltonian](mobile_bounds.md) with source mass 10, $M=20$, $L=9.7$, $d\ge0$, $\delta=1/8$ and unit conversion strengths. Write

$$
 H=H_0+V,\qquad H_0=-\partial_x^2/M+H_{\rm int},\qquad
 H_{\rm int}=b_{J,A}+b_{J,B}+h_A+h_B,
 \qquad V=\chi_A X_A R_A+\chi_B X_B R_B .
$$

Here $H_{\rm int}$ is bounded for fixed $J$. The interaction is a bounded multiplication operator in $x$ supported on $\mathcal S=[0,L]\cup[L+d,2L+d]$, and $\|V(x)\|\le1$ almost everywhere. Let $u_0$ have both donors in $D$ and both chains in their normalized ground state $g$. Its internal energy is zero. On the half-line of a converted donor, the sine transform has kernel $\sqrt{2/\pi}\sin(m\theta)$ at relative site $m\ge1$. The transformed free energy is

$$
 \omega(\theta)=2J(1-\cos\theta)-\delta,\qquad 0<\theta<\pi .
$$

Let $I=(4.999,5.001)$. Fix one donor $i$ and a sign $\sigma\in\{-1,+1\}$ indicating the free source direction. Choose $\phi\in C_c^\infty(0,\pi)$ real and nonnegative, with $\|\phi\|_2=1$ and $\max_{\mathrm{supp}\,\phi}\omega<4.999$. Such profiles exist at every finite $J>0$. For $z$ in the upper half-plane define

$$
 k_b(z)=\sqrt{M(z-b)},\quad v_b(z)=2k_b(z)/M .
$$

Use the square root with positive imaginary part and positive real boundary value above $b$. Roots of $v_b$ continue from the positive value as well. At real $E\in I$ the incoming and outgoing generalized waves are

$$
 p_E(x)=\frac{e^{ik_0(E)x}}{\sqrt{2\pi v_0(E)}}u_0,\qquad
 q_E(x,\theta)=
 \frac{\phi(\theta)e^{i\sigma k_{\omega(\theta)}(E)x}}
 {\sqrt{2\pi v_{\omega(\theta)}(E)}} .
$$

The second formula uses the chosen donor's sine representation, with the spectator in $D$ and both environments in $g$. Set the wave to zero outside the support of $\phi$ without evaluating the denominator there. Write $J_p f=\int_I p_E f(E)\,dE$, and similarly $J_q$. These maps are isometries from $L^2(I,dE)$ to orthogonal free subspaces. This follows by Fourier transformation in $x$, with $dE=v_b\,d|k|$ at each internal energy, and by the normalization of $\phi$. The free time evolution multiplies the energy amplitudes by $e^{-itE}$.

## Channel wave operators

Let $W_\pm$ denote the limits of $e^{itH}e^{-itH_0}$ as $t\to\pm\infty$ on the free subspaces just specified. Both limits exist. For a smooth energy amplitude compactly supported in $I$, the free wave and its restriction to $\mathcal S$ are understood in the internal Hilbert norm at each $x$. Integration by parts in $E$ gives arbitrarily fast time decay on $\mathcal S$, uniformly in the spectator variables and on the chosen $\theta$ support. Thus $V e^{-itH_0}$ applied to either free packet is time integrable. Integrating the derivative of $e^{itH}e^{-itH_0}$ gives the limits. Density extends them to isometries on the closed sum of the specified free channels, with the time-translation intertwining property. No assertion about completeness of the full scattering system is needed.

By intertwining, the contraction

$$
 (W_+J_q)^* W_-J_p
$$

commutes with multiplication by $e^{-itE}$ for all real $t$, hence is scalar multiplication by some $s_{qp}\in L^\infty(I)$. The target is $s_{qp}(E)\ne0$ almost everywhere. A nonzero result for just one incident packet would be weaker.

## Stationary boundary formula

Use an inner product linear in the second argument. Let $p_z$ be the analytic continuation above. Use the outgoing **row** $q_z^\flat$ obtained by replacing the phase in $q_E^*$ by $e^{-i\sigma k_\omega(z)x}$ and the denominator by $\sqrt{2\pi v_\omega(z)}$, keeping $\phi$ real. This analytic row equals the ordinary bra on $I$. Only the restrictions of the generalized waves to $\mathcal S$ are needed. Put

$$
 F(z)=q_z^\flat V p_z-q_z^\flat V(H-z)^{-1}V p_z .
$$

The notation includes integration in space and the internal pairings. Every term is well defined and holomorphic for $\operatorname{Im} z>0$ because $V$ has compact spatial support. Near any compact subinterval of $I$ the restricted waves are analytic even across that interval. The resolvent estimate gives $F(E+iy)=O(1/y)$ there as $y\downarrow0$.

We show, initially in distributions on $I$,

$$
 s_{qp}=-2\pi i F(\cdot+i0).
 \tag{1}
$$

Let $f,b\in C_c^\infty(I)$ and write $b_t(E)=e^{-itE}b(E)$ and likewise $f_t$. Orthogonality of the two free channels and integration of the wave-operator derivative give

$$
 \langle b,s_{qp}f\rangle
 =-i\int_{\mathbb R}
 \langle W_+J_q b_t,V J_p f_t\rangle\,dt .
$$

Replace $W_+$ here by its Abel mean

$$
 U_y=y\int_0^\infty e^{-yu}e^{iuH}e^{-iuH_0}\,du,\qquad y>0 .
$$

These contractions converge strongly on the chosen channels to $W_+$. The integrand is dominated by $\|b\|_2\|V J_p f_t\|$, integrable in $t$. Integrating by parts in $u$ gives the exact vector formula

$$
 U_y J_q b_t=J_q b_t-\int_I
 (H-E+iy)^{-1}Vq_E\, b_t(E)\,dE .
$$

For fixed $y$, each resolvent vector is bounded on the compact energy support and $q_E$ itself is bounded on the interaction region. We may therefore integrate over $t$ against $V J_p f_t$ by Fourier inversion, using its rapid norm decay. The resulting expression for the original pairing is

$$
 -2\pi i\lim_{y\downarrow0}\int_I\overline{b(E)} f(E)
 \left[q_E^* V p_E-q_E^* V(H-E-iy)^{-1} Vp_E\right]dE .
$$

In the bracket the restricted waves can be replaced by $q_{E+iy}^\flat,p_{E+iy}$ without changing the limit. Each wave changes by $O(y)$ uniformly on compact sets. For the resolvent term use the spectral theorem. Both $y(H-E\pm iy)^{-1}$ have norm at most one and tend strongly to zero unless $E$ is an eigenvalue. The exceptional energies are at most countable. Moving the scaled resolvent to the appropriate side controls the two single-wave errors by dominated convergence, and the product of errors is $O(y)$. Every smooth compactly supported test function can be written as $\bar b f$ by choosing $b=1$ on its support. This proves (1).

## Why the distributional boundary suffices

We spell out the step to uniqueness. An analytic function with only a formal boundary expression cannot be tested for zeros of the physical scattering amplitude without control of its boundary trace.

Set $G=s_{qp}/(-2\pi i)$. Locally across the open interval, extend $F$ by zero to the lower half-plane as a distribution $U$. For a test function $\psi(x,y)$ integrate $F(x+iy)\psi(x,y)$ first in $x$, then over $y>0$. This exists near zero by writing $\psi(x,y)=\psi(x,0)+O(y)$ there. The first term is bounded after integration by the distributional convergence in (1), and the error by $F=O(1/y)$. The cutoffs $y>\epsilon$ thus converge on all test functions. Their limit is a distribution by uniform boundedness on each fixed compact test support. Integration by parts gives

$$
 \partial_{\bar z} U=\frac{i}{2}G(x)\delta_0(y),
 \qquad \partial_{\bar z}=(\partial_x+i\partial_y)/2 .
$$

For the boundary term with $\psi(x,\epsilon)$ one uses convergence for the fixed functions $\psi(x,0)$ and $\partial_y\psi(x,0)$ and the $O(\epsilon^2)$ Taylor remainder. This avoids a pointwise boundary assumption.

Take a smooth cutoff $\chi$ compactly supported in $I$ and equal to one on a smaller interval. The Cauchy integral

$$
 C(z)=\frac{1}{2\pi i}\int \frac{\chi(t)G(t)}{t-z}\,dt
$$

is locally integrable across the line and has the same $\partial_{\bar z}$ as $U$ on the smaller interval, by $\partial_{\bar z}(1/(\pi z))=\delta_0$. Thus $U-C$ is holomorphic there by the distributional Cauchy–Riemann lemma. On the upper side $C$ is the Hardy $H^2$ Cauchy projection of $\chi G\in L^2(\mathbb R)$. Its upper values converge in $L^2$ and nontangentially almost everywhere to the same trace, by the Fourier projection and Fatou boundary theorems. Adding the holomorphic remainder, the nontangential trace of $F$ agrees almost everywhere with its distributional trace $G$. A countable exhaustion covers $I$.

The Lusin–Privalov boundary uniqueness theorem now applies. A holomorphic function on the upper half-plane with nontangential limit zero on a set of positive real measure is identically zero. Hence it suffices to show that $F$ is not identically zero. The next tests take place away from the physical packet energies and assert no numerical bound on its signal there.

## A nonzero source for each exit

Use $A(z)=2\pi v_0(z)F(z)$ to remove the common plane normalization in this argument only. Equivalently multiply both the incoming column and the outgoing row by $\sqrt{2\pi v_0(z)}$. Put $c=\langle g,Rg\rangle=31/32$, $a_A=0$, $a_B=L+d$, and

$$
 h(\theta)=\sqrt{2/\pi}\,\phi(\theta)\sin\theta,
 \qquad H_\phi=\int_0^\pi h(\theta)\,d\theta>0 .
$$

The direct term in $A$ can only come from donor $i$. The other donor's conversion gives an orthogonal internal state. The direct term is exactly

$$
 c\int_0^\pi h(\theta)
 \sqrt{\frac{v_0(z)}{v_{\omega(\theta)}(z)}}
 \int_{a_i}^{a_i+L}
 e^{i(k_0(z)-\sigma k_{\omega(\theta)}(z))x}\,dx\,d\theta .
 \tag{2}
$$

**Transmission.** Take $\sigma=+1$ and $z=r+i\sqrt r$ as $r\to\infty$. The wave numbers have bounded imaginary parts and their difference is $O(r^{-1/2})$ uniformly on the chosen relative momenta. The velocity ratio tends to one. Thus (2) tends to $c L H_\phi>0$. The scaled restricted waves are bounded at each fixed finite gap, and the resolvent has norm at most $1/\sqrt r$. The correction tends to zero. This proves nontriviality for transmission with either A or B converted.

**Reflection.** Take $\sigma=-1$ and approach $z=-r$ from above, with $-r$ below the spectra of $H$ and $H_0$ and below all tested internal energies. The upper values at $-r$ are regular by local continuation of the square roots and resolvent. Put $\kappa=\sqrt{Mr}$. The two exponentials in the reflected direct term decay with rates $\kappa$ and $\sqrt{M(r+\omega)}=\kappa+O(1/\kappa)$. Uniformly on the compact support, (2) is

$$
 \frac{e^{-2\kappa a_i}}{2\kappa}
 \big(c H_\phi+O_{d,J,\phi}(1/\kappa)\big).
 \tag{3}
$$

For B even this leading term is exponentially small. An estimate of the correction solely by the resolvent norm would not resolve it. Expand the transition operator there as

$$
 V-V(H+r)^{-1}V
 =\sum_{n=0}^\infty (-1)^n V[(H_0+r)^{-1}V]^n .
$$

This converges in operator norm for sufficiently large $r$ since $V$ is bounded and $H_0$ bounded below. The free kernel is

$$
 \frac{M}{2}Q^{-1}e^{-Q|x-y|},\qquad
 Q=\sqrt{M(r+H_{\rm int})}=\kappa I+O(1/\kappa) .
$$

Its internal norm on $\mathcal S\times\mathcal S$ is bounded by $(C_1/\kappa)e^{-\kappa|x-y|}$ with $C_1$ fixed for sufficiently large $r$ at fixed $d,J$. The scaled external waves are bounded in internal norm by constants times $e^{-\kappa x}$ on $\mathcal S$.

For $n$ free kernels label the interaction positions $x_0,\ldots,x_n$ from input to output. At least one $x_j$ must belong to slab $i$. Without such an insertion every factor preserves the donor-$i$ subspace $D$, orthogonal to the selected output. The full exponential length satisfies

$$
 x_0+\sum_{m=1}^n |x_m-x_{m-1}|+x_n\ \ge\ 2x_j
$$

for every $j$. Integrate $e^{-2\kappa x_j}$ over slab $i$ and bound the other $n$ position integrals by $(2L)^n$. Summing over the possible choices of $j$ bounds the scaled term by

$$
 C_2(n+1)\left(\frac{2L C_1}{\kappa}\right)^n
 \frac{e^{-2\kappa a_i}}{2\kappa} .
$$

For $n\ge1$ the sum is smaller by a factor $O(1/\kappa)$ than the leading scale in (3). Consequently the reflected amplitude is nontrivial for either donor, including the more distant one. The estimates do not take a uniform limit in the gap.

It follows from (1) and boundary uniqueness that for **each** choice of $i,\sigma,\phi$ the corresponding multiplier is nonzero almost everywhere in $I$. The exceptional set can depend on these choices. The result does not assert a nonzero value at every particular energy.

## Free separation as a physical probability

Let $u=W_-J_p f$ for any normalized $f\in L^2(I)$. For one selected channel let $u_1$ be its orthogonal projection onto the closed range of $W_+J_q$. Then

$$
 u_1=W_+J_q(s_{qp} f),\qquad
 \|u_1\|^2=\int_I |s_{qp}(E)|^2 |f(E)|^2\,dE>0 .
$$

The four ranges for the two donors and two source signs are mutually orthogonal by free orthogonality and isometry of $W_+$. Thus none can exhaust the packet.

For a spatial interpretation choose speeds $c_x,c_m>0$ strictly below the minima of $v_{\omega(\theta)}(E)$ and $2J\sin\theta$, respectively, on $\bar I\times\operatorname{supp}\phi$. These minima are positive. Let $Q_t$ be the projection onto

* $\sigma x>c_x t$ for the moving source,
* donor $i$ converted with relative site $m>c_m t$,
* the other donor still in $D$ and both environments in $g$.

Then $\|(1-Q_t)e^{-itH}u_1\|\to0$ as $t\to+\infty$. By the wave-operator definition it suffices to prove the statement for the corresponding freely evolving packet. Change variables from $E,\theta$ to source momentum and $\theta$. Its amplitude is square integrable with compact support strictly inside the indicated speed constraints. Approximate in norm by finite sums of smooth product amplitudes with the same speed margins. For the source, repeated integration by parts in momentum gives decay outside the indicated spatial cone, with integrable squared bounds in $x$ since the phase derivative there is bounded below in magnitude by a constant times $t+|x|$. For the relative sine transform both exponential phases have derivatives $\pm m-2Jt\sin\theta$ bounded away from zero by a constant times $t$ on the $O(t)$ sites $1\le m\le c_m t$. Repeated integration by parts gives vanishing norm there as well. Unitarity passes these claims to the original amplitude.

Finally the orthogonal remainder $u-u_1$ cannot cancel this component asymptotically in the cone. Its projected cross term with $u_1$ equals minus the cross term in $1-Q_t$, which tends to zero. Thus

$$
 \liminf_{t\to+\infty}\|Q_t e^{-itH}u\|^2\ge\|u_1\|^2>0 .
$$

This conclusion includes flat energy density with arbitrary spectral phase. A single relative coordinate growing linearly in time describes separation within the model. No distribution of individual particle positions or late thermal spectrum is inferred. The proof also does not make the corresponding claim at $J=0$, where the required relative speed margin vanishes.

## Status

This argument uses the spectral theorem, Cook's wave-operator criterion, Fourier inversion, the distributional Cauchy–Riemann lemma, the Hardy-space boundary theorem and Lusin–Privalov uniqueness. The interchanges and boundary argument above avoid requiring a limiting absorption principle in the full internal operator norm. No numerical estimates of $s_{qp}$ or empirical tests are supplied. Independent review of the analytical argument remains appropriate.
