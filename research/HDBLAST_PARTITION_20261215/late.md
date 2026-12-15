# What survives at late times?

The two exits have different energy balances. A freely escaping source leaves the chain in its ground state. A source localized in the slab can keep kinetic and interaction energy while a disturbance travels down the chain. In the latter channel, **equal chain energies** determine which amplitudes can interfere.

Use $K=5$, $L=9.7$, $\delta=1/8$ and a left incident, unconverted packet in the dressed ground state $g$. Its amplitude $f$ in total energy satisfies

$$
|f(E)|^2=\mathbf 1_I(E)/|I|,\qquad
I=[4.999,5.001]\ \text{or}\ [4.98,5.02].
$$

Both packets have mean energy 5. The spectral phase is free unless specified. Work in one spin branch after the controlled reflection, with the [outgoing calculation's conventions](../HDBLAST_OUTGOING_20261215/method.md). Write $T=-\partial_x^2/(4K)$, $h=H_+-E_g$, $\chi=\mathbf 1_{[0,L]}$ and let $J$ take the chain site zero component restricted to the slab. Here $V$ includes the spatial cutoff. Set

$$
\begin{aligned}
V_\infty&=\chi(-C+\ell S),& V&=V_\infty+J^*2CJ,\\
D_x&=T-\delta N+V_\infty,& H_r&=h+D_x,\qquad \mathcal H=H_r+J^*2CJ .
\end{aligned}
$$

## The two parts of the packet

Let $p_a(E)$ be the sum of reflected and transmitted probabilities for occupation component $a$ with $N=n_a$. For unit incident plane amplitude multiply each squared outgoing amplitude by $\sqrt{1+\delta n_a/E}$. Let $D_xy_j=\beta_j y_j$ for the spatial bound modes, orthonormal on the **whole line**, including both exponential tails. Let $s_j(E)$ be the outgoing amplitude per unit incident flux in guided mode $j$, zero unless $\lambda=E-\beta_j$ lies in the chain band $B=[49/8,81/8]$. The channel construction below gives, almost everywhere,

$$
\sum_a p_a(E)+\sum_j|s_j(E)|^2=1 .
$$

Write $[F]=\int |f(E)|^2 F(E)\,dE$ and $P_j=|s_j|^2$. The table gives contributions per incident packet, with $T_j,N_j,V_j$ denoting expectations of $T,N,V_\infty$ in $y_j$.

| Quantity | Free, both directions | Guided, diagonal part |
|---|---|---|
| Probability | $[\sum_a p_a]$ | $[\sum_j P_j]$ |
| Kinetic energy | $[\sum_a (E+\delta n_a)p_a]$ | $[\sum_j T_j P_j]$ |
| Occupation | $[\sum_a n_a p_a]$ | $[\sum_j N_j P_j]$ |
| Interaction | $0$ | $[\sum_j V_j P_j]$ |
| Chain excitation | $0$ | $[\sum_j (E-\beta_j)P_j]$ |
| Total energy | $[E\sum_a p_a]$ | $[E\sum_j P_j]$ |

The free source gains $\delta n_a$ in kinetic energy on conversion. In the guided part $T_j-\delta N_j+V_j=\beta_j$, so the chain can carry more than the incident energy of that component. The negative spatial energy supplies the difference. The full balance at any time is

$$
5-\langle T\rangle=\langle h\rangle-\delta\langle N\rangle+\langle V\rangle .
$$

In particular the spatial flux deficit measures probability. Inferring a kinetic loss requires all the terms in this balance.

## Which means have a limit?

In chain energy coordinates define $a_j(\lambda)=f(\lambda+\beta_j)s_j(\lambda+\beta_j)$ on $B$. The outgoing guided state there is $\sum_j y_j a_j(\lambda)e^{-it(\lambda+\beta_j)}$. For $O=T,N,V$ add to the table's diagonal sum

$$
2\operatorname{Re}\sum_{i<j} e^{it(\beta_i-\beta_j)}
  \langle y_i,O_\infty y_j\rangle
  \int_B \overline{a_i(\lambda)}a_j(\lambda)\,d\lambda
  +o(1),
$$

where only $V$ changes to $V_\infty$. Probability and $h$ have no such terms by spatial orthogonality. The three oscillations cancel in $T-\delta N+V$ by the eigenvalue equation. For a pair let $U=B\cap(I-\beta_i)\cap(I-\beta_j)$. The integral has magnitude at most $\|a_i\|_{L^2(U)}\|a_j\|_{L^2(U)}$. It vanishes for $|\beta_i-\beta_j|\ge |I|$. Reflection about $L/2$ commutes with all three spatial operators, so opposite parities give zero even with overlapping supports.

* **Width 0.002.** The [same-parity spacings](states.md) exceed 0.010 in each setting. All entries therefore give ordinary late-time means, independently of the phase of $f$.
* **Width 0.04.** In each setting the first and third levels are even, below $-1.2$ and separated by less than 0.0396. Since $D_x\ge -13/4$ by $\|V_\infty\|\le3$, both translated intervals lie in $B$ and overlap. The chain phases cancel inside the integral, leaving a fixed frequency $\beta_i-\beta_j$. A nonzero coefficient after summing pairs at a common frequency gives a persistent beat. Overlap alone does not prove one. The phase of $f$ can now matter. The diagonal sums still give the long-time Cesàro means, since every nonzero frequency averages to zero.

For the flat phase $f=1/\sqrt{|I|}$ on $I$, the coefficient multiplying $e^{-it\Delta}$ inside the real part at gap $\Delta=\beta_j-\beta_i>0$ is

$$
\frac{2}{|I|}\langle y_i,O_\infty y_j\rangle
\int_{I\cap(I-\Delta)}\overline{s_i(E)}s_j(E+\Delta)\,dE .
$$

This follows by substituting $E=\lambda+\beta_i$. The factor two already includes the conjugate term.

## Why these are the outgoing channels

All Hamiltonians here are bounded perturbations of $T$ on its domain. The operator $J(T+1)^{-1}$ is Hilbert–Schmidt by finite slab length, finite occupation multiplicity and $\int_{\mathbb R}(1+k^2/(4K))^{-2}\,dk<\infty$. Thus $J(A\pm i)^{-1}$ is Hilbert–Schmidt for $A=\mathcal H,H_r$. Factoring the resolvent difference through $J^*2CJ$ makes it trace class. The resolvent form of the Birman–Kuroda theorem gives existence and completeness of the two wave operators on the absolutely continuous subspaces. The same proof with spatial restriction alone applies to $D_x$ and $T-\delta N$.

The site zero vector is cyclic for the half-line chain. Its [spectral measure](../HDBLAST_BAND_20261215/bath.md) has a ground atom of mass $w=63/64$ and a continuous density

$$
\rho(\lambda)=\frac{\sin k}{\pi(65+16\cos k)},\qquad
\lambda=65/8+2\cos k,\quad 0<k<\pi .
$$

The incoming wave operators put the packet in the absolutely continuous subspace of $\mathcal H$ and preserve its energy support. Completeness therefore suffices without excluding singular spectrum of $\mathcal H$. In $H_r$ the ground component uses the absolutely continuous part of $D_x$. In the band component the spatial energy is at most $5.02-49/8=-1.105$, strictly below the spatial essential spectrum starting at $-1/4$. Only finitely many bound modes can occur. This leaves precisely the two parts used above.

In the future the free packet has vanishing norm on the slab by free dispersion. The guided packet has vanishing norm at chain site zero by the Riemann–Lebesgue lemma applied to $\sqrt\rho\,a_j\in L^1(B)$. Thus the endpoint term disappears, while $V_\infty$ can survive. The free and guided components are orthogonal in chain space for $T,N,h,V_\infty$. Opposite free directions have disjoint momentum supports. Wave-operator convergence in norm suffices even for kinetic means. Each exact or comparison evolution has uniformly bounded $\|T\psi\|$ by bounded energy support and bounded perturbations. The difference of kinetic expectations is bounded by $\|\psi-\phi\|(\|T\psi\|+\|T\phi\|)$.

## Fixing the relative phase

Use $e^{-iEt}$, incidence $e^{ik_{\rm in}x}$, $k_{\rm in}=\sqrt{4KE}$ and $v=k_{\rm in}/(2K)$. Choose the chain spectral transform in $d\lambda$ with positive site zero component $\sqrt{\rho(\lambda)}$. For unit plane incidence let $u_{\rm ref}$ be the spatial scattering solution of $D_x$ and set

$$
G(z)=J(H_r-z)^{-1}J^*,\qquad
j(E)=2C(\mathrm{Id}+G(E+i0)2C)^{-1}\sqrt w\,u_{\rm ref}|_{[0,L]} .
$$

The source $j$ is extended by zero for spatial inner products. In these conventions

$$
s_j(E)=-i\sqrt{\frac{4K}{k_{\rm in}}\,
               \frac{\sin k}{65+16\cos k}}\,
               \langle y_j,j(E)\rangle,\qquad \lambda=E-\beta_j .
$$

The common $-i$ cancels in all pair products. An arbitrary phase of $y_j$ cancels with its phase in the observable matrix element. There is one copy of the band.

To justify the boundary value, decompose $G$ into the ground and band parts. The ground part is the restricted spatial resolvent times $w$. It continues locally from above at positive energies by the outgoing free kernels and analytic Fredholm inversion for the compactly supported potential. In the band part separate the finitely many spatial poles below $-1.10$. Each contributes a restricted rank-one projector times $\int_B \rho(\lambda)/(\lambda+\beta_j-z)\,d\lambda$, locally continuable from above away from band endpoints by analyticity of the interior density. The remaining band term is analytic near $I$ since $49/8-1.10>5.02$. These restricted operators are compact by local Sobolev compactness. The inverse in $j$ exists in the upper half-plane by the resolvent identity for $\mathcal H$. Analytic Fredholm inversion leaves at most isolated exceptions away from thresholds.

For smooth $f$ compactly supported away from these exceptions and thresholds, let $q$ be the energy integral of $g\,u_{\rm ref}(E) f(E)/\sqrt{2\pi v(E)}$. This is the incoming reference state by the [spatial packet argument](../HDBLAST_SLAB_20261215/source.md). All exterior occupation channels of $D_x$ are open here. The slab contribution decays by energy integration and the exterior waves have the stated free limits by integration by parts on the wrong side. Define

$$
b(t)=\int e^{-itE}\frac{f(E)j(E)}{\sqrt{2\pi v(E)}}\,dE,\qquad
\Psi(t)=e^{-itH_r}q-i\int_{-\infty}^{t}e^{-i(t-u)H_r}J^*b(u)\,du .
$$

Here $b$ decays rapidly in norm. Inserting a factor $e^{-\epsilon(t-u)}$ in the integral and applying $J$ yields the multiplier $-G(E+i\epsilon)$. Taking $\epsilon\downarrow0$ gives $2CJ\Psi=b$ by the equation for $j$. Thus $\Psi$ is the exact evolution with the prescribed incoming asymptote. Its ground projection uses $u_{\rm ref}-\sqrt w\,(D_x-E-i0)^{-1}j$, giving the reflected and transmitted waves. Extending the time integral to $+\infty$ gives the outgoing reference state up to vanishing norm error. Projection onto $(y_j,\lambda)$ evaluates the Fourier transform of $b$ at $E=\lambda+\beta_j$, giving the factor $-2\pi i\sqrt{\rho(\lambda)}/\sqrt{2\pi v(E)}$ above. Isometry for arbitrary such $f$ gives the probability identity almost everywhere. Density then covers the sharp packet edges and any interior thresholds.

These arguments concern exact operators. Numerical pole locations, scattering amplitudes, integrals and nonzero beat coefficients require their own error checks. Flux conservation by itself cannot verify their accuracy.
