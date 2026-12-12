# From an angular stress to a tidal signal

The spherical simulation supplies a time history of stored energy. A gravitational wave also needs an angular pattern. This test supplies one by hand. Here are checks on the allowed pattern, propagation and interpretation.

## How large is the stress at one point?

Use the [tensor conventions](equations.md). For a single harmonic on the unit three-sphere, let $\int \mathbb T_{ij}\mathbb T^{ij}\,d\Omega_3=1$. Normalization by an integral leaves open how large the local stress can get. Consider an orthonormal real basis at fixed $\ell$, including both polarizations. [Allen, Eqs. 11–12](https://arxiv.org/html/gr-qc/9411023#S2.E11) and [57–58](https://arxiv.org/html/gr-qc/9411023#S5.E57) give the range $\ell\ge2$, multiplicity $N_\ell=2(\ell-1)(\ell+3)$ and the coincident trace of the mode sum.

At any point the basis sum is invariant under rotations. On trace-free symmetric tensors in three dimensions it must be proportional to the identity. Taking the trace fixes the constant since the dimension is five and the sphere volume is $2\pi^2$,

$$
\sum_{A=1}^{N_\ell}\mathbb T^A_{ij}\mathbb T^A_{kl}
=\frac{N_\ell}{10\pi^2}
\left[\tfrac12(\gamma_{ik}\gamma_{jl}+\gamma_{il}\gamma_{jk})
-\tfrac13\gamma_{ij}\gamma_{kl}\right].
$$

Contract with four copies of a unit direction $n$ and apply Cauchy–Schwarz to a unit combination of modes. This gives a sharp bound over all normalized angular patterns at this $\ell$,

$$
|\mathbb T_{ij} n^i n^j|\le g_\ell=\sqrt{\frac{N_\ell}{15\pi^2}} .
$$

Equality at a chosen point and direction uses coefficients proportional to $\mathbb T^A_{ij} n^i n^j$ there. A particular basis member can have a much smaller maximum.

Use the [internal channel](../HDBLAST_AUTONOMOUS_SWITCH_20261212/short.md) of energy $E_Y$ within a donor of energy $E$, both per unit solid angle. For the constant-length runs driven by their own channel, with applied stress coefficient $\Pi_d=\epsilon E_Y/R^3$ and density $\rho_d=E/R^3$, every principal pressure satisfies

$$
\frac{|p_i|}{\rho_d}\le |\epsilon|g_\ell\frac{E_Y}{E}.
$$

For a donor at rest in its local frame with no tangential energy current or other tangential pressure, a right side at most one suffices for the dominant energy condition on the specified surface stress. If **only the channel** must support this stress, the corresponding sufficient test uses its own density $E_Y/R^3$, giving $|\epsilon|g_\ell\le1$. Where $E_Y=0$ the applied stress vanishes.

| $\ell$ | Patterns $N_\ell$ | $g_\ell$ | $1/g_\ell$ |
| ---: | ---: | ---: | ---: |
| 2 | 10 | 0.2599 | 3.848 |
| 256 | 132,090 | 29.87 | 0.03348 |
| 1,024 | 2,101,242 | 119.14 | 0.008394 |

For constant length the maximum sampled $E_Y/E$ at 2,048 steps is about 0.006957 for the fixed end and 0.006853 for the free end. Multiplying by $g_{1024}$ gives 0.829 and 0.816 respectively, per unit $|\epsilon|$. These are bounds on the sampled histories. For a stress replayed on a different geometry use $g_\ell|\Pi_d|R^3/E$ with the receiving donor’s own $R$ and $E$.

For the constant-length channel alone at $\ell=1024$, a coefficient of 0.001 gives a worst-case stress below 12% of the channel density. The tabulated unit response is a linear coefficient. The stress bound neither sets the physical amplitude nor controls second-order changes in geometry. The harmonics are separate trials. A simultaneous source would need a combined stress check.

## What the receiver could register

For the induced metric $-d\tau^2+a^2(\gamma_{ij}+2H_{T,w}\mathbb T_{ij})d\theta^i d\theta^j$, the comoving observers are geodesics of the induced four-metric. Dots here denote receiver proper time. To first order their expansion tensor is $B^i{}_j=\mathcal H\delta^i{}_j+\dot H_{T,w}\mathbb T^i{}_j$ with $\mathcal H=\dot a/a$. Use the curvature convention $R^i{}_{\tau j\tau}=-\dot B^i{}_j-B^i{}_k B^k{}_j$. The coefficient $\mathcal R_T$ of $\mathbb T^i{}_j$ in this intrinsic tidal curvature obeys

$$
\mathcal R_T=-(\ddot H_{T,w}+2\mathcal H\dot H_{T,w}),
\qquad -\int_{\tau_1}^{\tau_2} a^2\mathcal R_T\,d\tau
=\left[a^2\dot H_{T,w}\right]_{\tau_1}^{\tau_2}.
$$

This weighted tidal integral needs only first derivatives at the endpoints. Use the derivative **along the moving receiver**. A particular separation direction also selects the factor $\mathbb T_{ij}n^i n^j$. A measured strain today would require further evolution, physical units, source normalization and detector projection. [Benakli, Eqs. 21 and 70 and the discussion below Eq. 70](https://arxiv.org/html/2606.09969#S6.E70) separates source, retarded propagation and detector projection in a different, compact extra dimension. Its stationary propagator does not describe the moving gap here.

## Independent checks from the literature

* [Bridgman, Malik and Wands, Eq. 99](https://arxiv.org/html/astro-ph/0107245#S6.E99) connect the normal derivative of a tensor mode on a reflection-symmetric brane to its tensor anisotropic stress. [Ruser et al., Eqs. 20–22](https://arxiv.org/html/0901.3683#S2.E21) exhibit the velocity term on a moving boundary. [Seahra, Eqs. 16–18](https://arxiv.org/html/hep-th/0602194#S2.E16) illustrates how rescaling the field changes that boundary condition. These examples use flat spatial sections. The donor here has distinct interior and gap regions.
* [Danielsson, Panizo and Tielemans, Eq. IV.2](https://arxiv.org/html/2202.00545#S4.E2) give the empty anti-de Sitter bulk equation with closed sections. Their $n=\ell+1$ gives $n^2-1=\ell(\ell+2)$. In unit AdS length set $f=1+r^2$. Direct substitution of $H=r^\ell f^{-(\ell+4)/2}\cos[(\ell+4)t]$ into $H_{tt}=(f/r^3)\partial_r(r^3 f H_r)-f\ell(\ell+2)H/r^2$ gives zero residual. This regular vacuum solution checks the curvature coefficient. It has its own initial and boundary data.
* [Van Hemelryck, Eqs. 2.22–2.31](https://arxiv.org/html/2606.16547#S2.E22) derives a surface stress from fields and matches it to a jump in normal derivatives in an AdS plane-wave construction. A comparable material derivation for the angular stress here would need to explain the selected pattern, its amplitude, and how the energy given to the tensor wave is paid for. The two June 2026 preprints cited here supply no such parameters for HDblast.
* The [TOE first-echo report](https://doi.org/10.5281/zenodo.25113578) tracks [two radial fluxes](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/4b3634bcc69d9ce9dd762ee16cc5ea5ebf527c6a/checkpoint_2026_12_12/first_echo/GRAVITY.md) and [responses to opposite signs](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/4b3634bcc69d9ce9dd762ee16cc5ea5ebf527c6a/checkpoint_2026_12_12/first_echo/RESPONSE.md). Its internal reflector is on the receiving shell. Here each donor contains a reflector. In both studies equal reflected power alone cannot determine the subsequent response. The radial timing calculation supplies no transverse, trace-free stress.
