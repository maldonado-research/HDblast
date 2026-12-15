# A Dirac mode through the first zero

[Study guide](README.md) · [Code](mode.py) · [52 comparisons](mode.csv) · [Backgrounds](crossings.csv)

**The single-crossing Gaussian works well as a seed for these six free probes.** Evolving the Dirac equation on an expanding scalar background gives a number integral within 5.12 parts per million of the Gaussian value at the longest tested interval, using twice-rotated endpoint states. The same free evolution would assign the particles about 40% of the background scalar energy by that time. This warns against treating the freely evolving scalar as a self-consistent source after production.

## The calculation

Take the minimum and maximum $U_*$ among the 40 [first zeros](crossings.csv) with previous drag 0.30. For each use $N=1,30,160$ identical Dirac species with $Nh^2=8\pi(0.01)$. The [massless vacuum width](../HDBLAST_BRANCHING_20261215/yukawa.md) fixes a benchmark coupling only. The background has **zero** friction from decays after exit, with Hubble damping retained. There are no incident particles in the chosen initial basis, no bare fermion mass and no thermal or interaction corrections.

Write $M$ for the reduced Planck mass, $\Phi=-\sqrt6 M Z$ for the canonical field, and $t$ for proper time. Define

$$
 k_*^2=h|\dot\Phi_*|=h\sqrt6 M m_\phi U_*,
 \qquad \lambda=m_\phi/k_*,\qquad \tau=k_*(t-t_*),
 \qquad R=a/a_*,\qquad b=h\Phi/k_*.
$$

Here $k_*$ is a formation momentum, distinct from a cosmological pivot. The symbol $\lambda$ in this note is the reciprocal of $K=k_*/m_\phi$ and is unrelated to a daughter decay coupling. For dimensionless physical momentum $\kappa$ at the crossing, removing the spin connection by the $a^{3/2}$ spinor rescaling leaves a two-state equation per helicity. A constant phase choice fixes the sign of the off-diagonal term,

$$
 i\,\partial_\tau\psi=(b\sigma_z+p\sigma_x)\psi,\qquad p=\kappa/R.
$$

The matrices are Pauli matrices. [Greene and Kofman](https://arxiv.org/abs/hep-ph/0003018), Eqs. (2)–(4), (32) and (42), give the expanding Dirac equation and single-crossing reference $n_0(\kappa)=e^{-\pi\kappa^2}$ for a linear mass zero. We solve the two-state equation directly.

With $v=U/U_*$ and $y=H/m_\phi$, integrate in both directions from $(b,v,R)=(0,1,1)$,

$$
 \partial_\tau b=v,\qquad \partial_\tau v=-\lambda^2 b-3\lambda yv,
 \qquad \partial_\tau R=\lambda yR,\qquad
 y^2=U_*^2(v^2+\lambda^2 b^2)+(y_*^2-U_*^2)/R^4 .
$$

The comparison with expansion switched off uses $R=1$, $y=0$ and the same $\lambda$, giving $b=\sin(\lambda\tau)/\lambda$. A separate linear control uses $b=\tau,R=1$. The six expanding backgrounds have $0.00161<\lambda<0.00579$ and $0.000282<H_*/k_*<0.00101$. Every initial time lies after the end of sustained acceleration.

## Why the first expansion correction is small

Change to dimensionless conformal time $d\eta=d\tau/R$ with $\eta=0$ at the crossing. The diagonal mass becomes $B=Rb$ and the off-diagonal element is exactly $\kappa$. Primes here denote $d/d\eta$. The scalar equation implies

$$
 B''=(R''/R-\lambda^2 R^2)B,\qquad B(0)=0,\quad B'(0)=1.
$$

At the zero, $R''/R=\lambda^2(2y_*^2+\dot H_*/m_\phi^2)=-\lambda^2 U_*^2$ because the radiation contribution cancels. Thus the quadratic term vanishes, even in an expanding universe. Locally,

$$
 B(\eta)=\eta-\beta\eta^3+O(\eta^4),\qquad
 \beta=\lambda^2(1+U_*^2)/6.
$$

The harmonic control has $\beta=\lambda^2/6$. This cancellation motivates a quantitative comparison with the perturbative cubic sweep in [Ashhab, Ilinskaya and Shevchenko](https://arxiv.org/abs/2208.11416), Eqs. (35)–(38). In their conventions $v_0=2,\Delta=2\kappa,\chi_3=-6\beta\kappa^2$ up to swapping level labels. The comparison spectrum is

$$
 n_{\rm cub}=e^{-\pi\kappa^2}\left(1+\frac{3\pi}{4}\beta\kappa^4\right).
$$

A local algebra check recovers the same coefficient. For the cubic truncation write $\psi=e^{-i\beta A}\tilde\psi(s)$ with

$$
 s=\eta+\beta f,\qquad f=-\eta^3/4+3\kappa^2\eta/8,\qquad
 A=(3\kappa\eta/8)\sigma_y-(3/16)\sigma_z.
$$

Let $H_0=\kappa\sigma_x+\eta\sigma_z$. Direct multiplication gives
$(fH_0)'+A'-i[A,H_0]-(3\kappa^3/8)\sigma_x=-\eta^3\sigma_z$.
Hence a linear sweep in $s$ with $\tilde\kappa=\kappa-3\beta\kappa^3/8$ reproduces the cubic Hamiltonian through first order in $\beta$ at fixed $\eta$. Expanding its Gaussian gives the expression above. This local change of variables grows with $|\eta|$. Extending it to infinite times or discarding endpoint rotations would require a matching argument. We test the comparison at finite times and make no claim of an exact scattering formula or a new universal coefficient.

## Finite times and the meaning of occupation

For each $T=6,12,24,48$ prepare the negative-energy state at $-T$ and project onto the positive state at $+T$, in the same specified basis convention. The three conventions differ at **both** endpoints. Occupation is the squared overlap per mode and per helicity. There is no unique particle definition at a finite time in a varying background.

Write $R_j(\alpha)=\exp(-i\alpha\sigma_j/2)$, $\omega=\sqrt{b^2+p^2}$ and take derivatives in $\tau$ below.

1. The instantaneous basis is $B_0=R_y(\theta)$ with $\theta=\operatorname{atan2}(p,b)$.
2. In that frame the Hamiltonian is $\omega\sigma_z-(\partial_\tau\theta)\sigma_y/2$. Diagonalizing it gives $B_1=B_0R_x(\varphi)$ with $\varphi=\operatorname{atan2}(\partial_\tau\theta,2\omega)$.
3. The residual term is $-(\partial_\tau\varphi)\sigma_x/2$. Use $B_2=B_1R_y(\xi)$ with $\xi=\operatorname{atan2}(-\partial_\tau\varphi,\sqrt{4\omega^2+(\partial_\tau\theta)^2})$.

These rotations affect the initial and final states only. Integration always uses the original two-state equation, including the gapless $\kappa=0$ mode. The following are maximum absolute probability differences across the six expanding cases and 81 sampled momenta, rounded to three significant figures.

| $T$ | $B_0$ vs Gaussian | $B_1$ vs Gaussian | $B_2$ vs Gaussian | $B_2$ vs cubic | $B_2$ vs harmonic control |
|---:|---:|---:|---:|---:|---:|
| 6 | 9.30e-4 | 5.30e-5 | 2.36e-6 | 2.41e-6 | 7.76e-8 |
| 12 | 1.46e-4 | 1.23e-6 | 7.42e-7 | 2.61e-8 | 5.10e-8 |
| 24 | 1.70e-5 | 7.28e-7 | 7.38e-7 | 1.96e-10 | 1.81e-8 |
| 48 | 2.37e-6 | 7.39e-7 | 7.39e-7 | 1.01e-11 | 1.81e-8 |

At $T=48$ most of the difference from the Gaussian comes from the curvature of the scalar oscillation. The remaining difference from the cubic comparison is smaller than the step-refinement spread. The instantaneous endpoint discrepancy alone is larger than the expansion effect. No sub-trillionth precision in the physical spectrum is implied.

## Momentum cutoffs and energy

Define $J(c)=4\pi\int_0^c\kappa^2 n(\kappa)\,d\kappa$. The Gaussian gives $J(\infty)=1$ and the cubic approximation gives $1+45\beta/(16\pi)$. For $B_2$ at $T=48$ the expanding probes give $1.000000398\le J(4)\le1.000005117$. Truncating at 2 loses about $1.45\times10^{-5}$. Changing the cutoff from 3 to 4 changes the result by less than $3.3\times10^{-12}$ and changing the Simpson grid from 0.10 to 0.05 changes it by less than $4\times10^{-14}$. These finite comparisons do not certify an ultraviolet tail or renormalize a stress tensor.

A useful warning follows from treating the sampled quanta as stable free particles with time-dependent energy $k_*\omega$. Counting two spins and both particles and antiparticles per Dirac field gives the following diagnostic at $+T$,

$$
 \frac{\rho_{\rm probe}}{\rho_{\phi,\rm free}}=
 \frac{8(0.01)}{\pi^2 R^3(v^2+\lambda^2 b^2)}
 \,4\pi\int_0^4 \kappa^2 n_{B_2}(\kappa)\,\omega\,d\kappa .
$$

This uses $k_*^4=h^2\dot\Phi_*^2$ and $\rho_{\phi,\rm free}=\dot\Phi_*^2(v^2+\lambda^2 b^2)/2$. The largest ratio grows from less than 0.0495 at $T=6$ to less than 0.409 at $T=48$. The six late values lie between 0.3964 and 0.4081. As the scalar moves away from zero, fermions gain mass. The freely evolved scalar has paid none of that cost. These figures flag the need for backreaction and exclude interpreting the computed ratio as a physical transfer efficiency. They also omit coherent terms, decays and scattering. A separate [kinetic calculation](kinetic.md) models energy exchange after an assumed production event.

## Reproduction

Run `python3 -I -B mode.py` with NumPy and SciPy. Add `--write` to regenerate [mode.csv](mode.csv). The background uses DOP853 dense output. A fourth-order commutator-free Magnus pair advances the spinor. Each substep exponentiates a weighted Hamiltonian exactly using Pauli matrices. The two Gauss nodes are $1/2\mp\sqrt3/6$, the first exponential weights are $1/4\pm\sqrt3/6$ and the second reverses them. Evolving from zero to each endpoint gives the full propagator by multiplying the forward matrix by the backward matrix's adjoint.

The maximum occupation change across all cases and bases between steps $1/256$ and $1/512$ was below $1.7\times10^{-11}$. A direct DOP853 integration from $-12$ to $+12$ at $\kappa=0.5$ agreed within $4\times10^{-13}$. The linear control at $T=48$ reproduced the Gaussian within $7\times10^{-13}$ in $B_2$. The replay also checks norm conservation, the probability range and unit excitation at zero momentum.

In the CSV, `U` and `y` label the parent crossing even for harmonic controls. `lam` is $m_\phi/k_*$. The `kappa_` columns report selected $B_2$ occupations, the three `error` columns compare each basis with the Gaussian, and `expansion_change` compares paired $B_2$ spectra. `moment_` columns use $J(c)$ and `moment_residual` subtracts the infinite-cutoff cubic comparison from $J(4)$. Zeros for expansion change on controls and energy on the linear benchmark indicate inapplicable diagnostics.
