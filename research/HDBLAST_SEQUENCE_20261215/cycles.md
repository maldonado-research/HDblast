# What the burst simulations actually transfer

[Study guide](README.md) · [Interactive chart](https://maldonado-research.github.io/HDblast/sequence/) · [Main solver](cycles.cpp) · [Driver](cycles.py) · [Independent integration](independent.md)

**With no particle decays, the model produces exactly zero visible light. Yet the hypothetical complete-conversion excess falls below 0.10.** The same threshold appears at almost the same time with either nonzero decay rate. The field is storing almost all the available energy.

## Event and clock conventions

Use the [earlier kinetic equations](../HDBLAST_CROSSING_20261215/kinetic.md) in natural units. Import the 40 [strong-drag histories](../HDBLAST_CROSSING_20261215/crossings.csv) at the first mass zero. Set $a=1$, $y=H/m_\phi$, $S=\Phi/(\sqrt6 M)$, $U=dS/d\sigma$ and $\sigma=m_\phi(t-t_*)$ with reduced Planck mass $M$. Densities are in units of $3M^2m_\phi^2$. The hidden density is $w/a^4$. Initially the gas is empty, visible comoving energy $V$ vanishes and the incoming speed is $u_1=U_*$. Choose $N=160$ identical Dirac species with zero bare mass, $Nh^2=8\pi g$, $g=5.1\times10^{-7}$. This choice passes the [static full-interval test](../HDBLAST_CROSSING_20261215/cap.md). We use the same quadratic potential.

Use the comoving momentum coordinate $k$ in units of the first formation momentum $m_\phi K_1$. Define $K_1^2=h\sqrt6 M u_1/m_\phi$. At each zero $j$ use the **incoming** speed $u_j=|U_j^-|$. Replace the per-state occupation $f$ according to the phase-averaged crossing law

$$
 P_j=\exp[-\pi k^2 u_1/(a_j^2 u_j)],\qquad
 f^+=P_j(1-f^-)+(1-P_j)f^- .
$$

The loss term permits an occupied mode to return energy. For this diagonal ensemble $0\le f^+\le1$ since $f^+$ is a convex combination of $f^-$ and $1-f^-$. For the normalization $A=4Nh^2 u_1^2/\pi^2$, debit

$$
 (U_j^+)^2=u_j^2-\frac{A}{a_j^4}\int_0^\infty k^3(f^+-f^-)\,dk .
$$

Preserve the velocity sign. The vacuum debit is $16g/\pi^3$ of incoming kinetic energy. Production uses the velocity at each passage, while the grid keeps the original comoving momentum coordinate. The calculation never resets the gas to vacuum. After the impulse at zero $j$, cycle $j$ continues **until immediately before zero $j+1$**.

## Evolution between zeros

For convenience reflect both field and velocity at alternate zero crossings so that each arc has $S\ge0$. Define $z=K_1 S/u_1$, $\omega=\sqrt{(k/a)^2+z^2}$ and $I[b]=\int k^2 f b\,dk$. Here primes denote derivatives in $\sigma$. For a rest width $\lambda m_\psi$ the equations are

$$
 f'=-\lambda K_1 z^2 f/\omega,\quad
 V'=Aa\lambda K_1 z^2 I[1],\quad
 \rho_\psi=A I[\omega]/a^3,\quad
 F=\frac{A K_1}{2u_1 a^3} I[z/\omega] .
$$

The gas exerts a restoring force and transfers energy to visible light. No inverse reactions, scattering, thermal masses or rescattering of the light are included. The angles below are local to one arc,

$$
 S=\sqrt E\sin\theta,\quad U=\sqrt E\cos\theta,\quad
 \theta'=1+3y\sin\theta\cos\theta+SF/E,
$$

$$
 (\ln a)'=y,\qquad
 [\ln(a^3 E/u_1^2)]'=-3y\cos(2\theta)-2UF/E,\qquad
 y^2=E+\rho_\psi+(w+V)/a^4.
$$

Integrate in $\theta$ from zero to $\pi$ by dividing the time derivatives by $\theta'$. We check that this clock never stalls. We independently integrate the stress trace $(a^4y^2)'=a^4y(4S^2-2U^2+2SF)$ and the derivative of [the monotone quantity](retention.md). At zeros both integrals must equal $a^4y^2$.

## Results

Let $r=y^2-w/a^4$. Visible and gas shares use this nonhidden denominator. The hypothetical excess is $\Delta_{\rm flash}=B_\nu w/(a^4r)$ with $B_\nu\simeq2.857924$ from ideal visible entropy dilution. At the end of cycle 64 we obtain

| Rest width divided by mass | Gas in parts per million | Visible light in parts per million | Hypothetical excess |
|---:|---:|---:|---:|
| 0 | 1.3996–1.4001 | 0 | 0.0428–0.0474 |
| 0.0001 | 1.3870–1.3875 | 0.2303–0.2313 | 0.0428–0.0474 |
| 0.01 | 0.7973–0.7981 | 12.3666–12.3970 | 0.0428–0.0474 |

The [first crossing with excess at most 0.10](eligible.csv) is zero 18 in 9 runs, zero 19 in 30, zero 20 in 33 and zero 21 in 48. This is the first qualifying **zero**, independent of any earlier dip between zeros. The moment bounds in [the phase-independent proof](proof.md) guarantee a later sufficient point under weaker assumptions. Counts describe parameter settings on related backgrounds.

The [840 chart rows](cycles.csv) record seven sample times for each of 120 histories. **seed** is the signed kinetic debit as a fraction at the start of the listed cycle. **time**, **a**, **speed**, **V**, the fractions and **delta_flash** are evaluated immediately before the following crossing. **remaining** is $a^3U^2/u_1^2$ at that instant. This comoving quantity can exceed one due to pressure work. **K_next** is $K_1\sqrt{|U|/u_1}$. It falls to 2.0815–2.0836. The separation of the formation time from the scalar oscillation time is becoming weak. Neither this impulse approximation nor the erasure of phase is controlled by numerical convergence.

## Numerical checks

[cycles.py](cycles.py) compiles the C++17 integrator and compares 96 angular steps and 96 Gauss–Legendre nodes on $[0,12]$ to 192 steps and 160 nodes on $[0,16]$. Across all 7,680 completed cycles, the relative changes in the visible fraction were below $2.7\times10^{-6}$ and in the hypothetical excess below $1.6\times10^{-9}$, using a denominator floor of $10^{-14}$. The fine integrations of the trace and the monotone quantity agreed with $a^4 y^2$ at every zero within $1.4\times10^{-10}$ relatively. [Independent checks](independent.md) instead evolve signed fields in proper time with a different momentum integral.
