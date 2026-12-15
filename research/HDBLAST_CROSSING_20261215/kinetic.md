# From a zero of the scalar field to the first turning point

[Study guide](README.md) · [Crossing code](crossings.py) · [Kinetic code](kinetic.py) · [Mass and force checks](scales.md)

**Production and heating occur at different times.** The field first creates particles with momentum. As it rolls away from zero the particles acquire mass, drawing energy from the field. Decay makes some of that energy available to light visible particles. A rapid decay can cut short the very process that supplies the heat. Stable particles can return energy to the field as it rolls back.

## Initial data and units

Take the [45 exit states](../HDBLAST_DISCHARGE_20261215/delayed.md) at the end of sustained acceleration. We join [remap](../HDBLAST_THERMAL_BATH_20261215/remap.csv) and [variation](../HDBLAST_THERMAL_BATH_20261215/variation.csv) to [delayed](../HDBLAST_DISCHARGE_20261215/delayed.csv) by pulse, stretch, prior drag and initial charge parameter. We use the rows labeled rate 0.01 once for the exit value $R=H_e/m_\phi$. We discard their subsequent evolution. The 40 histories at prior drag 0.30 span five choices of pulse and stretch and eight choices of initial charge. Ranges over these histories describe sensitivity to inputs.

Use natural units, reduced Planck mass $M=2.435\times10^{18}$ GeV, $m_\phi=0.02\hbar c/L$ with $L$ in metres and $\hbar c=1.973269804\times10^{-16}$ GeV m. Divide all densities and pressures by $3M^2m_\phi^2$. Primes refer to proper time multiplied by $m_\phi$, $y=H/m_\phi$ and $\Phi=-\sqrt6 M Z$ is the canonical displacement. The scalar has potential $m_\phi^2\Phi^2/2$.

Let $\beta$ be the hidden fraction at exit. Set $x_e=1$, $w_e=R^2\beta$, $Z_e=R\sqrt{(2-\beta)/3}$ and $U_e=R\sqrt{(1-2\beta)/3}$. These satisfy the Friedmann equation and zero acceleration. Switch off the earlier drag and keep the hidden fluid isolated and conformal. With no gas yet, evolve

$$
 Z'=-U,\qquad U'=Z-3yU,\qquad x'=yx,\qquad y^2=Z^2+U^2+w_e/x^4
$$

to the first $Z=0$. [crossings.csv](crossings.csv) gives the elapsed time, expansion $x_*$, incoming speed $U_*$, Hubble rate and hidden density $w=w_e/x_*^4$. Its last column assumes immediate conversion of all scalar energy at that zero.

## An energy-conserving initial condition

Restart the clock with $\sigma=m_\phi(t-t_*)$, $a=x/x_*$, $S=-Z$. We assume $N$ identical Dirac species of zero bare mass coupled with strength $h=\sqrt{8\pi g/N}$, where $g=0.01$ is the benchmark vacuum width divided by scalar mass for a decay to massless fermions. This fixes a coupling. No constant damping term is added. Define

$$
 \mu=\frac{h\sqrt6 M}{m_\phi},\qquad k_*^2=h|\dot\Phi_*|,\qquad
 K=\frac{k_*}{m_\phi}=\sqrt{\mu U_*},\qquad
 z=\frac{m_\psi}{k_*}=\frac{\mu S}{K}.
$$

Here $S\ge0$ between the first two zeros. At fixed comoving momentum $\kappa$, physical momentum is $k_*\kappa/a$ and energy is $k_*\omega$, where $\omega=\sqrt{(\kappa/a)^2+z^2}$. The [vacuum mode test](mode.md) motivates using the Gaussian occupation per state at production. We then drop coherence. Let $D_\kappa$ be the fraction surviving decay, initially one. Write

$$
 I[f]=\int_0^\infty \kappa^2 e^{-\pi\kappa^2}D_\kappa f(\kappa)\,d\kappa,\qquad
 A=\frac{4N k_*^4}{2\pi^2(3M^2m_\phi^2)}
 =\frac{4Nh^2U_*^2}{\pi^2}.
$$

The factor four counts spin and antiparticles. Initially $I[\kappa]=1/(2\pi^2)$. The gas takes fraction $f_0=2Nh^2/\pi^4=0.16/\pi^3\simeq0.00516025$ of the incoming scalar kinetic energy. We reduce $U$ to $U_*\sqrt{1-f_0}$ so that the total density and $H$ stay continuous. This instantaneous projection approximates a process with a finite duration.

## Evolution with decay and backreaction

The rest-frame width is $\Gamma_{\rm rest}=\lambda m_\psi$. Here $\lambda$ denotes a decay parameter, whereas the [mode calculation](mode.md) uses that letter for $1/K$. Include the time dilation $m_\psi/E_\psi$ in the survival equation. For $V=a^4\rho_v$ initially zero, the model is

$$
 D_\kappa'=-\lambda K\frac{z^2}{\omega}D_\kappa,\quad
 \rho_\psi=\frac{A}{a^3}I[\omega],\quad
 p_\psi=\frac{A}{a^3}I\!\left[\frac{(\kappa/a)^2}{3\omega}\right],\quad
 F=\frac{A\mu}{2Ka^3}I[z/\omega],
$$

$$
 S'=U,\quad U'=-S-3yU-F,\quad a'=ya,\quad
 V'=Aa\lambda K z^2 I[1],\qquad y^2=S^2+U^2+\rho_\psi+\frac{w+V}{a^4}.
$$

The first turn is the first $U=0$. We assume prompt thermalization into conformal visible radiation without inverse reactions, scattering, thermal masses or energy returned by this bath. Differentiation gives $2SF=\rho_\psi-3p_\psi$ and

$$
 \rho_\psi'=-3y(\rho_\psi+p_\psi)+2UF-V'/a^4,\qquad
 (a^4y^2)'=a^4y(4S^2-2U^2+2SF).
$$

The work $2UF$ cancels between the field and gas. Its sign reverses after the turn. The decay loss cancels against the visible source. We integrate the second identity separately to check the total stress.

## How much is already visible?

Use $r_t=y_t^2-w/a_t^4$ for the nonhidden density at the turn. The visible, gas and scalar columns divide each density by $r_t$. The hypothetical excess in equivalent neutrino units is

$$
 \Delta_{\rm flash}=B_\nu\frac{w}{a_t^4 r_t},\qquad
 B_\nu=\frac47(10.75)\left(\frac{10.75}{106.75}\right)^{1/3}\simeq2.857924 .
$$

This credits **all** remaining gas and scalar energy to visible radiation at the turn, followed by standard visible entropy dilution with the indicated relativistic degrees of freedom. The intermediates do not join that equilibrium bath. A trial value of 0.10 is a model comparison. The calculation does not fit data.

We sample $\lambda=0,10^{-6},10^{-5},3\times10^{-5},10^{-4},3\times10^{-4},10^{-3},10^{-2}$. For prior drag 0.30 and $\lambda=10^{-4}$ we find

| Species | Already visible | Still in gas | Hypothetical excess |
|---:|---:|---:|---:|
| 1 | 77.60–77.61% | 0.00259–0.00301% | 0.5651–0.6199 |
| 30 | 57.42–57.80% | 11.96–12.21% | 0.5617–0.6160 |
| 160 | 34.04–34.40% | 25.94–26.12% | 0.5551–0.6088 |

The [one and 30 species examples](turns.csv) exceed the [trial mass scale](scales.md) at exit. For [160 species](species.csv), the largest visible fraction on the sampled grid occurs at $\lambda=0.0003$ and is 44.05–44.15%. At 0.01 the share is about 8.7% for all three choices. With stable intermediates the visible fraction vanishes.

Across all 960 strong-drag turns the hypothetical excess is 0.5054–0.6394. For prior drag 0.10 it is 0.2173–0.2560 across 72 turns. The two weak-drag histories give 0.0236–0.0269 and 0.0695–0.0800, each across 24 turns. The [analytic floor](bound.md) explains why changing the efficiency alone cannot rescue the strong cases at this turn. A later conversion is a different question.

## Numerical and matching checks

[kinetic.py](kinetic.py) integrates optical depths with fourth-order Runge–Kutta in $\ln(1+K\sigma)$ and bisects the event. We compare steps 0.02 and 0.01 with 40 Gauss–Legendre nodes on $[0,4]$ and 64 on $[0,5]$, respectively. The largest absolute change divided by the larger of the absolute fine value and $10^{-5}$ was below $6.8\times10^{-8}$ across the ten tracked outputs. The integrated stress identity agreed within $5.2\times10^{-10}$ relatively. Exponentially small fractions can underflow to zero.

For [144 matching checks](matching.csv), evolve the field freely until $k_*(t-t_*)=3,6,12$. Then insert the same comoving occupation, deduct its full instantaneous energy from the kinetic energy and start decays. We apply no retroactive decay. These are alternative prescriptions on pulse 0-16384 at unit stretch, drag 0.30 and initial charge parameters $1/3$ and 0.60, with all three species counts and eight widths.

| Delay | Kinetic debit at matching | Largest absolute shift in visible share | Largest absolute shift in excess |
|---:|---:|---:|---:|
| 3 | 2.50–2.51% | 0.00306 | 0.000334 |
| 6 | 4.91–4.94% | 0.01141 | 0.001251 |
| 12 | 9.80–9.96% | 0.03746 | 0.004208 |

[Independent checks](independent.py) use DOP853 and Simpson integration, including a reconstruction of the backgrounds using the [earlier Cartesian solver](../HDBLAST_BRANCHING_20261215/cartesian.py). Agreement validates these implementations of the stated equations. The uncertainty in the physical matching prescription is much larger than the numerical differences.
