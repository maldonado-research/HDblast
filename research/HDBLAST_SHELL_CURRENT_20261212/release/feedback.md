# Can charged particles change the pulse that creates them?

**Yes in this finite model.** The imposed electric pulse always points in the same direction. When the same external driving term acts on a field that also feels the current of the charged modes, the field reverses direction on the trailing edge for both durations tested. Some energy then flows from the charged modes back to the field. A calculation that insists on keeping the original pulse shape needs another supply of work.

This is an exploratory, local calculation. The reversing quantity is the **electric field**. The model has no shell radius or rolling scalar. It does not calculate the fate of the shell, thermalization or visible matter. It starts the charged modes in their instantaneous vacuum and supplies the electric pulse from outside.

## Results

Here $T$ is a pulse duration parameter and $s$ is time, both dimensionless. The external electric field in the absence of charges is $e_0=\operatorname{sech}^2(s/T)$. The first zero is estimated by linear interpolation of the first sampled positive-to-negative crossing in the coupled run.

| $T$ | Coupled field at $s=0$ | First zero, $s/T$ | Coupled field at $s=3T$ | Held field at $s=3T$ |
|---:|---:|---:|---:|---:|
| 3 | 0.994616 | 2.42099 | −0.028317 | +0.009866 |
| 8 | 0.979685 | 1.64448 | −0.235452 | +0.009866 |

Energy densities and cumulative work per volume below are divided by $E_0^2$. The initial electric energy is about $1.65\times10^{-8}$ in these units, and the peak energy of the imposed pulse is $1/2$.

| $T$ | Coupled matter at $2T$ | Coupled matter at $3T$ | Net source work by $3T$, coupled | Matter at $3T$, held | Extra work by $3T$ to hold the field |
|---:|---:|---:|---:|---:|---:|
| 3 | 0.012660 | 0.012644 | 0.013045 | 0.013578 | 0.013578 |
| 8 | 0.068238 | 0.054568 | 0.082287 | 0.089392 | 0.089392 |

For $T=8$, from $2T$ to $3T$, matter loses about 0.01367 while field energy increases by 0.02306. The source adds the remaining 0.00939. The returned energy would be missed by an irreversible heating prescription. The two experiments use different external work. Their difference in final matter energy cannot be interpreted as an efficiency at fixed input energy.

## What the calculation assumes

Use natural units, a uniform electric field along $z$, and one species with mass $m=0.000511$ GeV and positive charge magnitude $q=0.303$. The physical normalization uses the electric scale corresponding to a purely electric density of $10^{-25}$ in the referenced HDblast units, without asserting an electron coupling to an HDblast gauge field.

$$
L=\frac{50\times10^{-6}}{1.973269804\times10^{-16}}\ {\rm GeV}^{-1},
\quad E_0=\frac{\sqrt{6}(2.435\times10^{18}\ {\rm GeV})}{L}\sqrt{2\times10^{-25}},
\quad \Omega=\sqrt{qE_0}\simeq0.00178597\ {\rm GeV}.
$$

Write $s=\Omega t$, $e=E/E_0$, $a=-q A_z/\Omega$ and $a'=e$, where primes are $s$ derivatives. Here $a$ is a vector potential variable. Start at $s_i=-5T$ with $a_i=T\tanh(s_i/T)$ and $e_i=e_0(s_i)$. The incoming driving term is $e_0'$. With no response the potential would be $T\tanh(s/T)$.

Label each mode by canonical $k=p_z/\Omega$ and transverse magnitude $u=p_\perp/\Omega$. Put $\mu=m/\Omega$, $\rho=\sqrt{\mu^2+u^2}$, $b=k+a$, $\mathbf h=(\rho,0,b)$ and $\omega=|\mathbf h|$. The Dirac Hamiltonian splits into two equivalent spin blocks. The longitudinal Dirac matrix squares to one and anticommutes with the fixed transverse-plus-mass matrix, whose square in scaled units is $\rho^2$. In each block

$$
i\psi'=(b\sigma_z+\rho\sigma_x)\psi,\qquad
\mathbf R=\psi^\dagger\boldsymbol\sigma\psi,\qquad
\mathbf R'=2\mathbf h\times\mathbf R,\qquad
\mathbf R_i=-\widehat{\mathbf h}_i .
$$

The initial negative-energy level is occupied for each spin. The instantaneous positive-level probability is $f=(1+\widehat{\mathbf h}\cdot\mathbf R)/2$. The finite-band excitation energy per spin above the instantaneous negative-energy level is $\omega+\mathbf h\cdot\mathbf R=2\omega f$. This subtraction sets the instantaneous filled sea to zero. Coherence is retained throughout.

## Both pieces of the current are needed

Let $\int_B$ denote $\int_{-K}^{K} dk\int_0^{U}u\,du$ with $K=T+3$ and $U=2$ in the main run. Two spin states and the azimuthal integral in $2\,d^3p/(2\pi)^3$ give the factor $C=q^2/(2\pi^2)$ after scaling the energy by $E_0^2$. The density and its derivative satisfy

$$
r=C\int_B(\omega+\mathbf h\cdot\mathbf R),\qquad
r'=e\,j,\qquad j=C\int_B(R_z+b/\omega).
$$

Indeed $\mathbf h\cdot\mathbf R'=0$ and $\omega'=eb/\omega$. The second term in $j$ is required by the time-dependent subtraction. In the instantaneous energy basis set $h_z=b/\omega$, $h_x=\rho/\omega$, $z=\widehat{\mathbf h}\cdot\mathbf R$ and $x=h_x R_z-h_z R_x$. Then

$$
j=j_c+j_p,\qquad
j_c=C\int_B (1+z)h_z,\qquad
j_p=C\int_B x h_x .
$$

The first term is the conduction current and the second is the polarization current in this basis. Neither split component is assumed positive. In the main $T=8$ run the respective impulses up to $s=0$ are 0.01484 and 0.00547. Their sum equals the reduction of the field from unity at that time.

In the coupled run $e'=e_0'-j$, so

$$
\frac{e^2-e_i^2}{2}+r=\int_{s_i}^s e e_0'\,ds .
$$

In the held-field control $e=e_0$ by construction. An additional external term $+j$ offsets the matter current in Maxwell's equation. Its work $\int e_0j\,ds$ must equal $r$. Both work integrals are evaluated separately from the matter energy.

## Numerical checks

The [script](feedback.py) uses Gauss–Legendre quadrature in $k$ and $u$, with $224\times24$ nodes at $T=3$ and $576\times28$ at $T=8$. There are 256 steps per $T$ in the main runs. The solver splits the dynamics using $p=e-e_0$.

1. During a drift, $p$ and the spins stay fixed. Integrate $a'=p+e_0$ and the source work exactly using the change in $T\tanh(s/T)$ and the change in $p e_0+e_0^2/2$.
2. At fixed $a$ and fixed external clock, rotate each spin exactly for a signed substep $d$. With $y=R_y$, $x$ becomes $x\cos(2\omega d)+y\sin(2\omega d)$ while $z$ stays fixed. Integrate both current terms analytically during that rotation. Subtract the impulse from $p$ in the coupled case, or accumulate the compensating work in the held case.
3. Compose half-drift, rotation and half-drift steps symmetrically at coefficients $c,1-2c,c$ where $c=1/(2-2^{1/3})$. This fourth-order scheme preserves spin length up to roundoff. The total energy identity has a measurable splitting error.

Across all 14 runs, the largest absolute energy residual over full step endpoints was below $1.21\times10^{-7}$ and the largest squared spin-length error was below $9\times10^{-13}$. In the two main coupled runs the energy residual stayed below $8\times10^{-9}$. A separate DOP853 integration of complex two-component spinors and Maxwell's equation on a $16\times6$ grid at $T=3$ agreed with the rotation code to within $1.3\times10^{-9}$ in the potential, field, work and matter density at the six report times. It shares the physical model and quadrature.

| Change from main coupled run | Largest absolute field change at $s/T=-2,-1,0,1,2,3$ across both durations |
|---|---:|
| Halve steps per $T$ to 128 | $6.33\times10^{-7}$ |
| Use three quarters as many nodes on each axis | $6.13\times10^{-8}$ |
| Start in the instantaneous vacuum at $-6T$ | $3.71\times10^{-8}$ |
| Narrow band to $K=T+1.5$, $U=1.5$ | $4.60\times10^{-4}$ |
| Widen band to $K=T+5$, $U=3$ and increase quadrature | $6.22\times10^{-4}$ |

The table rounds changes up. Both signs at $3T$ survived the tests. The cutoff dependence is larger than the time-step error. This finite canonical-momentum band fixes a gauge convention. A gauge shift would require shifting the retained momentum labels too. The subtraction alone is insufficient for renormalized continuum electrodynamics. No continuum limit, expansion, collisions, scattering, thermal bath, gravitational backreaction or cosmological particle yield is claimed.

## Reproduce

Run the following from this directory with Python, NumPy and SciPy.

~~~sh
python -I -B feedback.py
~~~

The default command repeats all runs, checks the spinor comparison, and compares against [feedback.json](feedback.json). Adding “--check-stored” uses the archived large runs and repeats only the small spinor comparison and consistency checks. The main “trace” arrays contain $s/T,e,r$ at intervals of $1/8$ in $s/T$. The “pair_count_scaled” diagnostic is $C\int_B f$, the instantaneous pair number density multiplied by $\Omega/E_0^2$. It is basis-dependent during the pulse.
