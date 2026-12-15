# Independent transport and collision checks

[Study guide](README.md) · [Reference calculation](check.py) · [Production solver](kinetics.cpp) · [Histories](history.csv) · [Runs](runs.csv)

**Two different calculations follow the same one-way decay histories.** The main solver uses momentum cells. The independent calculation integrates over the birth times of the particles. On all 388 vacuum history rows the two give nonhidden energy shares within 0.000016 of each other. A separate angular integration tests the forward and inverse collision factors for both bath models. Neither test validates the assumption that the decay products thermalize immediately.

## 1. Integration over emission time

Measure energy in units of the scalar mass $m$. Use $n=\ln a$, $q=H/\Gamma_0$, $g=\Gamma_0/m$, $\mu=M_\psi/m$, $\eta=\Gamma_\psi/M_\psi$ and $\kappa=\sqrt{1-4\mu^2}$. Divide densities by $3M_{\rm Pl}^2\Gamma_0^2$ with the reduced Planck mass. Let $J=a^3\rho_\phi$, $D=a^4\rho_\psi$, $V=a^4\rho_v$, $W=a^4\rho_h$ in these units. In the vacuum control the gas is initially empty, each momentum crosses only once and there are no inverse reactions. The field obeys

$$
 \frac{d\ln J}{dn}=-\alpha,\qquad
 \alpha=\frac{\kappa}{q}\frac{1-e^{-\tau}}{\tau},
 \qquad \tau=\frac{\beta J}{\kappa^2a^3 q}.
$$

At birth time $u$ each particle carries energy $1/2$. The comoving count created in $du$ is $2J(u)\alpha(u)\,du$. The energy and surviving count per unit birth time at $n\ge u$ are

$$
 E(n,u)=\sqrt{\mu^2+\frac{\kappa^2}{4}e^{2(u-n)}},
 \qquad
 C(n,u)=2J(u)\alpha(u)
 \exp\left[-\frac{\eta\mu^2}{g}\int_u^n\frac{ds}{q(s)E(s,u)}\right].
$$

The factor $1/E$ in the survival rate accounts for time dilation. Weighting the losses by energy cancels this factor in the heat equation. Coupled Volterra equations then give

$$
 D=a\int_0^n E(n,u)C(n,u)\,du,\qquad
 V'=\frac{\eta\mu^2 a}{g q}\int_0^n C(n,u)\,du,
 \qquad q=a^{-2}\sqrt{Y+W},\quad Y=aJ+D+V.
$$

Here $V(0)=0$. Differentiation supplies an independent stress check,

$$
 Y'=aJ+a\mu^2\int_0^n \frac{C(n,u)}{E(n,u)}\,du .
$$

Thus the gain in total comoving energy comes from the massive components. Decay transfers cancel. The temperature follows directly from $\rho_v$ and the equilibrium radiation constant,

$$
 \frac{T}{M_\psi}=
 \left(\frac{90N\beta}{24\pi^4 g_*}\right)^{1/4}
 \frac{V^{1/4}}{\mu a},
 \qquad \beta=\frac{24\pi^2g^2}{N}\left(\frac{M_{\rm Pl}}{m}\right)^2.
$$

## 2. Numerical tests

[check.py](check.py) solves these equations by Gauss–Legendre collocation within successive intervals of $n$. For each interval it iterates the Hubble ratio and the log change of $J$ together. Integrating the interpolation polynomials up to the interior nodes gives a partial quadrature matrix. This supplies both the survival integral starting at the actual emission time and the contribution from particles born since the start of the interval.

We use the same [initial data](../HDBLAST_SEQUENCE_20261215/late.csv) as the main solver. We compare 8 nodes per interval of length $1/8$ with 10 per interval of length $1/16$. The source is set to zero once $J<10^{-50}$. The direct contribution of that residual to the comoving energy through $n=14$ is at most $e^{14}10^{-50}$, even if it continues as dust. This estimate omits indirect changes to the expansion. The replay checks the integrated stress equation to a relative tolerance of $10^{-11}$ per interval and refinement to $10^{-10}$ on the sampled observables.

| Quantity compared against the momentum solver | Largest difference, rounded up |
|---|---:|
| Three energy shares at 97 times for four vacuum histories | 0.000016 absolute |
| Temperature for those histories after the initial zero | 0.000013 relative |
| Projected excess for those histories | 0.000011 relative |
| Times of 50% and 99% visibility across 32 vacuum runs | 0.000243 in $\ln a$ |
| Projected excess at $n=14$ across 32 vacuum runs | 0.000173 relative |

The 32 runs include coarser grids, two other starting expansion rates and two nearby mass choices. For the visibility times both methods interpolate the same $1/8$ sampling grid linearly. Their agreement does not estimate the interpolation error. The two implementations share the same physical source law.

## 3. Statistical factors

For a parent with fixed momentum, take an isotropic two-body decay to a fermion and a boson with bath distributions $f_F,f_B$. The independent calculation boosts the daughter energies and integrates the two terms separately over the decay angle,

$$
 L=\langle(1-f_F)(1+f_B)\rangle,\quad
 G=\langle f_F f_B\rangle,\quad
 \frac{G}{L+G}=\frac{1}{1+\exp(E_\psi/T)}.
$$

The last relation follows from energy conservation at each angle and vanishing chemical potentials. We check it whenever the decay is open. The angular grid clusters near both collinear directions to resolve soft bosons. In the parent rest frame the width multiplier from two-body phase space and the spin-averaged matrix element is $4p_* E_{F,*}/M_\psi^2$ for the assumed interaction. We apply this multiplier to $L+G$, include time dilation and integrate the fixed-bath occupation for one half-step.

The replay compares the resulting occupation losses against the C++ collision routine. It tests 336 combinations of bath model, temperature, momentum and initial occupation, including both sides of the trial thermal threshold. On this grid the maximum absolute difference was below $5\times10^{-13}$. This local comparison tests the collision law at fixed temperature. It leaves the coupled evolution with inverse reactions dependent on the main solver and its [grid checks](grids.csv).

Run `python3 -I -B check.py` from the study directory with NumPy and g++ supporting C++17.
