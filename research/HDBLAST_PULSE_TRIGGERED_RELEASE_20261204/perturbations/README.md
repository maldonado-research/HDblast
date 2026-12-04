# Could small variations spoil a uniform trigger?

The eightfold-center benchmark crosses the potential barrier at shell time 0.47063, rolls through the new potential minimum at 1.66728 and first reaches radiation majority at 1.82742. Its largest sensitivity to the initial scalar state occurs during the steep descent. An initially small difference can shift the time of that descent and appear as a large field difference between two regions evaluated at the same time. The benchmark uses $V=0.111$, barrier position $b=0.0003$ in units of the field width $F=0.0049990$, false-well frequency 4, damping 4, constant electromagnetic kinetic coefficient, axion coupling $2\times10^5$, pulse amplitude $2\times10^{-5}$ and pulse duration 0.5. [Wall dynamics and conventions](../transition/) · [Numerical record](results.json)

## Real-time tests

For a scalar harmonic on the unit three-sphere, $-\nabla^2 Y_\ell=\ell(\ell+2)Y_\ell$. The first test fixes the electromagnetic fields, radiation and geometry to the actual homogeneous trajectory. The resulting test-field equation in shell proper time is

$$
\ddot \eta_\ell + (3H+\Gamma)\dot\eta_\ell +
\left[ \frac{\ell(\ell+2)}{a^2}+U_{,qq}-\tfrac12 k_{,qq}(X^2-B^2)\right]\eta_\ell=0.
$$

Here $k_{,qq}=0$ in the tested benchmark, and the chosen axion interaction has constant slope. For each mode the input norm is $[\eta_\ell(0)^2+\dot\eta_\ell(0)^2/\omega_\ell^2]^{1/2}$, with $\omega_\ell^2=U_{,qq}(0)+\ell(\ell+2)/a_0^2$. We integrate two independent solutions and maximize the output displacement over unit initial norm. The tabulated peak is also maximized over time, up through first radiation majority. It concerns a single harmonic coefficient and allows the most sensitive initial phase.

| Harmonic $\ell$ | Largest gain in field displacement | Gain at first radiation majority |
|---:|---:|---:|
| 0 | 301,230 | 3,181 |
| 1 | 301,225 | 3,181 |
| 120 | 278,615 | 2,969 |
| 1,000 | 13,202 | 230 |
| 10,000 | 13.31 | 6.00 |
| 30,000 | 3.85 | 3.85 |
| 50,000 | 1.00 | 0.00915 |

The low harmonics peak close to the first crossing of the true minimum. The negative potential curvature during the descent allows transient growth; a sufficiently large spatial-gradient term can resist it. For example, to keep the first angular harmonic's linear displacement below 1% of the well separation throughout this interval for every initial phase requires its initial norm to be less than approximately $1.66\times10^{-10}$ in the given normalization. This tolerance applies to that individual harmonic. There is no supplied initial power spectrum. Sampling selected harmonics neither rules out greater gain at an unsampled scale nor demonstrates actual fragmentation. A physical angular perturbation can also source the metric, electromagnetic field and radiation, which would require a coupled spatial analysis.

For a separate test, vary the *homogeneous* initial scalar displacement and velocity. Differentiate all seven live wall variables, including the electric and magnetic response, radiation, expansion and exterior mass. This gives a peak displacement gain of **275,092**. An initial norm of $10^{-4}$ of the barrier displacement produces at most a **0.0000904** linear shift in the first-minimum crossing time and a **0.000113** shift in the first radiation-majority time. Event-time shifts follow by implicit differentiation at the unperturbed crossings. They illustrate why a large transient field gain alone cannot determine whether the radiation era disappears. Shifted initial-value integrations check the full homogeneous tangent. An independent time integrator and two sampling grids check the angular transfer functions and their peaks. [Real-time implementation](modes.py)

## Could the field have remained in its false well before the pulse?

The classical wall equations do not fix its earlier quantum state. As a separate zero-temperature control, turn off all electromagnetic fields, damping, bath interactions and metric response. In flat four-dimensional Euclidean space and on a prescribed four-sphere, compute the action of a nonconstant field saddle for the same potential. Set $x=q/F$, $A=12V/(1-2b)$, $m_f=\sqrt{Ab}/F$ and $y=x/b$. The relative potential in the rescaled problem is $P(y)=y^2/2-(1+b)y^3/3+b y^4/4$. In physical units the Euclidean action carries $S_0=\sigma L^4$ for $c=\hbar=1$, tension $\sigma$ and bulk curvature length $L$. The field in physical units is $\sqrt{\sigma}Lq$. These are the same normalizations used in the earlier wall-field work. [Field-action normalization](https://github.com/maldonado-research/HDblast/blob/cf11c3588779fe54add1039e50a5d17843c183e0/research/HDBLAST_DRIVEN_PARENT_SUPPLY_20261120/analysis/COHERENT.md)

With $s=m_f r$, the radial equation and action are

$$
y''+3\frac{h'}h y'=P'(y),\qquad
\frac{B}{S_0}=2\pi^2\frac{F^4 b}{A}\int ds\,h^3\left[\tfrac12 (y')^2+P(y)\right].
$$

In flat space $h=s$. At the origin $y'=0$, and the outer tail decays as $K_1(s)/s$. The solution gives **$B/S_0=2.87750\times10^{-11}$**. As controls we extended the radial domain, refined the mesh, recovered the flat four-dimensional dilation identity, and integrated independently outward from the central value. Inserting this same quartic into the published Adams fit gives $2.88235\times10^{-11}$, within 0.17%. [Adams, Eq. 3.14](https://arxiv.org/abs/hep-ph/9302321)

For a round four-sphere with $H_v^2=V(2+V)$, use $h=(m_f/H_v)\sin(s H_v/m_f)$ and regular data at both poles. The nonconstant profile gives **$B/S_0=2.76899\times10^{-11}$**. The first two spherical-radial fluctuation eigenvalues in units of $H_v^2$ are approximately $-258.31$ and $54.86$. The first angular sector has a zero mode from moving the center of the profile. Its nodeless eigenfunction is proportional to the derivative of the monotone profile. Higher angular sectors add a strictly positive centrifugal term. Two spatial resolutions check the single negative scalar direction and the near-zero rotation mode. The spatially constant barrier-top saddle has a much larger action here. Its scalar eigenvalues are $j(j+3)H_v^2+U_{,qq}(Fb)$; 336 eigenmodes counting multiplicities are negative. Using just the constant saddle to predict a lifetime in this parameter regime would miss that spectrum. [Sasaki, Stewart and Tanaka, fixed de Sitter quartics](https://arxiv.org/abs/hep-ph/9402247) · [Saddle equations and controls](vacuum.py)

For an illustration of what is needed to test an earlier false-vacuum preparation, assume the field was present from the bounce of that reference de Sitter shell to radius 120. The dimensionless four-volume is $2\pi^2(s_*+s_*^3/3)/H_v^4$, where $s_*=\sqrt{a_0^2 H_v^2-1}$. This gives $2.350\times10^7$. If independent nucleations occur at rate $C e^{-B}$ per model four-volume and one *chooses* $C=m_f^4=256$, a 95% probability of no bubble anywhere in this volume would require **$S_0\gtrsim9.20\times10^{11}$**. This value depends logarithmically on the chosen prefactor and uses the nonconstant fixed-background action. The actual determinant, action normalization, earlier preparation, response of gravity and dissipative environment must be supplied to predict a probability on the driven shell. In particular, the damping term used to make radiation in the classical run is absent in this Euclidean control.

## How large is the modeled axion interaction in canonical units?

Treat the electromagnetic sheet locally as a four-dimensional Maxwell field with kinetic density $k_0(X^2-B^2)/2$ and interaction density $2\lambda q\,\boldsymbol X\cdot\boldsymbol B$. This convention matches both the quoted homogeneous energy and the scalar force for the chosen, aligned field components. Write $\Phi=\sqrt{\sigma}Lq$, $\boldsymbol E_c=\sqrt{\sigma k_0}\,\boldsymbol X$ and $\boldsymbol B_c=\sqrt{\sigma k_0}\,\boldsymbol B$. The dimensionful interaction is $g_{\rm phys}\Phi\,\boldsymbol E_c\cdot\boldsymbol B_c$ with

$$
g_{\rm phys}=\frac{2\lambda L}{k_0\sqrt{S_0}},\qquad
|g_{\rm phys}|\,\omega_{\rm phys}
=\frac{2|\lambda|}{k_0\sqrt{S_0}}(L\omega_{\rm phys}).
$$

The coefficient $g_{\rm phys}$ has dimensions of length in natural units. For this benchmark $k_0=0.04$ and $2|\lambda|/k_0=10^7$. At the false-well frequency $L\omega=4$ the nominal dimensionless vertex equals one for $S_0=1.60\times10^{15}$. At the true-well frequency $L\omega=4\sqrt{(1-b)/b}=230.91$ it equals one for $S_0=5.33\times10^{18}$. Larger $S_0$ means a smaller canonical vertex at fixed model frequency. These are power-counting reference points. A physical perturbativity or unitarity test requires the dimensional tension and AdS length, a cutoff, the actual bulk-to-sheet mode normalizations and scattering or production amplitudes. Frequencies where the bulk controls the photon propagator require a different canonical normalization. This test makes no identification between the bare axion interaction and the separately imposed bath damping. [Axion and gauge kinetic conventions](../literature.md) · [Numerical inputs and evaluation](check.py)

From this directory, run `python -I -B check.py --output /tmp/hdblast-trigger-perturbations.json`. All stored numerical values agreed to within $6.7\times10^{-9}$ relative on independent Python 3.12/SciPy 1.17 and Python 3.13/SciPy 1.15 setups. [Study replay](../study.py)
