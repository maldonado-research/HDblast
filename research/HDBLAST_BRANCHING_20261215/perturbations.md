# Can a compensated radiation perturbation change the curvature?

[Study guide](README.md) · [Transfer coefficients](perturbations.csv) · [Verification code](perturbations.py) · [Delayed decay](../HDBLAST_DISCHARGE_20261215/delayed.md)

**Yes, if the visible sector subsequently releases entropy into its light particles.** A spatial change in the fraction of scalar energy going to hidden radiation initially leaves the total radiation density unchanged. The visible sector then heats its remaining particles as species become nonrelativistic. Regions with more hidden radiation receive less of this heating. This converts some of the relative perturbation into a curvature perturbation.

## A particular long-wavelength mode

Work to leading order in spatial gradients, with all scales of interest well outside the Hubble radius. Compare homogeneous patches on the same initial uniform-density slice. Fix the scalar energy, oscillation phase, pre-existing radiation, charge and total decay coefficient $\Gamma$. Allow a common adiabatic curvature $\zeta_{\rm ad}$ and **one** extra fluctuation in a spectator of negligible stress that sets a locally constant hidden energy fraction $0<B<1$. The spectator is an assumption. If the complete initial state is purely adiabatic and $B$ is a uniform parameter, this source vanishes.

During decay both gases have $p=\rho/3$, with no feedback on the scalar. Splitting the source in two leaves the equations for the scalar, total radiation and expansion unchanged at every time. Thus the same [oscillation-resolved solutions](../HDBLAST_DISCHARGE_20261215/delayed.csv) apply. Let $V$ be the total comoving radiation produced by decay, $W$ the initial hidden comoving radiation and $R=W/V=A/B_\nu$, with $A$ the old `delta` column. Once the scalar is negligible the hidden and visible comoving energies in units of $V$ are

$$
 h(B)=R+B,\qquad v(B)=1-B,\qquad h+v=1+R.
$$

A bar denotes a homogeneous reference patch. On uniform total density slices in a radiation plateau, define $\zeta_i=\zeta+\frac14\ln(\rho_i/\bar\rho_i)$ by the separate-universe prescription. Here $\zeta$ is the perturbation of integrated expansion from an initial flat slice. Just after decay $\zeta=\zeta_{\rm ad}$, so

$$
 \zeta_h=\zeta_{\rm ad}+\tfrac14\ln(h/\bar h),\qquad
 \zeta_v=\zeta_{\rm ad}+\tfrac14\ln(v/\bar v).
$$

Hence, **at finite amplitude** in this approximation,

$$
 S_{hv}\equiv3(\zeta_h-\zeta_v)=\frac34\ln\frac{\Delta(B)}{\Delta(\bar B)},\qquad
 \Delta(B)=B_\nu\frac{h}{v},\qquad
 B_\nu=\frac47(10.75)\left(\frac{10.75}{106.75}\right)^{1/3}.
$$

Here $\Delta$ is the idealized hidden excess in neutrino units. The perturbation is compensated in **total radiation energy**. The hidden and visible densities vary in opposite directions. This differs from the familiar compensated baryon and cold dark matter mode.

## What changes before neutrino decoupling?

Assume separate visible entropy conservation after decay, a massless hidden sector, negligible matter and equilibrium visible plateaus with equal energy and entropy degrees of freedom $106.75$ and $10.75$. Then $a^3g_s T^3$ is conserved and $a^4\rho_v\propto g_\rho g_s^{-4/3}$. The change multiplies visible comoving energy by $F=(106.75/10.75)^{1/3}$ in every patch. The hidden energy retains multiplier one. Compare patches **on a uniform radiation density slice** after the change, while neutrinos are still part of the visible bath. Their local temperatures may differ.

For $D=h+Fv$, the additional local expansion satisfies $e^{4(\zeta_1-\zeta_{\rm ad})}=D/\bar D$. The curvature and hidden fraction at this second plateau obey

$$
 \boxed{\zeta_1=\zeta_{\rm ad}+\tfrac14\ln\frac{D}{\bar D}},\qquad
 f_1(B)=\frac{h}{D}=\frac{\Delta(B)}{\Delta(B)+(4/7)10.75}.
$$

The common multiplier cancels in each component curvature between plateaus, so $S_{hv}$ persists. This endpoint argument allows the visible equation of state to vary through the transition. It requires identical thermal histories as functions of local temperature and no subsequent mixing of the sectors.

Write $f_0=\bar h/(\bar h+\bar v)$ and use $\bar f_1$ for the late reference fraction. At first order in the **absolute** change $\delta B=B-\bar B$,

$$
 S_{hv}=\frac34\left(\frac1{\bar h}+\frac1{\bar v}\right)\delta B,\qquad
 \zeta_1-\zeta_{\rm ad}=\frac{\bar f_1-f_0}{3}S_{hv}
 =\frac{1-F}{4\bar D}\delta B,\qquad
 \delta f_1=\frac43\bar f_1(1-\bar f_1)S_{hv}.
$$

Here $\delta f_1=\delta\rho_h/\bar\rho_{\rm rad}$ on that slice. Setting $F=1$ recovers exact compensation. Even a spectator statistically independent of $\zeta_{\rm ad}$ induces a curvature–entropy cross spectrum $P_{\zeta_1 S}=(\bar f_1-f_0)P_{SS}/3$ at linear order. Its sign is negative for $F>1$ with the stated sign convention.

Any independently conserved, nonzero charge density $n$ initially adiabatic and untouched by neutral decays has $\zeta_n=\zeta+\frac13\ln(n/\bar n)=\zeta_{\rm ad}$. It then has $3(\zeta_n-\zeta_v)=-\frac34\ln(v/\bar v)$, or $f_0 S_{hv}$ at linear order. A relic produced later with spatially uniform yield per visible entropy instead inherits $\zeta_v$. This distinction matters when specifying matter initial conditions.

## Numerical size and limitations

For the 40 histories at drag $0.30$ and $\Gamma/m_\phi=0.01$, take $\bar B=0.003$. The derivatives per unit change in $B$ are

| Quantity | Minimum | Maximum |
|---|---:|---:|
| Relative entropy $S_{hv}$ | 22.757 | 24.873 |
| Total curvature $\zeta_1$ | −0.132174 | −0.131992 |
| Hidden share $f_1$ | 0.467531 | 0.467603 |

For a test change of one part per million in the branch, $\delta B=10^{-6}$, the entropy response is about $2.4\times10^{-5}$ and the change in hidden share is about $4.68\times10^{-7}$. The example supplies no fluctuation amplitude from microphysics. Small hidden fractions can amplify the relative entropy variable while suppressing its weight in the stress tensor.

Run `python3 -I -B perturbations.py` here to check the 135 input histories at both $\bar B=0.001$ and $0.003$. The program reconstructs uniform-density patches with $\delta B=\pm\bar B/2$, checks the nonlinear identities at both plateaus, tests the late derivatives by centered differences and compares the 270 rows to the stored CSV. Use `--write` to regenerate it. These are algebraic and numerical consistency checks within the model.

The coefficients do **not** set a CMB limit on $B$ or its power spectrum. That would require specifying the spectator fluctuations and correlations, the origins of matter and charge, neutrino decoupling, and a Boltzmann evolution with the appropriate hidden collisions and anisotropic stress. Free-streaming and tightly coupled radiation give distinct signatures even at the same background density. A fixed-width modulation alone has no implication for the origin of the initial shell.

For the long-wavelength method see [Lyth, Malik and Sasaki](https://arxiv.org/abs/astro-ph/0411220). For extra-radiation isocurvature from decays see [Kawasaki et al.](https://arxiv.org/abs/1107.4962). For mode-dependent observational analyses see [Ghosh, Kumar and Tsai](https://arxiv.org/abs/2107.09076) and [Chang et al.](https://arxiv.org/abs/2510.01309).
