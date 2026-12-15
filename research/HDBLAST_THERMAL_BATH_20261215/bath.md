# Can the shell and the heat bath share one bulk?

## Physical question

The [previous calculation](../HDBLAST_SCALAR_POWER_20261214/README.md) evolved two incident pulses on a closed shell, crossed an energy barrier and used a scalar field plus radiation to sustain expansion. After the bounce it switched to an expanding, spatially flat, four-dimensional approximation. The scalar transferred energy to the radiation at an assumed rate. The calculation also used a temperature inferred from the fluid energy assuming 106.75 relativistic degrees of freedom. Can a five-dimensional model justify these choices together?

[Holographic Warm Inflation](https://arxiv.org/abs/2612.08191v1) by Sundrum and Xu constructs a driven thermal state using a charged gravitational solution. Its fifth dimension represents a strongly coupled quantum system through a dual description. HDblast also has an extra dimension. Equating their length scales or their gravitational couplings is an additional hypothesis. The paper does not model our launch, specify the shell initial conditions or compute our fluctuation spectrum. The comparison below uses its leading constitutive equations as tests of a proposed identification.

## Dictionary

Set $c=\hbar=k_B=1$. In HDblast the unit of time and length is $L$. The reduced Planck mass is $\bar M_4$, $\ell=\bar M_4 L$ and $M_5^3=\bar M_4^2/L$. Use $H=H_{\rm phys}L$, $\Phi=\sqrt6\,\bar M_4\phi$, $u=d\phi/d(\tau/L)$, $\rho_r=6\bar M_4^2 w/L^2$, $g=\gamma_b L$, $Q=g/(3H)$, with $\tau$ physical proper time. In the [comparison solution](../HDBLAST_SCALAR_POWER_20261214/method.md), dots in the following two lines use dimensionless time.

$$
 H^2=z^2+u^2+2w,\quad \dot H=-3u^2-4w,\qquad
 \dot z=-mu,\quad \dot u=mz-(3H+g)u,\quad \dot w=gu^2-4Hw.
$$

Here $z^2/2$ is the potential on its descending branch. The [prior matching rows](../HDBLAST_SCALAR_POWER_20261214/match.csv) start this comparison at 6 or 7 e-folds of expansion relative to first contact. It changes the expansion rate by about 0.3% at the match. This approximation does not describe five-dimensional perturbations.

For the proposed bath write $k_s$ for inverse AdS radius, $M_{5s}$ for its reduced five-dimensional gravity scale and $C=(M_{5s}/k_s)^3=(N_c/2\pi)^2$. The paper's $\kappa_5$ equals $M_{5s}^{-3}$ in this convention. Use $t=q^2\in(0,1)$ for squared charge, $r_J$ for the relative current normalization and $F_\phi$ for the coupling scale. Write $\kappa_h=2\pi T$ for the horizon surface gravity in physical units. To leading order, [equations 19, 24 and 25](https://arxiv.org/pdf/2612.08191v1) give

$$
 \rho=3p=\frac{3 C}{32}\frac{1+2t}{(1-t)^4}\kappa_h^4,\qquad
 n=\frac{\sqrt3 C}{4r_J}\frac{\sqrt t}{(1-t)^3}\kappa_h^3,
$$

$$
 \frac{\gamma_b}{H_{\rm phys}}=
 \frac{9C}{2}\frac{t}{(1-t)^2(1+2t)}
 \left(\frac{\kappa_h}{r_J F_\phi}\right)^2.
$$

The pressure is $p$, charge density $n$, and $\rho$ denotes the thermal sector alone. The source's steady balances in Eq. 26 require $4H_{\rm phys}\rho=\gamma_b (d\Phi/d\tau)^2$ and $3H_{\rm phys}n=\gamma_b F_\phi\, d\Phi/d\tau$ on the positive branch. We use these relations in their slow, high-temperature limit. Our subsequent time-dependent extensions are hypotheses.

## The scale problem

The paper assumes small $\alpha=H_{\rm phys}/\kappa_h$, a near-boundary ultraviolet brane and charge away from extremality. Small $\kappa_h/k_s$ is an additional scale test. Near extremality the radius test $w_{\rm uv}/w_h\simeq\kappa_h/[2(1-t)k_s]$ also matters. The high-temperature formulas lose predictive control when these separations fail. A finite horizon temperature does not imply a global thermal state for all correlators.

With $k_s=1/L$ the product $\alpha(\kappa_h/k_s)=H$. In the eight primary calibrations $H$ lies between .0580 and .1200. At least one of the two ratios is therefore at least .240, independently of the energy match. If the sector also uses $M_{5s}=M_5$, then $C=\ell^2$. Its energy density alone, with $\rho\le\rho_r$, gives

$$
 \left(\frac{T}{H_{\rm phys}}\right)^4
 \le \frac{4w}{\pi^4 H^4}\frac{(1-t)^4}{1+2t}.
$$

The largest neutral limit is .4090 for **the temperature ratio** across the 48 fits. Since the high-temperature approximation is inconsistent here, this is a failed consistency check. It does not predict the temperature of a cold solution. Even if we relax both identifications, matching the original energy and temperature would require $C\le106.75/(45\pi^2)=.24036$, putting the inverse AdS radius above $M_{5s}$.

[Allowing a distinct sector](hierarchy.md) opens a limited range. We test what happens to its [fluctuations](charge.md), [energy transfer over time](transport.md), [primordial calibration](refit.md) and [exit to visible radiation](exit.md). A microscopic action would have to specify whether the sector is additional, how it contributes to four-dimensional gravity and how it communicates with the visible fields. Counting the same degrees of freedom as both bulk stress and separate brane matter could double count their energy.
