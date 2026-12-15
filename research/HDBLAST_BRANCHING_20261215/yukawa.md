# Can a Yukawa decay supply the imposed visible source?

[Replay](yukawa.py) · [45 results](yukawa.csv) · [Delayed histories](../HDBLAST_DISCHARGE_20261215/delayed.md)

**A test on fixed trajectories.** The delayed histories assume a constant visible width $g=\Gamma/m_\phi=0.01$. Suppose one simply multiplies their instantaneous energy source by the two-body phase space for a scalar decaying into fermions whose mass comes from the same scalar. How much of the required comoving transfer survives? With at most 30 Dirac species the upper bound is **0.554%** for every one of the 40 histories with previous drag 0.30. It includes every zero crossing and allows unequal couplings. A bound using only analytic estimates of the background gives **2.81%** for the same 40 cases.

These are bounds on a proposed local decay law evaluated along the original trajectories. Changing the friction changes the trajectories. The calculation neither predicts the new reheating temperature nor limits particle creation by other processes.

## From the field displacement to the threshold

Use $M=2.435\times10^{18}$ GeV, $m_\phi=0.02\,\hbar c/L$ and the [thermal normalization](../HDBLAST_THERMAL_BATH_20261215/bath.md). Measured from the potential minimum, the canonical field is $\Phi=-\sqrt{6}M Z$ because $Z'=-U$ for $\sigma=m_\phi(\tau-\tau_e)$. Let $N$ independent Dirac fields have interactions $-h_i\Phi\bar\psi_i\psi_i$ and vanishing bare masses. For equal couplings the massless vacuum width gives $h_i=\sqrt{8\pi g/N}=0.50133/\sqrt N$. More generally define

$$
 \alpha_i=\frac{h_i^2}{8\pi g},\qquad \sum_i\alpha_i=1,\qquad
 \chi=\frac{2\sqrt{8\pi g}\sqrt{6}M}{m_\phi}.
$$

Then $2m_{\psi_i}/m_\phi=\chi\sqrt{\alpha_i}|Z|$. The two-body channel opens only below unity. The trial multiplier on the imposed visible source is

$$
 F(Z)=\sum_i\alpha_i[1-\alpha_i\chi^2 Z^2]_+^{3/2},\qquad [s]_+=\max(0,s).
$$

[Garcia, Kaneta, Mambrini and Olive](https://arxiv.org/abs/2012.10756v2), Eqs. (3.2), (3.6) and (A.18), give the rate normalization, induced mass and phase-space factor. They average an oscillating condensate. Here the choice to multiply the local friction source by $F$ is a separate prescription.

Write $r=H_e/m_\phi$, $\beta$ for the initial hidden energy fraction, $Z_0=r\sqrt{(2-\beta)/3}$ and $U_0=r\sqrt{(1-2\beta)/3}$. Equal channels would be open at the switch only for $N>(\chi Z_0)^2$, a threshold between $1.95\times10^{12}$ and $2.06\times10^{12}$ at drag 0.30. For comparison, a relativistic Dirac species in equilibrium at the visible temperature contributes $4(7/8)=3.5$ to $g_*$. Even assigning the entire assumed $106.75$ to these species allows only 30. This count applies if the daughters are light and equilibrated together. Heavy, short-lived or out-of-equilibrium intermediates require their own energy and entropy accounting.

For equal couplings with $N\le30$ the initial closure is temporary. In the [delayed equations](../HDBLAST_DISCHARGE_20261215/delayed.md), $E=Z^2+U^2$, $y=H/m_\phi$, $D=3y+g\le D_0<2$. Thus the unwrapped angle $\theta=\operatorname{atan2}(U,Z)$ obeys $\theta'=1-D\sin\theta\cos\theta\ge1-D_0/2$. The first zero occurs by $\sigma=(\pi/2-\theta_0)/(1-D_0/2)<3.88$ in all 45 cases. At each zero all the channels reopen. For equal couplings the opening condition is $|\cos\theta|<1/(2\sqrt{q_F})$ with

$$
 q_F=\frac{h_i^2\,6M^2 E}{m_\phi^2}=\frac{\chi^2 E}{4N}.
$$

This uses the instantaneous energy amplitude $\sqrt{6}M\sqrt E$. Small $q_F$, slow expansion $y\ll1$ and small $g$ would support a weakly driven, perturbative picture. At drag 0.30, even for $N=30$, $q_F>110$ throughout the first six decay times, when over 95.9% of the imposed transfer occurs. The field is far from the small-amplitude regime. [Greene and Kofman](https://arxiv.org/abs/hep-ph/0003018), Eq. (17) and discussion following Fig. 10, describe the resonance parameter and the transition to perturbative production. Nonadiabatic production near zeros can matter precisely where an instantaneous mass approximation fails.

## Integrating over all openings without sampling them

We seek $I=\int_0^\infty F(Z)\,dV$, where $x=a/a_e$ and $V'=2g x^4U^2$. Define the primitive $Q(Z)=\int_0^Z F(s)\,ds$. Because $\int_0^1(1-t^2)^{3/2}\,dt=3\pi/16$, Cauchy–Schwarz gives

$$
 |Q|\le\frac{3\pi}{16\chi}\sum_i\sqrt{\alpha_i}
 \le Q_*=\frac{3\pi\sqrt N}{16\chi}.
$$

The derivative of $x^4 U Q$ is $x^4[(Z+(y-g)U)Q-U^2F]$. Integration by parts therefore replaces every narrow opening by a bounded function,

$$
 I=2g\left[U_0 Q(Z_0)+\int_0^\infty x^4 (Z+(y-g)U)Q\,d\sigma\right].
$$

To bound expansion use $W=\beta r^2$, $P=ZU$, $E_0=(1-\beta)r^2$ and $Y=\max(r,g)$. The earlier [oscillation bound](../HDBLAST_DISCHARGE_20261215/delayed.md) gives

$$
 c_-\le x^3e^{g\sigma}E\le c_+,\qquad
 c_\pm=\frac{2(E_0-D_0P_0)}{2\mp D_0}.
$$

A tighter expansion bound helps here. The finite-time identity
$V=gP_0-gx^4P+g\int_0^\sigma x^4[E+(y-g)P]\,ds$
follows by differentiating $P$. Since $x$ increases and $|P|\le E/2$,

$$
 \frac{V}{x}\le gP_0+\frac{g}{2}c_+e^{-g\sigma}
 +(1+Y/2)c_+(1-e^{-g\sigma}).
$$

Adding $x^3E$ and $W/x$ bounds $x^3y^2$ by $gP_0+(1+Y/2)c_++W$. It follows that $x^{3/2}\le 1+B\sigma$ for $B=\tfrac32\sqrt{gP_0+(1+Y/2)c_++W}$. This also makes the boundary contribution at infinity vanish.

Finally $|Z+(y-g)U|\le\sqrt{(1+Y^2)E}$. Under the change $t=g\sigma/2$, apply the triangle inequality in $L^{5/3}(e^{-t}dt)$ to $1+2Bt/g$. With $\Gamma_{\rm E}$ the Euler gamma function this gives

$$
 \int_0^\infty x^{5/2}e^{-g\sigma/2}\,d\sigma
 \le J_*=\frac2g\left[1+\frac{2B}{g}\Gamma_{\rm E}(8/3)^{3/5}\right]^{5/3}.
$$

$$
 \boxed{ I\le 2g Q_*\left[U_0+\sqrt{(1+Y^2)c_+}\,J_*\right]. }
$$

The $\sqrt N$ dependence also gives a necessary species count. At drag 0.30, the bound divided by the numerical transfer for a single species is below 0.001010. Achieving even half the transfer by this prescription on those same histories would require over 245,000 species. Changing the plasma content would require revisiting the histories themselves.

## Checks and interpretation

Use $V_c=E_0$ times the archived visible gain at $g\sigma=36$. Then $V_\infty\ge V_c$. The first two bounds on $I/V_\infty$ below use the numerical $V_c$ as denominator and inherit the [solver uncertainties](../HDBLAST_DISCHARGE_20261215/delayed.md). The last uses the analytic lower bound $gP_0+(1-Y/2)c_-(3\sqrt{c_-}/g)^{2/3}(9/20)$ for $V_\infty$. All numbers are group maxima rounded upward.

| Prior drag | Cases | One species | Up to 30 species | Up to 30, analytic denominator |
|---:|---:|---:|---:|---:|
| 0.01 | 1 | 0.875% | 4.788% | 52.33% |
| 0.03 | 1 | 0.466% | 2.550% | 25.17% |
| 0.10 | 3 | 0.200% | 1.096% | 8.24% |
| 0.30 | 40 | 0.101% | 0.554% | 2.81% |

The six-lifetime checks use $E\ge c_-e^{-6}/(1+6B/g)^2$ up to that time and $V_\infty-V(6/g)\le2c_+ e^{-6}(1+7B/g)^{2/3}$ afterwards, by the same exponential tail estimate as in the delayed study.

**Independent thermal check.** For an at-rest parent and equal-energy daughters at zero chemical potential, the net occupation factor is $(1-f)^2-f^2=1-2f=\tanh[m_\phi/(4T)]$ with $f$ the Fermi–Dirac distribution at $m_\phi/2$. Prompt equilibrium with fixed $g_*$ gives $T/T_c=(V/V_c)^{1/4}x_c/x\ge(V/V_c)^{1/4}$ until the cut. Thus even setting $F=1$,

$$
 \frac1{V_c}\int_0^{V_c}\tanh\!\left(\frac{m_\phi}{4T}\right)\,dV
 \le\frac{m_\phi}{4T_c}\int_0^1 v^{-1/4}\,dv=\frac{m_\phi}{3T_c}.
$$

At drag 0.30 this is below 3.751%. The two bounds use the same source and cannot simply be multiplied. This thermal check isolates only the occupation factor. [Drewes and Kang](https://arxiv.org/abs/1305.0267v3), Eqs. (50)–(52) and Sec. 7.2, explain why a free spectral density is inadequate at high temperature and how scattering can evade suppression. Here $T_c/m_\phi>3$ for all cases. A viable microscopic test needs the time-dependent fermion modes, their occupation and scattering, and energy-conserving backreaction on the scalar and radiation.

## Replay

Run `python3 -I -B yukawa.py` to check [yukawa.csv](yukawa.csv), or add `--write` to regenerate it. Only the standard library is used. The script joins [delayed.csv](../HDBLAST_DISCHARGE_20261215/delayed.csv) to [remap.csv](../HDBLAST_THERMAL_BATH_20261215/remap.csv) and [variation.csv](../HDBLAST_THERMAL_BATH_20261215/variation.csv) by case, stretch, prior drag and initial charge parameter. It checks the archived temperature and original tail bound. The CSV uses fractions throughout. `initial_mass_ratio_1` means $2m_\psi/m_\phi$ at $N=1$, `N_threshold` is the strict opening threshold, `qF_30_min_to_6` is a lower bound for equal couplings and `after_6_max` bounds the remaining fraction. The last five columns give the three transfer bounds, the temperature ratio and the separate occupation bound.
