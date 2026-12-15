# A slower exit can preserve all the hidden charge

[Study guide](README.md) · [135 numerical results](delayed.csv) · [Source](delayed.cjs) · [Short-exit bound](timing.md)

**The fixed-energy condition matters.** If expansion continues while a massive field oscillates, the field can redshift more slowly than radiation. The hidden fluid can then keep its charge and still end up making a much smaller contribution to the total energy. We test this alternative by resolving the scalar oscillations. We also derive upper and lower bounds on the small-width behavior without replacing the oscillating field by pressureless matter.

## 1. What changes at the end of sustained acceleration?

Take the same 45 states as the fast-exit calculation. Stop the scalar interaction with the hidden fluid at the first end of sustained acceleration. Let the hidden fluid expand adiabatically and keep its equation of state $p=\rho/3$, comoving entropy and comoving charge. The remaining canonical field oscillates in its quadratic potential. It loses energy to an initially empty **visible** gas through a constant positive friction coefficient $\Gamma$. Both radiation fluids redshift normally and we assume prompt visible thermalization.

This is an imposed change of interaction. The preceding charged dynamics has no switch of its own. A microscopic theory would need to explain how the coupling to the hidden charge turns off, why visible decays dominate, why the hidden species remain relativistic and why thermal corrections and scattering can be neglected. Subsequent oscillations can produce brief intervals of negative pressure.

Use $m=.02$ in the previous dimensionless units, physical mass $m_\phi=m/L$, $\sigma=m_\phi(\tau-\tau_e)$ in natural units, $g=\Gamma/m_\phi$, $x=a/a_e$, $y=H_{\rm phys}/m_\phi$, $Z=z/m$, $U=u/m$. From here on a prime denotes $d/d\sigma$. The previous drag is a label only. Write $E=Z^2+U^2$, $P=ZU$ and $D=3y+g$. Denote $2x^4w_{\rm vis}/m^2$ by $V$ and $2x^4w_{\rm hidden}/m^2$ by $W$. Then

$$
 Z'=-U,\quad U'=Z-DU,\quad x'=xy,\quad
 V'=2g x^4U^2,\quad W'=0,\qquad y^2=E+(V+W)/x^4.
$$

Here $x_0=1$, $V_0=0$, $W=\beta y_0^2$, $E_0=(1-\beta)y_0^2$. At the first end of acceleration, $Z_0^2=2U_0^2+W$, and the initial field and velocity are both positive. The total radiation-scaled energy satisfies

$$
 (x^4 E+V+W)'=yx^4(4E-6U^2).
$$

The right side is the scalar stress trace times expansion in these units. Its integral can be positive. The change of the radiation-scaled budget follows from the expansion work in the conservation equation. No extra energy is injected at the switch.

## 2. A bound without averaging the oscillations

Assume $0<g$ and $D_0=3y_0+g<2$. This holds in all trials, with $D_0<1.595$. Differentiating the Friedmann equation gives $y'=-3U^2-2(V+W)/x^4\le0$. Define $A=x^3e^{g\sigma}$. Direct differentiation cancels the fast terms,

$$
 \boxed{\big[A(E-DP)\big]'=-D' A P.}
$$

Since $|P|\le E/2$, the factor $E-DP$ is positive and
$-1/(2+D)\le P/(E-DP)\le1/(2-D)$. Integrating the logarithmic derivative between these bounds and using $1-D/2\le(E-DP)/E\le1+D/2$ gives

$$
 c_-=\frac{2(E_0-D_0P_0)}{2+D_0}\le AE\le
 \frac{2(E_0-D_0P_0)}{2-D_0}=c_+ .
$$

For instance, the lower bound on $A(E-DP)$ is $(E_0-D_0P_0)(2+D)/(2+D_0)$. Thus $V'\le2g c_+ x e^{-g\sigma}$ and $V\le2c_+ x$ by monotonicity of $x$. Integrating $(x^{3/2})'=(3/2)\sqrt{x^3E+(V+W)/x}$ yields

$$
 1+\frac{3\sqrt{c_-}}{g}(1-e^{-g\sigma/2})\le x^{3/2}\le1+B_s\sigma,
 \qquad B_s=\tfrac32\sqrt{3c_++W}.
$$

Using $2U^2=E-P'-DP$ and integrating by parts now gives

$$
 V_\infty=gP_0+g\int_0^\infty x^4\big[E+(y-g)P\big]\,d\sigma .
$$

The boundary term at infinity vanishes by the upper bounds on $x$ and $AE$. Put $M=\max(y_0,g)$. The bracket lies between $(1-M/2)E$ and $(1+M/2)E$. With $u=g\sigma$, the lower integral uses $\int_0^\infty e^{-u}(1-e^{-u/2})^{2/3}du=9/20$. The upper one uses concavity of the power $2/3$ under a unit exponential distribution. Therefore

$$
 (1-M/2)c_-(3\sqrt{c_-})^{2/3}\frac9{20}
 \le g^{2/3}(V_\infty-gP_0)
 \le (1+M/2)c_+(g+B_s)^{2/3}.
$$

At fixed initial state with $3y_0<2$, both bounding factors have positive finite limits as $g\to0^+$. The equivalent extra radiation consequently obeys

$$
 \boxed{\Delta N_{\rm eff}=B_\nu W/V_\infty=\Theta(g^{2/3})},
 \qquad B_\nu=\frac47(10.75)(10.75/106.75)^{1/3}.
$$

This argument provides an order bound. A [separate derivation](limit.md) obtains the leading coefficient using a monotone quantity and the slow time limit. We make no claim of priority for the exponent. Slower decays cannot be taken arbitrarily far in cosmology. Particle thresholds, reheating before nucleosynthesis, perturbation growth and the assumed constant equation of state all need consideration.

For a calculation stopped after $n$ decay times, the same upper estimate on $V'$ and concavity give

$$
 0\le V_\infty-V(n/g)\le 2c_+e^{-n}\,[1+B_s(n+1)/g]^{2/3}.
$$

At $n=36$ this bound divided by computed $V$ is below $1.8\times10^{-14}$ in the 135 rows. It bounds the remaining integral only. Numerical integration and physical model errors are separate.

## 3. Reconstructing the same endpoints and locating the pivot again

We use two calculations of the starting state. First invert the previous sudden-decay mapping. Its present radius divided by the scale factor at the end of acceleration is $R_0/a_e=H_* e^{-N_{\rm left}}/k_*$ in Mpc, with $H_*=H_{{\rm phys},*}L$ and $k_*=.05$ per Mpc. The [previous conversion](../HDBLAST_SCALAR_POWER_20261214/history.py) gives the hypothetical visible density $w_{\rm vis,e}$ if the scalar converted immediately, hence $y_0=\sqrt{2w_{\rm vis,e}/(1-\beta)}/m$. Separately integrate [the charged force](../HDBLAST_THERMAL_BATH_20261215/evolve.md) forward from both [original](../HDBLAST_SCALAR_POWER_20261214/match.csv) and [modified](../HDBLAST_SCALAR_POWER_20261214/retimed.csv) shell data. The replay compares the final expansion rate, field phase, hidden fraction and charge parameter, and recovers the earlier reference crossing.

The late solver uses $U=\sqrt E\sin\phi$, $Z=\sqrt E\cos\phi$, $\phi'=1-D\sin\phi\cos\phi$ and $(\ln E)'=-2D\sin^2\phi$. It integrates the radiation source and the total stress trace separately. Fourth-order Runge–Kutta with steps .04 and .02 in $\sigma$ tests relative convergence of $V$ and absolute convergence of $\ln x$ to $10^{-6}$. The independently integrated energy identity is checked to relative error $10^{-8}$ on the finer grid. The earlier phase uses steps at most .025 and .0125 in e-folds and checks reference-crossing quantities to relative error $10^{-6}$.

Define the visible gain $J=V/E_0$ at the numerical cut. Compared with instant scalar decay at the end of acceleration, the inferred radius and the reference harmonic both grow by $J^{1/4}$, the curvature magnitude falls by $J^{-1/2}$ and the hidden contribution falls by $J^{-1}$. The code locates the crossing on the earlier solution again for every $J$. It does not recalibrate lengths or compute a new power spectrum.

## 4. Results for the 40 strongest-drag histories

| $\Gamma/m_\phi$ | $J$ | Extra neutrino units | E-folds after the new reference crossing until sustained acceleration ends |
|---:|---:|---:|---:|
| .01 | 8.596–8.648 | .0803–.0888 | 55.676–55.691 |
| .03 | 4.406–4.424 | .1569–.1733 | 55.845–55.860 |
| .10 | 2.355–2.359 | .2943–.3242 | 56.004–56.018 |

All 40 cases reach the trial target .10 at the smallest rate without charge removal. The same assumptions with the fastest rate miss even .20. These three rates are selected comparisons and do not locate a precise transition. The short-exit inequalities remain valid under their fixed-budget assumptions.

[The table](delayed.csv) uses **rate** for the new dimensionless width, **expansion** for $\ln x$ at the cut, **visible_gain** for $J$ and **delta** for the equivalent excess radiation. **temperature_GeV** is the visible temperature at that cut under instant local thermalization, not the maximum temperature or a measurement. **K_new** is the updated curvature magnitude. **pivot_N** counts from the shell match. **remaining**, **H_pivot**, **X_pivot** and **Q_pivot** describe the remapped reference mode. The last column uses the earlier convention for the drag ratio.

An observational test needs a microscopic switch and an actual hidden-sector temperature history. It also needs scalar and charge perturbations propagated through decay, including possible relative-density fluctuations. These examples show why a charge-removal claim must specify how long reheating lasts.