# How hot could the sector be at the pivot?

The [previous calibration](../HDBLAST_SCALAR_POWER_20261214/calibration.csv) treated the radiation as a fluid with 106.75 effective energy degrees of freedom. Can a holographic sector supply its energy density, drag **and** temperature? The answer depends on how the bulk and sector scales are related.

This is an inverse test at one instant. We use the leading high-temperature expressions in [the dictionary](bath.md), from [Sundrum and Xu, Eqs. 19 and 24–26](https://arxiv.org/abs/2612.08191). A failure of the high-temperature assumptions makes their extrapolation unreliable. We do not infer the actual cold or intermediate-temperature solution from those formulas.

## Removing the sector normalization

Keep $H=H_{\rm phys} L$, $\ell=\bar M_4 L$ and $W=M_5 L=\ell^{2/3}$ from the [shell convention](../HDBLAST_SCALAR_POWER_20261214/inventory.md). Denote the proposed sector's inverse AdS radius by $k_s$, its reduced bulk mass by $M_{5s}$, and its normalization by $C=(M_{5s}/k_s)^3=(N_c/2\pi)^2$. The comparison uses $X=T/H_{\rm phys}$, $\kappa_h=2\pi T$ and $t=q^2$ with $0<t<1$. Allow the sector to carry fraction $\eta\le1$ of the fluid energy and supply the full drag $g/L$. At the pivot write

$$
\delta=\frac{4w}{H^2},\qquad Q=\frac{g}{3H},\qquad
J=\frac{\eta\ell^2\delta}{\pi^4H^2}=\frac{2\eta\delta}{\pi^6 A_s r_{\rm vac}}.
$$

The second expression follows from the previous four-dimensional vacuum tensor estimate. The first expression is independent of that estimate. In the archived flat background $\epsilon=-\dot H/H^2=(3u^2+4w)/H^2$ and $D_r=gu^2/(Hw)=4+d\ln w/d\ln a$. Thus $\delta=\epsilon\,4Q/(D_r+4Q)$ without imposing steady state. An exactly steady fluid receiving all the energy would also need $D_r=4$. Here we relax that requirement and test necessary local relations for the assumed density and drag. A persistent partial energy fraction would require a separate balance law.

The physical sector energy is $\eta\,6\bar M_4^2 w/L^2$. Substituting the charged energy law, then eliminating $C$ from the drag law, gives

$$
 R(t)=\frac{(1-t)^4}{1+2t},\qquad f(t)=\frac{\sqrt t(1-t)}{1+2t},
$$

$$
 C X^4=J R(t),\qquad
 \frac{r_J F_\phi}{\kappa_h}\,X^2=
 \sqrt{\frac{3J}{2Q}} f(t).
$$

The first expression measures how much heat a fixed fluid density can support. The second bounds the interaction scale $F_\phi$ even if the central charge is adjustable. The logarithmic derivative of $f$ changes sign at $1-5t-2t^2=0$. Therefore $f$ peaks at $t_f=(\sqrt{33}-5)/4$, giving $f_{\max}=0.2558744$.

**Same bulk.** For $k_s=1/L$ and $M_{5s}=M_5$, $C=\ell^2$. The most optimistic temperature is then the neutral limit $X\le (4\eta w)^{1/4}/(\pi H)$. A positive charge reduces it further. The neutral endpoint itself cannot generate the required drag at finite coupling scale. Even before using the fitted $w$, acceleration implies $\delta<1$ and hence $X<1/(\pi\sqrt H)$. For the actual 48 rows with $\eta=1$, the neutral limiting values span 0.11464–0.40899. The corresponding expansion parameter $\alpha=H_{\rm phys}/\kappa_h$ is at least 0.389, outside a clean $\alpha\ll1$ regime. This result diagnoses a scale mismatch in the proposed high-temperature identification.

**Same temperature.** With $X=X_{\rm old}$ and the same fluid energy, $C=\eta\,106.75\,R(t)/(45\pi^2)\le0.24036$. Thus $M_{5s}/k_s<0.623$, far below a classical gravity hierarchy. Also $r_J F_\phi/\kappa_h$ can be at most 0.117–0.922, depending on the row. With $r_J\ge1$ this leaves no room for $\kappa_h\ll k_s\lesssim F_\phi$. Sharing the radius alone would give $\kappa_h L=8.62$–43.51 at the archived temperatures. A different assignment of gravity scales cannot retain all three original inputs within these assumptions.

## Temperature ceilings with a second sector

Consider a separate sector as a diagnostic. We leave the original four-dimensional gravitational coupling fixed. An actual additional bulk would need a derivation of how gravity is localized. Adopt $\eta=r_J=1$ and the illustrative cuts

$$
 \kappa_h/k_s\le b=0.1,\qquad k_s/M_{5s}\le d=0.1,\qquad k_s/F_\phi\le1.
$$

These are explicit numerical choices. They do not supply an error bound. We optimize over the charge. The gravity cut gives $X\le U(t)=[J d^3 R(t)]^{1/4}$.

* **Independent gravity scale.** There must be room for $\kappa_h/b\le k_s\le F_\phi$, so $X\le V(t)=[b\sqrt{3J/(2Q)}f(t)]^{1/2}$. The maximum of $V$ is at $t_f$.
* **Shared fundamental mass, different radius.** Here $k_s L=W/C^{1/3}$. Substitution into $F_\phi\ge k_s$ gives
$$
 X\le V(t)=\left[\frac{2\pi H}{W}J^{1/3}\sqrt{\frac{3J}{2Q}}\,
 \frac{\sqrt{t}(1-t)^{7/3}}{(1+2t)^{4/3}}\right]^{3/7}.
$$
  This expression peaks at $t_s=(\sqrt{105}-9)/12$, from $1-9t-6t^2=0$. We must still check the cut on $\kappa_h/k_s$.

In either calculation $U$ decreases while $V$ rises to a unique maximum and then decreases. The maximum of $\min(U,V)$ therefore occurs at the peak of $V$ or an earlier crossing of $U=V$. [The solver](hierarchy.py) locates this point by bisection where needed, reconstructs $C$, $k_s$ and $F_\phi$, and checks the cuts and original leading equations. In the shared case the extra cut on $\kappa_h/k_s$ passes at each maximizing point for these rows. A separate grid tests the numerical maximum. These ceilings use only the stated conditions. In particular, small $\alpha$ and a valid bulk state require additional checks.

| Drag | Initial state | Old $X$ | Common bulk, neutral limit | Shared mass ceiling | Independent ceiling |
|---:|---|---:|---:|---:|---:|
| .01 | Minimal | 11.53 | .115 | 1.405 | 1.431 |
| .01 | Thermal | 15.28 | .115 | 1.855 | 1.898 |
| .03 | Minimal | 21.54 | .157 | 2.548 | 2.658 |
| .03 | Thermal | 25.34 | .157 | 2.978 | 3.127 |
| .10 | Minimal | 49.69 | .241 | 5.002 | 5.971 |
| .10 | Thermal | 51.69 | .241 | 5.174 | 6.212 |
| .30 | Minimal | 115.56 | .409 | 8.084 | 12.168 |
| .30 | Thermal | 119.34 | .409 | 8.310 | 12.565 |

These are the eight primary examples at input 0, match 7 and starting ratio 5. Across [all 48 calibrations](hierarchy.csv) the shared-mass ceiling never exceeds 8.310. Only the independent sector at drag .30 can attain $X=10$ under the trial cuts. For example, choose $q=1/3$, $X=10$ and $k_s=12\kappa_h$ for the minimal .30 row. The solution gives $C=2189.59$, $k_s/M_{5s}=0.0770$, $k_s/F_\phi=0.8102$ and $\alpha=1/(20\pi)$. The last two trial columns give $C$ and $k_s/F_\phi$ for this choice in each row, including infeasible points.

This example passes a local scale test. Its temperature is much lower than the temperature used to fit the power. A physical continuation would have to solve the charged dynamics, determine the perturbation noise, and explain how the energy reaches visible radiation. The old spectrum and entropy conversion cannot simply be carried over.
