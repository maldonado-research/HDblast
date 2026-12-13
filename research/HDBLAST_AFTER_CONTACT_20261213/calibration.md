# Matching both static responses

**A change of reference momentum can be made exactly invisible in the coupled equations by fixing two response coefficients.** Here we impose one explicit normalization in the finite model. With this choice, over the first 20,000 conformal time units the magnitude of the signed electric work is less than **0.0024% of the final electric energy**. The sign of the remainder is unresolved.

Use the original two-term graph and the finite histories, wave profiles, magnetic seeds, cutoff ranges and gap conventions of [the scale comparison](sensitivity.md). Both incident signals and both archived resolutions are included. The charge $q=.303$, the units and the incident signal are unchanged.

## 1. The two calibration conditions

At zero impulse and constant mass $\mu$, take the zero-frequency limit of the linear transfer functions from the electric and mass accelerations to their respective unmodified responses. The initial transient is separate from the transfer function. In [the electric channel](electric.md) and [the mass channel](trace.md) each sine kernel contributes a factor $\Omega^2/(s^2+\Omega^2)$ in the Laplace variable $s$. This tends to one at $s=0$. Write
$$
 \kappa=\frac{q^2}{2\pi^2},\quad \omega=\sqrt{r^2+\mu^2},\quad
 x=\frac K{\sqrt{K^2+\mu^2}},\qquad L=\operatorname{asinh}(K/\mu).
$$
Choose the local terms to cancel both of these zero-frequency coefficients. Thus
$$
 \begin{aligned}
 Z_E&=G(0)=\frac\kappa2\int_0^K
  \frac{r^2}{\omega^3}\left(1-\frac{r^2}{3\omega^2}\right)dr
 =\frac\kappa3(L-x+x^3/6),\\
 \frac32 Z_m&=S_m(0)=\frac\kappa2\int_0^K\frac{r^4}{\omega^5}\,dr
 =\frac\kappa2(L-x-x^3/3).
 \end{aligned}
$$
The formulas follow by substituting $r/\omega$ in each integral. The mass response here is the fourth current component, before multiplication by $\mu$. Both coefficients use the **contact** mass and stay constant during evolution. Since $Z_E-Z_m=\kappa x^3/6>0$, one common logarithmic scale alone cannot enforce both conditions.

For any reference momentum $p_0>0$ let $Z(p_0)=(\kappa/3)\log(K/p_0)$. Add finite terms $Z_E-Z(p_0)$ and $Z_m-Z(p_0)$ to the respective subtraction coefficients. These differences have finite limits for fixed $p_0$ as $K$ grows, because $L-\log K\to\log(2/\mu)$ and $x\to1$. At each fixed $K$ the totals are identical for all $p_0$.

## 2. Energy, gravity and the recomputed trajectory

Use the [finite shell conventions](../HDBLAST_INITIAL_STATE_20261213/logshell.md). The matched quantities are
$$
 \widetilde D=D-\tfrac12 Z_E|y|^2-\tfrac34 Z_m(m')^2,\qquad
 \widetilde{\mathcal J}=\mathcal J-Z_Ey',\qquad
 \widetilde M=M-\tfrac32 Z_m\mu m'' .
$$
Consequently $\widetilde D'=y\cdot\widetilde{\mathcal J}+\alpha'\widetilde M$ for $m=\mu\alpha$. The wave acceleration has coefficient $1-Z_E$, and the positive auxiliary energy
$$
 Q_+=D+\tfrac12\big[|x_{\rm wave}|^2+(1-Z_E)|y|^2\big]
$$
satisfies $Q_+'=g\,x_{\rm wave}\cdot y+M\alpha'$. Here $x_{\rm wave}$ is the vector of magnetic amplitudes. With $\xi_m=3\epsilon Z_m\mu^2/(4\lambda^2)$ the density and trace entering gravity obey
$$
 \widetilde r=r_+-\xi_m H^2,\qquad
 \widetilde{\mathcal T}=\mathcal T_+-2\xi_m(\dot H+2H^2),\qquad
 4\widetilde r-\widetilde{\mathcal T}=4r_+-\mathcal T_++2\xi_m\dot H.
$$
Thus the coefficient of $\dot H$ is $1+2\xi_m(1+\widetilde E)$, where $\widetilde E$ includes the adjusted shell density. The gap equation and initial gap convention use this same energy.

The [arithmetic checks](calibration.py) give $.023<Z_m<Z_E<.04$. These bounds place each coefficient separately inside the estimates for the [finite contact contraction](../HDBLAST_INITIAL_STATE_20261213/contact.md) and the shell. The wave denominator and the bound on $|x_{\rm wave}\cdot y|$ use $Z_E$. The mass subtraction, gravity coefficient and initial density shift use $Z_m$. The derivations require no equality between them. The contact map therefore remains a contraction, and the bounds of [the nonlinear calculation](history.md) apply with $\chi=G(0)-Z_E=0$. Both the initial map and the finite evolution equations are exactly the same for every compensated $p_0$, so uniqueness gives the same trajectory. This statement concerns the specified compensation, without any fit to measurements.

Let $\mathscr R$ denote the signed integral of $y\cdot\widetilde{\mathcal J}$ divided by $|y(T)|^2/2$ at $T=20000$. The [refined work bound](refine.md) gives
$$
 \left|\int_0^T\widetilde{\mathcal J}\,d\eta\right|<3\times10^{-21},\qquad
 |\mathscr R|<.000024 .
$$
This bounds a remainder after matching two static coefficients. It does not imply that the microscopic current vanishes or that the work is irreversible.

## 3. A zero of the uncompensated work

For comparison take the common prescription $Z_E=Z_m=Z(p_0)$ **without** finite terms and vary $p_0$ from $\mu$ to one. Throughout this interval the two endpoint comparisons in [sensitivity.md](sensitivity.md) give the same bounds on the coefficients and $.9997<1+\chi<1.001724$, where
$$
 \chi=\chi_K-\delta(p_0),\qquad
 \chi_K=G(0)-Z(1),\qquad
 \delta(p_0)=\frac\kappa3\log(1/p_0).
$$
The contraction bound is uniform. At fixed cutoff the initial map is continuous in $p_0$, so its fixed point is continuous as well. With finite mode measure and mass bounded away from zero the subsequent equations are locally Lipschitz in the state with continuous parameter dependence. The shell estimates keep the solutions in the regular domain on this interval. Thus the work ratio is continuous since its denominator is bounded away from zero.

The opposite signs at the two endpoints imply at least one zero for each fixed choice of the other data. At any such zero the refined estimate $|\mathscr R-\chi|<.000024$ and $.001722<\chi_K<.001724$ give
$$
 .001698<\delta(p_0)<.001748,\qquad .323<p_0<.335.
$$
This is an existence statement. Neither uniqueness nor a common zero for all histories follows. Selecting a scale by forcing zero work is different from matching the static responses above.

All of these results use the finite local model. They do not determine the physical electromagnetic and gravitational couplings, establish covariant renormalization or remove a possible instability at much larger cutoffs. The comparison isolates which part of the work depends on the local normalization.
