# A bound on heating when the same particles change the potential

[Study guide](README.md) · [Derivation of the force error](radiative.md) · [Code](cap.py) · [135 bounds](cap.csv) · [320 weak-coupling checks](weak.csv)

**For the 40 strong-drag histories, a single Gaussian burst can leave less than 12.63 parts per million of the nonhidden energy in particles and visible light combined at the first turn** if all of the following conditions hold.

* At most 160 Dirac species have constant Yukawa coupling magnitudes $h_i$, zero bare masses and no initial population. They are the only new contribution to the fitted static one-loop potential.
* After a free choice of mass and quartic counterterms, their residual force is at most 1% of the target quadratic force throughout $\Phi_e/2\le|\Phi|\le\Phi_e$. Here $\Phi_e$ is the magnitude at the end of sustained acceleration. The tolerance and species limit are choices for this test.
* Use the exact quadratic equations, the same exit and crossing states, and the Gaussian prescription in [the kinetic study](kinetic.md). Apply the force test separately as a criterion for choosing couplings. The equations do **not** evolve the loop correction. There is no claim that these numbers bound a trajectory recomputed with a changed potential.
* After that burst each particle free streams until it decays, at any time, into visible radiation. There are no other sources, further production events or interactions that feed energy back from the radiation before the turn. The field can exchange work with live particles.

The width ratio is now allowed to vary. The fixed value 0.01 used in the [interactive comparison](https://maldonado-research.github.io/HDblast/crossing/) violates the force criterion. This distinction accounts for the difference between percent-level heating and parts per million.

## 1. The vacuum force limits a fourth moment of the couplings

For tolerance $\epsilon$, upper endpoint $F$ and $x=\Phi^2/F^2$, the [best uniform fit](radiative.md) on $1/4\le x\le1$ gives

$$
 \sum_i h_i^4\le B_4=\frac{4\pi^2m_\phi^2\epsilon}{d F^2},\qquad
 d=\frac{\exp(s-1)-s}{2},\qquad s=\frac{\ln4}{3}.
$$

On the full interval $0\le x\le1$, extend $x\ln x$ by continuity. The chord is zero, and the largest gap is $1/e$ at $x=1/e$. The best line is the chord shifted down by half the gap, so $d=1/(2e)$. At zero the relative error means its continuous limit. The full-interval fit is a mathematical diagnostic. Static vacuum formulas cannot describe particle creation near a mass zero.

For either fit, Cauchy–Schwarz implies $g=\sum h_i^2/(8\pi)\le\sqrt{N B_4}/(8\pi)$ for at most $N$ species. The next step bounds how much work a large transient mass could extract even with a small initial occupation energy.

## 2. Credit every particle with its largest possible comoving energy

Normalize $a=1$ at the first zero. Let $r$ be the nonhidden density and $p$ its pressure in [kinetic units](kinetic.md). The field leaves the zero with positive speed after the energy debit. Before the first turn, $a|\Phi|$ increases. For a particle born with comoving momentum $k_{*i}\kappa$ its comoving energy at any decay before that turn obeys

$$
 a E_i \le \sqrt{k_{*i}^2\kappa^2+a_t^2 h_i^2\Phi_t^2},\qquad
 k_{*i}^2=h_i\sqrt6 M m_\phi U_*.
$$

The same expression equals the comoving energy of a survivor at the turn. Radiation from earlier decay conserves the energy credited at decay in comoving units. Thus the estimate bounds the two contributions together, without choosing a lifetime.

Energy conservation and $p\le r$ give $(a^6 r)'=3ya^6(r-p)\ge0$. Consequently $a_t^6 r_t\ge U_*^2$ and $S_t^2\le r_t$. The [rotation bound](bound.md) gives $a_t\le Q=Q(y_*)$. Put $K_i=k_{*i}/m_\phi$ and $\eta_t=(\rho_{\psi,t}+\rho_{v,t})/r_t$. Multiplying the comoving energy bound by the Gaussian population with four states per Dirac field gives

$$
 \eta_t\le\sum_i\frac{h_i^2}{\pi^3}
 \mathbb E_\kappa\sqrt{
 \left(\frac{U_*^2\kappa}{a_t^4 r_t}\right)^2+
 \left(\frac{K_i U_* S_t}{a_t^3 r_t}\right)^2}
 \le\sum_i\frac{h_i^2}{\pi^3}\mathbb E_\kappa\sqrt{Q^4\kappa^2+K_i^2}.
$$

Here $dP=4\pi\kappa^2 e^{-\pi\kappa^2}d\kappa$ integrates to one. The mass term needs no expansion factor because $U_* S_t/(a_t^3r_t)\le1$. Including the momentum term is essential for particles decaying immediately.

## 3. Allow unequal couplings

Set $C=\sqrt6 M U_*/m_\phi$ and $H_j=\sum_i h_i^j$. Apply Jensen's inequality to the square root over momentum and species with weights $h_i^2/H_2$. Since $\mathbb E\kappa^2=3/(2\pi)$ and $K_i^2=C h_i$,

$$
 \pi^6\eta_t^2\le\frac{3Q^4}{2\pi}H_2^2+C H_2 H_3.
$$

Zero couplings contribute nothing. Hölder gives $H_2\le\sqrt{NB_4}$ and $H_3\le N^{1/4} B_4^{3/4}$. It follows that

$$
 \boxed{\eta_t\le\frac{\sqrt{N B_4}}{\pi^3}
  \sqrt{\frac{3Q^4}{2\pi}+C(B_4/N)^{1/4}}.}
$$

Both terms in the squared bound increase with $N$. Equal couplings saturate the moment inequalities, while earlier steps can still overestimate the energy. For $N=160$ and $\epsilon=0.01$ the largest upper bounds among the 40 histories, rounded upward, are

| Fit interval in units of exit field | Upper bound on $g$ | Combined share in parts per million |
|---|---:|---:|
| 0.02 to 0.04 | $2.297\times10^{-5}$ | 704.87 |
| 0.50 to 1 | $9.188\times10^{-7}$ | 12.63 |
| 0 to 1 | $5.289\times10^{-7}$ | 6.34 |

Each interval gets its own fit. The short interval is included for comparison with [the original force diagnostic](radiative.md). Weakening the couplings there can make the slow-variation estimate of order unity. The upper-half test stays away from the zero and the mass scale problem of the large-coupling example. It also avoids extrapolating the vacuum formula back into the accelerating era.

## 4. A numerical check close to the full-interval ceiling

Choose 160 equal couplings and $g=5.1\times10^{-7}$, below the smallest full-interval ceiling $5.1527\times10^{-7}$ across the 40 histories. Repeating all eight decay choices gives [320 turns](weak.csv) with a maximum combined share of 4.627 parts per million rounded up. The maximum already visible is 2.373 parts per million rounded up. The hypothetical complete-conversion excess still ranges from 0.4976 to 0.5463.

At this coupling $14.60<K<14.74$. We repeated the [expanding Dirac mode check](mode.md) at the two extremes of incoming speed with twice-rotated endpoints at $T=12,16$. Relative to the Gaussian, $4\pi\int_0^4\kappa^2 n\,d\kappa$ differed from one by less than 0.00072 and $2\pi^2\int_0^4\kappa^3 n\,d\kappa$ by less than 0.00115. These samples check the two moments that control the mass and momentum budgets. The analytic ceiling assumes the exact Gaussian for every coupling. These probes do not prove that assumption, especially for arbitrarily small couplings.

In [cap.csv](cap.csv), **start** and **end** specify the interval, **share_cap** is the boxed bound and **equal_integral** evaluates the preceding momentum integral with equal couplings saturating the fourth moment. **momentum_cap** and **mass_cap** give a looser estimate when added. The replay checks both by Simpson integration and checks the force normalization against [radiative.csv](radiative.csv). [weak.csv](weak.csv) uses the kinetic table columns with $g$ as specified here. A symmetry canceling the logarithm, varying couplings, new operators, additional energy sources or repeated crossings require separate tests.
