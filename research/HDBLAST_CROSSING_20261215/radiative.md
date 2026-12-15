# Can the fermions leave the restoring force quadratic?

[Study guide](README.md) · [Calculation](radiative.py) · [45 comparisons](radiative.csv) · [Earlier decay test](../HDBLAST_BRANCHING_20261215/yukawa.md)

The kinetic model assumes a quadratic potential even though a constant Yukawa interaction can change its shape. Here we allow the mass and quartic coefficients to be fitted freely. We ask how closely they can cancel the vacuum force due to the fermions over a finite field range. This is a static diagnostic with no produced-particle energy or occupation numbers.

## A residual that survives two adjustable coefficients

Take the canonical displacement $\Phi$ from the minimum and the target force $-m^2\Phi$ where $m=m_\phi$. For $N$ Dirac fields with zero bare masses and constant Yukawa couplings $h_i$, fix the vacuum width ratio $g=\sum_i h_i^2/(8\pi)=0.01$. For a constant background in flat spacetime the renormalized one-loop fermion potential at fixed scale $\mu$ is

$$
 V_1=-\sum_i\frac{h_i^4\Phi^4}{16\pi^2}\left[\ln\frac{h_i^2\Phi^2}{\mu^2}-\frac32\right].
$$

For the sign and degrees of freedom see [Martin, Eqs. (1.1), (3.12)–(3.13)](https://arxiv.org/pdf/hep-ph/0111209) and [Ellis et al., Eqs. (23)–(26)](https://arxiv.org/pdf/2510.15137). We omit curvature corrections.

Allow arbitrary even renormalizable potential counterterms. The constant drops out of the force. Set $x=(\Phi/F)^2$ for amplitude $F>0$. The ratio of the force correction to the target force takes the form

$$
 R(x)=a+bx-Dx\ln x,\qquad D=\frac{F^2\sum_i h_i^4}{4\pi^2m^2}
 \ge \frac{16g^2F^2}{Nm^2}.
$$

The inequality follows from Cauchy–Schwarz with equality for equal couplings. Constants multiplying $\Phi^4$ in the potential, including the choice of fixed scale, contribute to $b$. A consistent change to a field-dependent scale would require running couplings and matching.

For $1/4\le x\le1$, corresponding to $F/2\le|\Phi|\le F$, define $s=\ln(4)/3$, $c=\exp(s-1)$ and $A=(c-s)/2=0.06093705\ldots$. Then

$$
 \boxed{\min_{a,b}\max_x |R(x)|=AD.}
$$

The chord of $x\ln x$ is $s(x-1)$. Its largest gap above the convex function occurs at $c$ and equals $2A$. Any fitted line with error bounded by $e$ differs from the chord by at most $e$ at both endpoints and therefore at $c$. Thus $e\ge A$. Shifting the chord down by $A$ attains equality with errors $-A,+A,-A$ at $1/4,c,1$. Multiplication by $D$ gives the result. Each row below is granted its own fit, more freedom than a single fixed potential has.

## Scales in the earlier histories

Use $m$ and the single-species mass ratio $r_1$ from the [archived table](../HDBLAST_BRANCHING_20261215/yukawa.csv). The exit field magnitude is $\Phi_e=r_1m/(2\sqrt{8\pi g})$. For up to 30 species the most favorable choice is 30 equal couplings. The 40 histories at prior drag 0.30 have $m\simeq1.243\times10^{12}$ GeV and $\Phi_e$ between $1.733\times10^{18}$ and $1.779\times10^{18}$ GeV.

| Interval for $|\Phi|/\Phi_e$ | Smallest maximum absolute force error divided by the target force magnitude | CSV suffix |
|---|---:|---|
| 1 to 2 | $2.53\times10^7$ to $2.66\times10^7$ | pre |
| 0.005 to 0.01 | 631.85 to 665.47 | 01 |
| 0.02 to 0.04 | 10109.6 to 10647.5 | 04 |

The first row extrapolates the same coupling into the preceding accelerated phase. Even at $\Phi_e$ the equal-coupling masses exceed twice the trial bulk scale $M_5=(M^2m/0.02)^{1/3}$ with $M=2.435\times10^{18}$ GeV in these 40 cases. This row is formal. The other intervals lie on the assumed descent toward the first zero. At $0.04\Phi_e$ the equal-coupling mass is below $0.091M_5$ in all 45 rows. This comparison cannot establish the cutoff of an effective theory.

As a separate slow-variation check on the original trajectory, $E=Z^2+U^2$ decreases and $Z_e^2\ge2U_e^2$. Thus $|\dot\Phi|\le\sqrt{3/2}\,m\Phi_e$. For equal couplings $h$ on the 0.02 to 0.04 interval,

$$
 \frac{|\dot m_\psi|}{m_\psi^2}\le\frac{\sqrt{3/2}\,m}{h\Phi_e(0.02)^2}<0.024
$$

in the 40 strongest cases. This check deteriorates near zero. It gives no error bound on a full time-dependent quantum calculation.

On the 0.005 to 0.01 interval, keeping the force within 1% by canceling a term of precisely the same logarithmic shape would require a residual coefficient at most about $1.59\times10^{-5}$ of the original fermion coefficient. Without extra cancellations, at fixed field interval and 30 equal couplings, the width ratio would have to fall below $4.0\times10^{-5}$. This would change the production calculation as well.

This comparison cannot assign a model-independent degree of fine-tuning. A symmetry relating bosons and fermions can cancel loop contributions. A changing interaction, new thresholds, higher operators or a different potential would change the test. The kinetic examples assume the stated restoring force is maintained by some additional physics. A full theory must check derivative terms, thermal effects and the reaction of produced particles together.

The [mass check](scales.md) extends the same comparison to 160 equal couplings.

Run `python3 -I -B radiative.py` to compare 45 rows or append `--write` to regenerate them.
