# Energy and interference from the continuum scattering field

[Overview](README.md) · [Packet solver](packet.py) · [Earlier fixed-energy solver](../HDBLAST_OUTGOING_20261215/method.md) · [Independent energy current](cross.md)

## Calculation

Use the [two-donor Hamiltonian](selection.md) and the [outgoing normalization](late.md). Energies are in units of the conversion coupling. All incident probabilities include the incident speed, which varies with energy. Fix $M=20$ and vary $E$, keeping the source mass fixed.

Inside the slab expand in $n$ orthonormal shifted Legendre polynomials. Separate the two parities and rotate to the eigenbases of the derivative form and of the interior occupation matrix $-\delta N-C+\ell S$. The resulting diagonal entries $d_i$ are the sums of both eigenvalues. If $B$ maps these coefficients to the right face in the original occupation basis, the left trace is $(-1)^pB$ for parity $p=0,1$. Put $U=\sqrt2 B^T$. The restricted spatial Green matrix is

$$
R(z)=\left[\operatorname{diag}(d_i-z)+
U\operatorname{diag}\big(-i\sqrt{(z+\delta n_a)/M}\big)U^T\right]^{-1}.
$$

At the real incident energy invert this matrix directly. Subtraction of two large terms near a Neumann level of the isolated interval degraded the precision of an initial implementation. For complex contour nodes use the rank-five Woodbury identity with the **transpose** of the complex factors. The parity blocks recombine with the appropriate endpoint signs **before** taking the absolute squares of the two spatial exits.

Find each spatial pole between $-5.15$ and $-1.10$ by bracketing ordered eigenvalues of the real inverse Green matrix, which decreases strictly with real $z$ below the exterior thresholds. The endpoints are outside the required range of pole energies. For a normalized mode let $b_{ai}$ denote its right trace and $\kappa_{ai}=\sqrt{M(-\delta n_a-\beta_i)}$. Add to the interior overlap the two exterior tails

$$
X_{aij}=\frac{2 b_{ai}b_{aj}}{\kappa_{ai}+\kappa_{aj}}
$$

for equal parities and zero otherwise. Use $\sum_a X_{aii}$ when normalizing. For the exterior kinetic and occupation forms multiply $X_{aij}$ by $\kappa_{ai}\kappa_{aj}/M$ and $n_a$ respectively, then sum. The interaction acts only in the slab. Check orthonormality and the off-diagonal identity $T-N/8+V=\operatorname{diag}(\beta)$ in the full spatial basis. The [second spatial solver](states.md) uses analytic functions on the line and a separate counting argument.

## Removing the threshold singularities from quadrature

For $z=E-\beta$ let $m_1(z)$ be the endpoint transform of the uniform tail, with $m_1=(65/8-z-m_1)^{-1}$. Choose the solution vanishing at infinity with positive imaginary part for $\operatorname{Im}z>0$. The exact continuum transform at chain site zero is

$$
m_c(z)=\frac{1}{1/8-z-m_1(z)}+\frac{63}{64z}.
$$

The last term removes the ground-state pole. For the real values used here $a=65/8-z>0$ and $m_1=(a-\sqrt{a^2-4})/2$ with the square root taken from **below** the cut. In the open band $\operatorname{Im} m_c(z)=\sin k/(8z)$, where $z=65/8+2\cos k$. At the lower edge the density vanishes continuously.

Use the [earlier contour](../HDBLAST_OUTGOING_20261215/method.md) with $k=u+i\alpha\sin u$, deformed nodes $\lambda_l$ and complex weights $\mu_l$ including the Jacobian and endpoint measure. To resolve each pole near an opening, calculate the continuum matrix as

$$
G_c(E)\simeq\sum_l \mu_l R(E-\lambda_l)
+\sum_j y_j y_j^T\left[
m_c(E-\beta_j)-\sum_l\frac{\mu_l}{\lambda_l+\beta_j-E}
\right].
$$

Here the columns $y_j$ are the **slab restrictions** of the normalized real modes. This replaces the quadrature for each low pole by its exact chain integral in the finite spatial representation. The regular remainder includes closed channels. The next excluded spatial pole is above $-1.10$, leaving the remainder away from its thresholds on the two energy intervals.

Solve the endpoint equation in each parity as in the fixed-energy calculation. With incident wave number $k_{\rm in}=\sqrt{ME}$ and induced endpoint current $j$, define $A_i(E)=\sqrt{M/k_{\rm in}}\,y_i^T j$. The modal probability is $|A_i(E)|^2\operatorname{Im}m_c(E-\beta_i)$. Compare the sum with both the spatial deficit and $(M/k_{\rm in})\operatorname{Im}(j^\dagger G_c j)$, then check total energy. These three estimates share the same field.

## Packet and time conventions

Take constant incident probability per unit energy and zero incident phase at the left edge. Split the energy integral at every opening and integrate each panel $[a,b]$ by the substitution $E=a+(b-a)(1-\cos u)/2$ with Gauss–Legendre nodes on $(0,\pi)$. For a pair with $\Delta=\beta_j-\beta_i>0$, integrate only where $E,E+\Delta$ are in the incident interval and $E-\beta_i$ in the band. Include shifted split points for the second amplitude. Evaluate both fields directly. At equal chain energy the pair uses $\overline{A_i(E)} A_j(E+\Delta)\operatorname{Im}m_c(E-\beta_i)$.

* [ledger.csv](ledger.csv) gives reflection R, transmission F, guided probability P, then kinetic and occupation contributions on the free and localized branches, the localized interaction V and the chain gain h. These quantities are weighted **per incident packet**. The stationary rows are energy-resolved diagonal contributions at $E=5$. They are comparison data for [bond currents](cross.md). The narrow rows are limits and the broad rows are long-time means.
* [beats.csv](beats.csv) gives the broad packet's terms in the [late-time expression](late.md). For example add $T_{\rm re}\cos(\Delta t)+T_{\rm im}\sin(\Delta t)$ for each row of the chosen setting to the localized kinetic mean. The amplitude includes the factor two. Time is in inverse coupling units with $\hbar=1$. The graph shows the asymptotic function extended in phase, without computing the transient or its decay time.

## What the checks measure

The [replay](verify.py) uses $(n,\text{contour order},\alpha,\text{panel order})$ equal to $(80,42,0.81,12)$, $(88,46,0.53,16)$ and $(98,52,0.68,24)$. The last gives the CSVs. The 66 spatial energies, parities and diagonal moments agree with the second method to within $10^{-10}$. In the reported runs the largest absolute shift from the last grid among the twelve rows was below $2\times10^{-10}$, and below $3\times10^{-15}$ among real and imaginary pair coefficients. The energy and current residuals were below $10^{-9}$, below $10^{-11}$ on the last grid. The numerical integration and truncation errors have **no certified upper bound**. The grids vary several choices together. CSV digits are supplied for regression checks.

An independent solver uses continuous position, the complex spin amplitudes and a distant absorber. Its five quantities at $E=5$ agree within $10^{-8}$ on the 240-site grid. This checks stationary energy currents. It gives no separate validation of the broad packet phases. The growing chain lengths needed close to an opening are one reason to use the pole subtraction above.
