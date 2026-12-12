# When can the first reflected signal reach the source?

The first inward ray leaves the wall at first light. Before it meets the donor, there has been no earlier return at the donor. The region ahead of that ray still obeys the original outgoing Vaidya equations. This gives a timing test that does not require either of the two crossing-stream solvers.

## A three-variable check of first contact

Use donor time $s$, donor radius $R$, velocity $v=dR/ds$, and radius $\rho$ of the limiting reflected ray. Set $E(s)$ and $P(s)$ to the donor energy and power without feedback. Denote $\beta_i=\sqrt{1+R^2+v^2}$, $\mu=4E(\beta_i-E/R^2)$ and $B_+=\beta_i+v-2E/R^2$. The [verification program](verify.py) integrates

$$
\frac{dR}{ds}=v,\qquad
\frac{dv}{ds}=-R-\frac{2E\beta_i}{R^3}-\frac{\beta_i P}{E},\qquad
\frac{d\rho}{ds}=-\frac{1+\rho^2-\mu/\rho^2}{2B_+}.
$$

The last equation follows from the inward null direction in the retarded coordinate $U$ and $ds/dU=B_+$. Use the same launch and set $\rho(0)$ to the wall radius at first light. Stop at the first $\rho=R$. This gives the first possible donor contact under the specified geometry. The drive starts from zero, so the limiting ray itself carries zero power.

| Launch | First donor contact $s$ | Earliest possible response back at wall | Share of incident energy received by then |
| --- | ---: | ---: | ---: |
| Center | 0.001229824 | 0.000771703 | 80.36% |
| Offset | 0.001235267 | 0.000776630 | 78.39% |

The donor clock starts at launch. The wall clock starts at first light. The last two columns use the [coupled null-coordinate solution](rays/results.json) with immediate propagation at light speed and no waiting time in the donor. First donor contact is determined by the outgoing region in front of the returning ray. The wall clock and energy in the last two columns can already change with the two-stream geometry. The percentages do not bound how much energy a source could send later if its emission law changed.

## Clock changes from crossing streams

The [endpoint inequalities](literature.md) give a separate check of the travel factors along a ray. For the outward factor $A$ they depend only on the difference of local masses and the two radii. Compare these bounds with the measured clock ratio $A=g\,a(1+e+H)/B_+$ on the final outgoing cut, where $g=ds/d\tau$ pairs emission and reception. Values of $1-A$ are in parts per million. The second pair of rows shows the inward factor $C$ from the independent ray calculation, expressed as the percentage increase above one. The table bounds are rounded outward.

| Direction and launch | Quantity | Lower bound | Calculation | Upper bound |
| --- | --- | ---: | ---: | ---: |
| Final outward ray, center | $10^6(1-A)$ | 0.49450 | 0.49564 | 0.49639 |
| Final outward ray, offset | $10^6(1-A)$ | 0.49235 | 0.49350 | 0.49424 |
| First inward ray, center | $100(C-1)$ | 2.0901 | 2.0922 | 2.0935 |
| First inward ray, offset | $100(C-1)$ | 2.0385 | 2.0404 | 2.0418 |

The increases on the first inward ray describe how a clock ratio changes, even at a front where incident power vanishes. The final outward ray crosses a much weaker remaining return stream. Earlier outward factors show larger corrections. The peak values of $-\log A$ are about 0.00003974 and 0.00006058 on the refined donor grids. These are propagation factors. A full comparison of clock rates between simulations also needs the changes in surface speed, radius and energy.

## Reconstructing the donor from wall samples

For each saved outgoing cut the verifier reconstructs $\mu_w=a^4[H^2+a^{-2}-e(2+e)]$ and uses the saved difference $\Delta=\mu_w-\mu_s$. Given the inferred $B_+=g\,a(1+e+H)/A$, one can recover the other null factor and the donor proper energy,

$$
B_-=\frac{1+R^2-\mu_s/R^2}{B_+},\qquad
\beta_g=\frac{B_++B_-}{2},\qquad
E=\frac{\mu_s}{2(\sqrt{\beta_g^2+\mu_s/R^2}+\beta_g)} .
$$

This value must agree with the remaining unperturbed source energy plus the integrated return absorbed by that donor. The sampled tests also check the drive sign, return power, ordering of the surfaces, chronology, and optical bounds. The cumulative received and returned energies use the full integration grid. The saved profiles can undersample narrow peaks.

These checks are conditional on the geometry and the supplied source data. Bounds based on numerical endpoint values test consistency and do not certify the full trajectory with interval arithmetic.
