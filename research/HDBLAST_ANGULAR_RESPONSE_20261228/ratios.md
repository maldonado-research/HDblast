# Can one reflected history distinguish the emitters?

[Summary](README.md) · [Receiver law](model.md) · [New trials](two_radii.csv) · [Reproduction](checks.md)

The echo statistic uses two experiments, one with and one without reflection. In cosmology an observer may have access to only one history. To remove a constant unknown density calibration, compare two points of the **same** reflected history,

$$
 q(r)=\frac{\rho_\eta(r)}{\rho_\eta(3)} .
$$

This still assumes known dimensionless radii and a common pressure law. It is a model diagnostic. We have no procedure for observing either shell directly.

## A cutoff tested on new launches

In the [initial scan](scan.csv), at amplitude $\eta=0.05$ the largest $q(4)$ in A was about 0.63209 and B gave about 0.63446. This includes all twelve tested degree-five initial angles between $10^{-12}$ and $10^{-5}$ rad. Fix a rule assigning values below 0.63325 to A and higher values to B. The [second experiment](two_radii.py) uses new degrees or reflection amplitudes. A and B are evaluated separately with the same parameters within each row.

| Pattern | Initial angle in rad | Amplitude | A, 320 cells | B, 320 cells | Result |
|---|---:|---:|---:|---:|---|
| 4 | $10^{-10}$ | 0.05 | 0.632086 | 0.634456 | Both correct |
| 4 | $10^{-8}$ | 0.05 | 0.616619 | 0.634456 | Both correct |
| 4 | $10^{-6}$ | 0.05 | 0.510640 | 0.634456 | Both correct |
| 5 | $10^{-12}$ | 0.01 | 0.634809 | 0.635040 | A misclassified |
| 5 | $10^{-12}$ | 0.025 | 0.633796 | 0.634824 | A misclassified |
| 5 | $10^{-12}$ | 0.075 | 0.630452 | 0.634086 | Both correct |
| 5 | $10^{-12}$ | 0.10 | 0.628876 | 0.633715 | Both correct |

At 160 cells every classification agrees with the 320-cell result. The grids are convergence checks. They do not double the number of independent trials. The cutoff was chosen after examining the first scan and before running these seven paired cases. No sampling probabilities are assigned.

## Match the endpoints and predict the midpoint

The failure suggests an inverse problem. Keep degree five and $10^{-12}$ rad, set $\eta_B=0.05$, and vary **only** $\eta_A$ between 0.01 and 0.025. At the two endpoints $q_A(4)-q_B(4)$ has opposite signs. An exact crossing in the continuum would follow from this ordering and continuity provided regular evolutions exist throughout that interval. We have only numerical evidence for those hypotheses.

[The matching code](ratio_match.py) solves the discrete scalar equation with Brent's method separately on each grid. It never uses the midpoint to fit the reflection. All histories stop at source age 0.42. Relative differences at the midpoint are $100[q_A(3.5)/q_B(3.5)-1]$.

| Radial coordinate | Cells | Fitted amplitude in A | Matched ratio at 4 | Difference at 3.5 |
|---|---:|---:|---:|---:|
| Inverse | 160 | 0.015388 | 0.634454 | −0.05287% |
| Inverse | 320 | 0.015413 | 0.634456 | −0.05307% |
| Inverse | 640 | 0.015416 | 0.634457 | −0.05309% |
| Uniform | 320 | 0.015399 | 0.634456 | −0.05293% |

At 320 inverse cells the fitted history has $q_A(3.5)=0.83961805$ versus $q_B(3.5)=0.84006385$. The fitted endpoints refer to **ratios**. Absolute densities at radius 3 are about 0.00435738 and 0.00435095. If absolute calibration is known, that difference is available too. The root finder operates on each discretized model. Its stopping tolerance is much smaller than the spread between grids.

## What accuracy would be needed?

Suppose the two predictions are exact, the radii known, and each density has an unknown multiplicative error in $[1-d,1+d]$, $0\le d<1$. Then each ratio lies between its nominal value times $(1-d)/(1+d)$ and its nominal value times the reciprocal. For $0<q_A<q_B$ the two allowed intervals are disjoint exactly when

$$
 d < \frac{1-\sqrt{q_A/q_B}}{1+\sqrt{q_A/q_B}} .
$$

At 3.5 the 320-cell inverse values give about 0.000133, or 0.0133% per density. This worst-case arithmetic illustrates how small the remaining separation is. It ignores errors in the fit itself, dynamics, interpolation, timing, actual measurement and any change of the reflection during evolution. Perfectly common multiplicative factors cancel. The inequality has no statistical interpretation.

The midpoint was fixed before solving the matching equation, after earlier histories had already been calculated. This is an internal prediction check for one pair. There is no demonstrated uniqueness. A causal wall with memory could change the result even at fixed total returned energy.
