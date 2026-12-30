# Testing the two moving probes in the evolving gap

[Study](README.md) · [Derivation](witness.md) · [Integration](track.py) · [Estimator](test_tracks.py) · [Pressure](pressure.csv)

## Independent coordinate systems

The [reconstructed gap](primal.md) comes from the last self-gravitating wave pass of each preparation, with 320 or 640 radial cells. Here $v$ denotes the retarded null coordinate normalized to wall proper time at reception. Use $z=R(v)-r$, and write the metric as $-B\,dv^2+2D\,dv\,dz+r^2d\Omega_3^2$. In the free and held calculation $D$ is named $A$. Reserve $A,C$ here for the two curvature components. The full wave changes with time. All probes are passive.

Take normal speed $u=1/2$ and squared transverse speed $Q=0$ or $1/2$ in the launch frame. Set $\gamma=(1-u^2-Q)^{-1/2}$, angular momentum $\ell=R_0\gamma\sqrt Q$ and $p=dv/d\tau_{\rm probe}$ initially $(1+u)\gamma$. Put $\Gamma=(D_v+B_z/2)/D$. The trajectory in the original numerical chart satisfies

$$
 \frac{dz}{dv}=\frac{B-(1+\ell^2/r^2)/p^2}{2D},\qquad
 \frac{d\theta}{dv}=\frac{\ell}{r^2p},\qquad
 \frac{dp}{dv}=-p\left[\Gamma+\frac{r}{D}\left(\frac{d\theta}{dv}\right)^2\right].
$$

For a selected reception time $v$ after launch, integrate backward from the body to the wall along the incident null ray, $dv/dz=2D/B$. Its wall endpoint is the flash emission time $w$. The prompt return travels at fixed $v$. Each body thus gives its own $T=(v+w)/2$ and $h=(v-w)/2$. Selecting by reception time assumes dense sampling of flashes. This is a synthetic experiment, with no model of scattering strength or of a detector.

Only the **reference** trajectory uses the radar chart in [the derivation](witness.md). Evaluate it at that body's measured $T$. The solver uses the proper time histories of $R,\rho,p_{\rm wall}$ and their spline derivatives. We use DOP853 with relative tolerance $5\times10^{-14}$ and absolute tolerance $2\times10^{-16}$. The control with at least 48 integration subdivisions per trajectory doubles the normal minimum for the centered case.

## How we extract a cubic coefficient

Directly dividing by $T^3$ gives a poor approximation. In fact, applying the limiting formula to only the shortest pair of times in the main schedule gives a negative value for **all 18 positive wave cases**. We instead interpolate $-12(h-h_0)/T^2$ at six midpoint times and take the derivative of that polynomial at zero. This removes a constant term due to numerical mismatch of the initial accelerations. It also attempts to remove higher powers, which can amplify noise. Combine the two derivatives as in the [two-speed formula](witness.md). Each main trajectory has six reception times $v=0.018,0.036,\ldots,0.108$ in AdS units. No fit uses the trace target.

The last input, $P$, uses the normal pressure column of the simulated bulk in the [main table](inference.csv). The [independent substitution](check_wall.py) computes it from $R,k,\dot k,\rho,p_{\rm wall}$, differentiating the interpolated expansion rate. The largest absolute change to the inferred trace is below $2.13\times10^{-6}$ for Pilot and $2.70\times10^{-7}$ for Mesh. The calculations share the evolved solution. They do not test a noisy differentiation of an observed expansion history.

## Controls with the same light paths

Use the explicit conformal change $\omega(v,z)=d[D(v,0)z]^2/2$ from [the ambiguity argument](witness.md). It satisfies $\omega_{hh}=d$ at the wall because $z_h=1/D(v,0)$ there. It leaves the reference trajectory unchanged. Reintegrate the actual massive geodesic with angular radius $e^\omega r$ and connection corrections $2\omega_v+B\omega_z/D$ to $\Gamma$ and $-r^2\omega_z/D$ to $\Gamma^v_{\theta\theta}$. The null equation is unchanged.

| Case | $d$ at the selected launch | New trace | Meaning |
|---|---:|---:|---|
| Wave | 0 | $L$ | Scalar solution |
| Zero | $-L/2$ | 0 | Local null particle match |
| Negative | $-L$ | $-L$ | Sign control with tangential tension |
| Massive | $-3L/5$ | $-L/5$ | Local subluminal particle match |

The last control was added after the first three. To see why it matters, for the changed density $E'=E-d/2$ the sum of the tangential pressures is $E'-P+L+2d$. The strong negative control has $E-P-L/2<0$ at the launches, impossible for ordinary particle velocities. For the massive control this sum is $E-P+L/10>0$. Use the two energy weights in the [null construction](witness.md), replacing the density by $E'$. The squared transverse speed is $(E'-P+L+2d)/E'$ with uniform orientation. The total squared speed $1+(L+2d)/E'$ lies strictly between zero and one. The [local check](check_wall.py) verifies these conditions. The conformal examples compare metrics with the indicated stress at the launch event. No independent Einstein–Vlasov evolution is assumed.

## What survived changing the data?

The method was developed on centered runs at radii 4, 4.375 and 4.75. For the direct drive off and offset cases we kept the estimator fixed and tested 4.125, 4.5 and 4.625. The transfer goals were absolute errors below 0.0003 overall and below 0.00015 for zero controls. This was an internal numerical test. Three controls, three radii, two additional preparations and two grids give 36 rows.

* Twelve rows miss the 0.0003 goal, including four of the twelve zero controls missing their tighter goal. Every failure is at 4.125. Off and offset both underestimate the wave there by about one third on Mesh. At that radius a true zero looks positive on Pilot and negative on Mesh.
* In the [massive comparison](massive.csv), **one of 18** negative inputs gives a positive estimate. At radius 4.125 on Pilot with drive off the trace goes from −0.00072736 to an estimate of +0.00024856. A sign verdict without a bias budget is unsafe.
* At a fixed launch, the fitted errors for the first three geometries differ from each other by less than $2.4\times10^{-6}$ even when a shared bias is large. Comparing two synthetic geometries cancels much of that bias. A single measured universe does not provide such a control.
* The angular observable estimates $A+C$ independently of the radial fits. Its mismatch with their sum reaches 0.00195 in magnitude to outward rounding, also near the failed radius. Repeating that radius with 60 integration subdivisions changes trace estimates by less than 0.000004. Differentiating the gap metric directly gives a maximum discrepancy in $A$ below 0.000185 on Pilot and 0.000033 on Mesh across the [36 pressure samples](pressure.csv).
* A diagnostic peak of the absolute third numerical derivative of wall pressure over $4\le R\le4.75$ falls near $R=4.19$ in all six histories, about 0.033–0.035 after launch at 4.125. This localized variation can spoil polynomial extrapolation. The derivative is itself resolution sensitive. The coincidence does not identify a physical cause.

## The cost of shorter windows

At radius 4.125, the table gives the largest absolute trace error for the wave, zero and strong negative controls across all three drive settings, including a later centered comparison. The last column bounds the contribution of timestamp errors alone for each $|\delta t_\pm|\le10^{-13}$, rounded up. All times use the same dimensionless scale.

| Six reception times | Pilot | Mesh | Timing contribution |
|---|---:|---:|---:|
| 0.018 through 0.108 in equal steps | 0.000976 | 0.001236 | 0.000114 |
| 0.009 through 0.054 in equal steps | 0.001776 | 0.000370 | 0.000886 |
| 0.006 through 0.036 in equal steps | 0.000253 | 0.0000725 | 0.002967 |
| 0.048 halved five times | 0.0000888 | 0.0000154 | 0.03657 |

The follow-up schedules were chosen after seeing the failure. Their smallest separations can fall inside one radial cell. Such rays probe an interpolation. Shortening the window does not guarantee a more reliable decision.

For the error bound let $w_i$ be the derivative at zero of the Lagrange basis for the six measured $T_i$. Then $w_i=-\prod_{j\ne i}[T_j/(T_j-T_i)]\sum_{j\ne i}1/T_j$. For endpoint errors bounded by $\epsilon$, $|\delta h|+|\delta T|\le\epsilon$. Since $|h'_0|\le1$, the residual $h-h_0(T)$ changes by at most $\epsilon$ for a fixed reference. Bound each factor of $w_i/T_i^2$ by replacing a time by $T_i\pm\epsilon$ and an absolute time difference by $|T_j-T_i|\pm2\epsilon$, with ordered, separated positive nodes. The [check](test_tracks.py) sums the resulting absolute errors including the perturbed weights. It evaluates this conservative analytic estimate in floating point. It excludes reference uncertainty, launch tolerances, scattering delays, background inference and discretization. No observational sensitivity is claimed.
