# Can a free massive scalar supply the vacuum-like part of either receiving state?

A single canonical scalar with a fixed positive quadratic potential cannot reproduce the loading and subsequent bounce of either registered fluid example under the conditions below. Loading the archived amount of potential energy from zero during the measured time interval requires a large frequency. For either postpulse state, the freely evolving scalar at every such frequency rules out a first turnaround while the model stays regular. The test permits any postpulse scalar phase at the registered scalar density. [Numerical values](results.json) · [Compact pulse](../moving/) · [Calibrated source](../calibrated/)

| Quantity in receiver proper-time units | Compact, 80% assigned to vacuum | Calibrated center, 98% assigned to vacuum |
| --- | ---: | ---: |
| Duration available for loading | 0.000222505 | 0.00843270 |
| Minimum angular frequency to store the target potential energy | 4019.78 | 117.394 |
| Sufficient angular frequency above which a free scalar cannot produce a turnaround at that endpoint | 11.9613 | 3.04184 |
| Upper bound on time to the scalar's first zero pressure starting from rest | 0.000195384 | 0.00669030 |
| Lower bound on time to any hypothetical turnaround after loading | 0.392116 | 0.979774 |

The percentages in the column headings refer to the assigned share of incident power. The radiation component is also compressed during loading. All inequalities use the underlying values in the numerical record.

## Loading from an empty field

Use the normalized receiving density and time of this study. Let $u=\dot\phi$, let the scalar density be $S=(u^2+\omega^2\phi^2)/2$, and let $r$ denote nonnegative radiation density. Then $e=S+r$. Assume the field starts with $\phi=u=0$, the potential stays fixed, the receiver contracts during loading, and the total incoming power density is nonnegative. Allow arbitrary transfer between components during loading, provided their kinetic and potential energies are counted in $e$ and no extra interaction stress violates the total null energy condition. Conservation gives $\dot e=-3H(e+p)+F\ge0$. At the end of loading, time $T$, the potential satisfies

$$
|\phi(T)|\le\int |u|\,d\tau\le\Delta\tau\sqrt{2e_T},\qquad
\frac{V(T)}{e_T}\le(\omega\Delta\tau)^2 .
$$

To reproduce the fluid endpoint, the target potential is the archived vacuum-like density and the radiation, total density and absorption interval are the archived values. This is a necessary test. A pump capable of achieving equality has not been constructed.

## Excluding a first turnaround after switch-off

After loading take a freely evolving canonical scalar, separately conserved radiation, zero flux and fixed nonnegative gap mass $\mu>0$. Retain the closed, positive-tension junction. The scalar obeys $\dot u=-3Hu-\omega^2\phi$ and the radiation obeys $\dot r=-4Hr$. The geometry gives

$$
H^2=e(2+e)+\mu/a^4-a^{-2},\qquad
\dot H=D(a)-(1+e)(3u^2+4r),\qquad D(a)=a^{-2}-2\mu/a^4\le\frac1{8\mu}.
$$

Suppose that the initially negative $H_T$ reaches zero for the first time. At that point $\dot H\ge0$ requires $a_b^2\ge2\mu$, while the constraint bounds $e_b\le e_* = \sqrt{1+1/(4\mu)}-1$. Until that event $a\ge a_b$ and $e\le e_b$, since both $S$ and $r$ are nondecreasing in contraction. The constraint then gives $|H|\le h_*=1/(2\sqrt\mu)$. Integrating $\dot H\le1/(8\mu)$ gives the minimum delay $8\mu|H_T|$.

For $K=\phi u$, the exact identity $u^2=S+(\dot K+3HK)/2$ follows directly from the scalar equation. Also $|K|\le S/\omega\le e_*/\omega$. Drop the factor $1+e\ge1$ in the negative kinetic and radiation terms to get an upper bound on $\dot H$. With $S\ge S_T$, $r\ge r_T$, integrate to obtain

$$
H_b\le H_T+\frac{3e_*}{\omega}
+\left[-L+\frac{9h_* e_*}{2\omega}\right](\tau_b-T),\qquad
L=3S_T+4r_T-\frac1{8\mu}.
$$

The boundary term covers both ends of $K$ at arbitrary phases. Each endpoint has $L>0$. Whenever $\omega>\max(3e_*/|H_T|,9h_*e_*/(2L))$, both the constant term and the slope are negative, contradicting $H_b=0$. For both registered endpoints this sufficient threshold lies below the independent minimum frequency needed for loading. The calculation covers the regular continuation with the stipulated matter and constant mass. It makes no assertion about dynamics after a material collision or a new source interaction.

## Independent checks and scope

For a scalar released from rest at nonzero displacement, write $\omega\phi=\sqrt{2S}\cos\theta$ and $u=-\sqrt{2S}\sin\theta$. Over the first eighth-cycle from $\theta=0$ to $\pi/4$, contraction gives $\dot\theta=\omega-3H\sin(2\theta)/2\ge\omega$. The scalar pressure first reaches zero within $\pi/(4\omega)$, well before the turnaround delay in the table. Pressure can change sign repeatedly. The integrated inequality above controls the entire history.

At the minimum loading frequency, the executable separately integrates the Klein–Gordon and Friedmann evolution through four periods from potential-only, mixed, and kinetic-only starts at fixed total density. It checks the pressure-zero time in the potential-only case, the junction constraint and the integrated virial identity. These finite checks exercise the equations. The exclusion for all later times and all allowed frequencies follows analytically. Run `python -I -B check.py --output /tmp/scalar-result.json` in the study tree. [Code](check.py)

A field already displaced before first light, a changing or nonquadratic potential, extra fields, delayed transfer or persistent driving changes these conditions. The fluid calculation specifies a vacuum-like reservoir phenomenologically. These tests constrain one proposed material realization and provide no observational significance for the blast hypothesis.
