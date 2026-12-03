# Predicting the scalar reversal at the preparation switch

The two-mode emitter left the shell contracting when the earlier calculation stopped at radius 1.6. The scalar on the shell was still climbing toward the field value 0.36, where the model changes its coupling to the electromagnetic field. We used those stopping states to predict the scalar's first encounter with that switch. The calculation compares the result with a prescribed pulse whose shell had already expanded to radius 6 by the same stage. [Previous stopping states](../../HDBLAST_POLARIZATION_EMITTER_20261203/live/results.json) · [Prescribed benchmark](../../HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/prior/envelope/ENVELOPE.json)

## Forecast before comparison with the finer runs

Write $a$ for shell radius, $H=\dot a/a$ and $\pi=\dot\phi$ in shell proper time. Between the previous stopping point and $\phi=0.36$, the electromagnetic coupling $K$, scalar potential $V$, neutral-field minimum and neutral mass are all constant on this trajectory. The scalar equation reduces exactly to $d(a^3\pi)/dt=0$. As long as the radius stays at or below its value at the stop, $\pi$ stays at or above its positive value there. The time to the start of the switch is therefore at most $(0.36-\phi_0)/\pi_0$. At eightfold radial resolution the latest possible entry under this condition is shell time 2.820665. [Forecast code](predict.py) · [Scalar and coupling equations](../../HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/prior/coupled/joined_forward.cpp)

During the switch, from $\phi=0.36$ to 0.37, the inherited smooth step $s$ rises from 0 to 1. Both $K=0.04+3400s$ and $V=0.111-0.05s$ use that same $s$. If $X$ and $B$ are the local electric and magnetic amplitudes, the exact scalar equation on this interval is

$$
\dot\pi = -3H\pi + \left[0.05 - 1700(B^2-X^2)\right]\frac{ds}{d\phi}.
$$

A magnetic field strong enough to satisfy $B^2-X^2>2.94118\times10^{-5}$ makes the term in brackets negative. For a first estimate we held the fields and radius fixed and used the scalar velocity at the old stop. The rounded central choices $B=0.032$ and $X=0$ use the magnetic-field scale from the prior two-mode traces. Equating the entering kinetic energy to the work required to move up the effective step gives

$$
s_{\rm turn} = \frac{\pi_0^2/2}{1700(B^2-X^2)-0.05}.
$$

The resulting estimate was $\phi_{\rm turn}=0.3616293$. Varying $B$ from 0.025 to 0.040 and $|X|$ from 0 to 0.010 gave 0.3615194–0.3618304. These values describe sensitivity to the chosen frozen-field assumptions. The central estimate neglects the increase in scalar speed before entry and the subsequent change in the fields and geometry. We identified a turn near 0.3616 from the earlier histories before receiving the doubled-mesh outcome. We fixed the numerical central estimate and sensitivity range after that pilot outcome was known and before examining the finer runs. These are internal predictive checks of a specified model. [Forecast code](predict.py)

## Why the two sources give different scalar responses

Let $F=a^2B$. If $B^2>X^2$, the bracket in the force law is positive when the actual radius exceeds the following value, evaluated using the instantaneous $F$ and $a^2 X$.

$$
a_{\rm crit}=\left[34000\left(F^2-(a^2 X)^2\right)\right]^{1/4}.
$$

At the onset itself $ds/d\phi=0$. This comparison evaluates the coefficient multiplying that derivative as the switch begins. The two amplitudes can evolve during a crossing.

| Trajectory at preparation entry | Shell radius | $a^2B$ | Local $B$ | Coefficient $0.05-1700(B^2-X^2)$ |
| --- | ---: | ---: | ---: | ---: |
| Earlier prescribed pulse, expanding | 6.0364 | 0.08101 | 0.002223 | +0.04160 |
| Two-mode emitter, quadrupled radial mesh, contracting | 1.5687 | 0.08039 | 0.03267 | −1.75 |

In these runs the comoving fluxes differ by less than 1%. Dividing that flux by the square of a smaller radius gives the contracting shell a local magnetic field almost 15 times as strong. The critical radii in the two rows are approximately 3.86 and 3.84. This is an instantaneous sign test. The next calculation follows the net effect while the fields evolve. [Source and field comparison](results.json)

## Energy through the first turn

Let $T=\pi^2/2$ denote scalar kinetic density. Multiplying the scalar equation by $\pi$ gives a check on the complete rising part of the trajectory, from entry to the first reversal.

$$
T_{\rm turn}-T_{\rm entry} =
-\tfrac12\int B^2\,dK
+\tfrac12\int X^2\,dK
+0.05\,\Delta s
-3\int\pi^2\,d\ln a .
$$

The four terms can be evaluated from wall fields, radius and velocity sampled in the coupled evolution. At quadrupled resolution the scalar enters with kinetic density 0.0134854. Magnetic work is −0.0139071, electric work is +0.000000488, the falling potential contributes +0.00038255 and contraction contributes +0.00003859. Their sum with the initial kinetic density is within $3.1\times10^{-9}$ of zero. Halving the sampling density changes each work integral by less than $9.2\times10^{-9}$ on that run. The sharp decrease in scalar velocity at this switch has a measured energy balance.

On the eightfold mesh the scalar reached the switch at shell time 2.809067, within the conditional limit of 2.820665. Its comoving momentum varied by less than $1.7\times10^{-13}$ fractionally on that approach. The measured maximum, 0.36164944, differs from the frozen prediction by 0.00002013, or 1.22% of the distance actually traveled into the switch. The quadrupled and eightfold meshes differ by $2.2\times10^{-8}$ in the maximum. The saved results give entry times, first maxima, energy transfers and sampling checks at each resolution. Declining radius makes the time bound conditional on the measured contraction before entry. The frozen estimate addresses the first encounter. Subsequent evolution and the validity of the neutral-matter description are checked separately. [Numerical comparison](results.json) · [Continued evolution](../live/)

To print the forecast from the earlier checkpoint alone, run `python -I -B independent/predict.py` from this study's root. To compare with the newly generated live traces, use

```sh
python -I -B independent/check.py --traces /path/to/continued-traces --output independent/results.json
```
