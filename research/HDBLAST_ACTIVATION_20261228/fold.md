# How one active interval splits into two

[Trajectories](paths.csv) · [Crossings](events.csv) · [Tangencies](fold.csv) · [Offsets](scan.csv) · [Prepared probes](pairs_320_512_1.csv) · [Other coordinates](switch.md)

## Experiment

Keep the [prepared sources, wall action and subtraction](../HDBLAST_INDUCED_EXPANSION_20261228/comparison.md) fixed. The emitter proper time is $u$, the receiver proper time is $\tau$ and its radius $R$ increases. Use the induced trace $\Phi$ and define

$$
X=|\Phi|^2/(0.0055r)^2-1,\qquad
F=[X]_+^3,\qquad \omega_n^2=n^2+R^2F.
$$

Here $r$ multiplies the reference threshold. Positive $X$ means the extra mass term is present. A time-dependent frequency can create or remove pairs. The sign of $X$ alone gives no instantaneous production rate. When $X\le0$ the field is free and existing quanta can remain. The formulas refer to one real scalar with $n^2$ standing waves per level and $\xi=10^{-4}$. The [wall dynamics](../HDBLAST_SURFACE_FIELD_20261228/action.md) include tension, energy flux, normal pressure, expansion work, reflection and the backreaction of the [mean oscillators](../HDBLAST_SURFACE_FIELD_20261228/feedback.md).

| Preparation and $r$ | First interval in $R$ | Second interval in $R$ | Free conformal energy at $R=4$ |
|---|---|---|---:|
| A reference | 2.21641 to 2.78155 | 3.00574 to 3.20233 | 35.625 |
| B reference | 2.21641 to 2.78155 | 3.00538 to 3.22178 | 35.621 |
| B lower match | 2.20341 to 3.85350 | absent | 449.350 |
| B at 0.91 | 2.20439 to 3.80658 | absent | 517.268 |
| B upper match | 2.20556 to 3.07045 | 3.21877 to 3.70215 | 360.418 |

The two [match factors](../HDBLAST_INDUCED_EXPANSION_20261228/matches.csv) near 0.9025233 and 0.9188443 were selected by matching $100[k(4)/k(3.5)-1]$ of A at $r=1$, with $k=d\log R/d\tau$. Only this one scalar was matched. Each experiment stops at $u=0.400$. Later activation is possible.

## Local law

In B follow the local minimum of $X(u,r)$ near $R=3.18$. Suppose the family is twice continuously differentiable there and at $(u_*,r_*)$ we have $X=X_u=0$, $X_{uu}>0$, $X_r<0$. The last derivative is the change along the **coupled family**, including its prior history. The implicit function theorem gives a nearby stationary branch. Its depth derivative is $X_r$ since $X_u=0$. For $\delta=r-r_*>0$ the expansion

$$
 X=X_r\delta+\tfrac12 X_{uu}(u-u_*)^2+o(|\delta|+(u-u_*)^2)
$$

gives two roots displaced by $\pm\sqrt{-2X_r\delta/X_{uu}}+o(\sqrt{\delta})$. For negative $\delta$ there are no nearby roots. Between the two the interaction is off. In either increasing clock $q=R,\tau$ the gap is

$$
 \Delta q=2q_u\sqrt{-2 X_r/X_{uu}}\sqrt{\delta}+o(\sqrt{\delta}).
$$

If the other crossings remain simple, the total active length acquires this loss with an infinite one-sided slope. The field equation has no jump at the roots. The mass and force contain powers $[X]_+^3$ and $[X]_+^2$. The latter is continuously differentiable. The square-root change in the set of active times does not imply a jump or diverging derivative in the energy. The assumed smooth local minimum and signs are numerical findings for this family. The Taylor argument is general.

## Resolution and physical perturbations

Use cubic Hermite interpolation in $u$ for $X,R,\tau$, including derivatives from the coupled equations. Split each possible crossing step at all its interior extrema before searching. Locate the minimum in $3.09<R<3.24$ and solve for zero depth on $0.910\le r\le0.915$. The reference gives $R_*=3.177185$, $X_{uu}\simeq9577$, $X_r\simeq-172.22$, $\Delta R\simeq2.0469\sqrt{\delta}$ and $\Delta\tau\simeq1.3225\sqrt{\delta}$. At $\delta=10^{-6}$ the measured gap is 0.00204684. At $10^{-10}$ both interpolated roots fall inside one step and the sign-only test counts two crossings instead of four. This last check is about interpolation at a fixed grid. It cannot resolve the physical threshold to ten decimals.

| Radial cells | Last level | Time step divisor | $r_*$ |
|---:|---:|---:|---:|
| 160 | 512 | 1 | 0.91126914 |
| 320 | 512 | 1 | 0.91127177 |
| 640 | 512 | 1 | 0.91127211 |
| 320 | 512 | 2 | 0.91127177 |
| 320 | 128 | 1 | 0.91120252 |
| 320 | 256 | 1 | 0.91124634 |
| 320 | 1024 | 2 | 0.91127836 |

At 128 levels a [uniform-radius implementation](switch.md) gives 0.91120287. The two estimates differ by about $3.4\times10^{-7}$ at 320 cells. The shift from changing the level cutoff is larger. The cutoff is part of this finite model. No continuum threshold is inferred. At the reference tangency the maximum absolute discrepancy between the algebraic expansion rate and the integrated acceleration falls from $7.08\times10^{-6}$ to $1.09\times10^{-6}$ on doubling radial resolution. For offsets $\pm10^{-6}$ the two final energies are about 503.400 and 503.429. The central energy slope approaches about $-1.43\times10^4$ per unit $r$ over the tested small offsets.

At the reference grid's own tangency, prepare a **real squeeze** $z_{10}=\epsilon/10$ on all 100 oscillators in level ten. For equal and opposite signs the initial conformal energy is identical, $10\epsilon^2/(1-\epsilon^2/100)$. It is included in the junction. The minimum changes with derivative about $-0.842606$. For $\epsilon=+0.001$ a gap of 0.00453 opens. For $-0.001$ the interaction remains on through the trough. The first radii agree within $2\times10^{-12}$ across the paired runs. The gap prediction uses the same Taylor formula with $X_r\delta$ replaced by $X_\epsilon\epsilon$. These are deliberately excited inputs. Treating them as random vacuum histories would add spurious energy.
