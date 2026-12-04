# What it costs to put the oscillators on the wall

In units with the AdS length and the tuned wall tension set to one, the closed wall obeys

$$
H^2=e(2+e)+\frac{\mu}{a^4}-\frac{1}{a^2},\qquad
\frac{\sqrt{\dot a^2+1+a^2-\mu/a^2}}{a}=1+e.
$$

Here $a$ is the wall radius, $H=\dot a/a$ uses wall proper time, and $e$ is its density above tension. The square root specifies the positive-tension branch. The local metric mass parameter $\mu$ includes the gravitational response of the chosen bulk geometry. Interpreting it as a material energy would require a separate choice of gravitational units, geometry and observer.

## Counting one wall and two emitters

In the inherited finite-collar simulator each source tube has proper time $d\sigma=N\,d\tau$, radius $r$ and stored energy per unit solid angle $U=(r\sum p_i^2+\sum\Omega_i^2q_i^2/r)/2$. Its measured two-tube balance is

$$
2\Delta U+E_{\rm emit}-E_{\rm return}+E_{\rm far}+E_{\rm load}-W_{\rm expansion}=0.
$$

The rate for $E_{\rm emit}$ in wall time is $2Nr^3 I_{\rm emit}^2$. At the wall the measured incoming rate is $2a^3I_{\rm wall}^2$, and its integrated continuity equation uses the *single* wall energy $a^3 e$. Both combine two mirror-related faces. Consequently a model that puts both stored populations on that wall in the same local energy units has $e=2U/a^3$. The single-population comparison uses $e=U/a^3$. A uniform unit three-sphere would multiply each integrated proper energy by $2\pi^2$, leaving the density unchanged. The transfer of actual apparatus between different radii also involves geometry and proper-clock matching. [Two-tube definition](../../HDBLAST_POLARIZATION_EMITTER_20261203/live/emitter.hpp) · [Native source and shell balances](../../HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/native/parent.cpp.gz) · [Inherited signed source state](../../HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json)

## A bound on the launch radius

For fixed bare per-solid-angle budget $B=\kappa U>0$ serving as the only matter on the wall, a rest state with $\mu\ge0$ requires

$$
B\le B_{\max}(a)=a^3(\sqrt{1+a^{-2}}-1)=\frac{a}{1+\sqrt{1+a^{-2}}}.
$$

The numerator increases with $a$ and the denominator decreases. Thus the allowed radii extend from a unique $a_*(B)$ to infinity. At $a_*$ the bulk mass vanishes and $a_*^4-2Ba_*^3-B^2=0$. For specified $\mu\ge0$, the radius solves $\mu=a^2-2Ba-B^2/a^2$ uniquely on this interval. Its derivative $2a-2B+2B^2/a^3$ is positive there since $a_* > 2B$. This statement holds at fixed $B$. Recalibrating the donor energy as a function of radius changes the question.

| Copies on the wall | $e$ at $a=2$ | Max. $U$ per copy at rest at 2 | $\mu$ needed at rest at 2 | Min. $\lvert H\rvert$ at 2, $\mu\ge0$ | Rest radius at $\mu=0$ | Rest radius at $\mu=4$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.1222644 | 0.9442719 | −0.1516379 | 0.0973518 | 2.0648945 | 3.2250447 |
| 2 | 0.2445288 | 0.4721360 | −4.7816304 | 0.5466735 | 3.9734611 | 4.7836094 |

These numbers use $U=0.9781151496823585$. Both preparations exceed the radius-two rest density cap $\sqrt{1.25}-1=0.11803399$. The inherited collar simulation had its massive oscillators on separate source tubes and launched a bare wall at $(a,H,\mu)=(2,0,4)$.

## Removing donor energy at the end of charging

At the first vanishing total donor current let $d=\kappa U_{\rm fast}/a^3>0$ be the density proposed for removal and $s=\kappa U_{\rm slow}/a^3$ the density to retain. Interaction energy has already vanished at this event. The full before density is $e_i=s+d$. Comparing two constraint surfaces at the same $a,H$ gives

$$
\Delta\mu\big|_{a,H}=a^4d(2+e_i+s).
$$

If instead the mass stays fixed at the same radius, the squared expansion rate required is $H_f^2=H_i^2-d(2+e_i+s)$. In 48 of 60 gravitating opening states this quantity is negative. Holding all three of $a,H,\mu$ fixed determines $e$ uniquely on this branch. A simultaneous loss of positive fast energy at fixed geometry would therefore require compensating wall stress-energy or changed junction physics.

A physical limiting example is emission into two symmetric, purely outgoing radial null beams. Write $F\ge0$ for their summed power per *physical wall volume* in proper time. With bounded tangential matter pressure, the short-pulse limit at fixed $a$ gives $P_n=F/2$, $J=-F/2$ and

$$
\dot e\big|_{F}=-F,\qquad \dot H\big|_{F}=-F,\qquad
\dot\mu\big|_{F}=2a^4(1+e-H)F.
$$

The first relation is the wall continuity law, the second comes from $-2P_n$ in the acceleration, and the third follows from $\dot\mu=-4a^4[H P_n+(1+e)J]$. Consequently $1+e-H$ stays fixed during the impulse. Integrating through $\int F\,d\tau=d$ yields

$$
H_f=H_i-d,\qquad
\Delta\mu_{\rm null}=2a^4(1+e_i-H_i)d.
$$

This impulse increases $\mu$ for the registered opening states, whose initial bulk $f=1+a^2-\mu/a^2$ is positive. Both formulas are tested independently against the before/after constraint. The result applies at zero emission duration. Finite emission includes work during expansion and the wall's other acceleration terms. Real null radiation also carries a different state of matter from coherent fast oscillators resident on a remote tube.

| Projection across moving openings | 1 copy, 30 cases | 2 copies, 30 cases |
| --- | ---: | ---: |
| $\Delta\mu$ at fixed $a,H$ | 4.12713 to 4.26373 | 8.72177 to 15.78825 |
| $\Delta\mu$ for pure outgoing impulse | 2.43440 to 6.38473 | 4.03490 to 16.03706 |

For example, the two-copy, initially expanding $\mu=4$ center preparation with the original smooth coupling reaches $a=2.0183825$, $H_i=0.7266141$. Holding $H$ would require $\Delta\mu=8.8309067$. A pure outgoing impulse carrying the same density would instead end with $H_f=0.4888656$ and $\Delta\mu=4.0349041$. Each projection starts from the actual opening state. [All 60 evaluations](results.json)

## Can an outgoing impulse end at rest?

To arrive at $a=2$, $H_f=0$ while retaining $s$ requires $H_i=d$ and

$$
\mu_i=a^2-a^4\{s(2+s)+2(1+s)d\},\qquad
d\le\frac{a^{-2}-s(2+s)}{2(1+s)}\quad (\mu_i\ge0).
$$

For the frozen center preparation from the preceding study, one copy requires $d=0.12218227$ against the cap $0.12490761$. The inverse data are $\mu_i=0.08721819$, $\mu_f=3.99737186$. Two copies require $d=0.24436454$ against the cap $0.12481523$, yielding $\mu_i=-3.82620603$. The offset preparation gives the same feasibility split. These figures specify the algebraic initial data needed for a rest landing. The computed histories above use their own launch data. If every oscillator including the slow mode is evacuated, $s=0$ instead, giving the bare $\mu_f=4$ and $\mu_i=4-4\kappa U$. This last variant removes the charged slow receiver as well.

## Restoring a separate emitting tube

The inherited fast oscillators start at $r=1.996005$ while the wall starts at $a=2$. The collar has finite proper depth $0.002$. An event that emits energy at the wall can causally deliver it to a remote tube only after propagation. Putting the same oscillator coordinates, energy and phases on the tube requires a dynamical transfer and its own clock. A nonzero retained slow energy also changes the bare wall's constraint. Assigning a new bulk mass number alone supplies neither the field profile in the gap nor the stress-energy of a massive tube. [Native collar depth](../../HDBLAST_DYNAMIC_RESERVOIR_20261204/native/check.py) · [Matching assumptions in the preceding study](../../HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-note.md)

For example, an additional spherical timelike emitter of proper surface density $\Sigma$ could separate two AdS regions of masses $\mu_-,\mu_+$. On an ordinary interior/exterior orientation with equal cosmological constants its angular Israel equation is $\sqrt{\dot r^2+f_-}-\sqrt{\dot r^2+f_+}=(\kappa_5^2\Sigma/3)r$, with $f_\pm=1+r^2-\mu_\pm/r^2$. Multiplication by the sum of the square roots gives

$$
\mu_+-\mu_-=\frac{\kappa_5^2\Sigma}{3}\,r^3
\left(\sqrt{\dot r^2+f_-}+\sqrt{\dot r^2+f_+}\right).
$$

The tube uses its own proper time here. Its surface pressure, energy exchange with the radiation, and trajectory must also satisfy the remaining junction and conservation equations. A single-wall instantaneous projection leaves those new data undetermined. This is one possible geometry for further work.

## Replay

From the containing study directory run the following with Python's standard library.

```sh
python -IB constraints/check.py --research .. --moving core/results.json --output /tmp/hdblast-junction.json
```
