# A moving source and a finite expanding radiation phase

In this example the initially empty critical receiving shell starts at radius 2 and at rest. A pre-existing source moving toward it sends a narrow pulse from radius 1.9979. The entire pulse arrives by time 0.001274 on the receiver’s clock. It could therefore communicate before the earliest 0.002163 trigger in the earlier shallow-source simulations. This calculation follows power in a radial beam. Whether the signed field can trigger the older scalar interaction is a separate question. All quantities use the five-dimensional AdS and critical-tension units of the project. [Earlier timing study](https://github.com/maldonado-research/HDblast/tree/28740381587f2516dfdbfa54385980c0186a725a/research/HDBLAST_DEEP_EMITTER_TRANSPORT_20261210)

## Source and absorption

Use identical incoming beams from the two mirror copies, ordinary pressureless timelike sources, empty pure AdS interiors and initial neutral bulk mass parameter 4. The two shells’ initial events lie on one static time slice. The source starts at proper radial speed $v_0=dR/ds=3$. Its local three-speed relative to the initial static gap observer is 0.83239 in units of light speed. The junction fixes its rest energy per unit solid angle to $E_0=0.27230778$ per source. This changes the earlier reference energy of 0.978115. Each source emits 90% of its rest energy toward the receiver in 0.0002 units of its own proper time. With $z=s/0.0002$, the normalized power shape is $140z^3(1-z)^3$ for $0\le z\le1$. Recoil reverses the source’s radial velocity to −3.36685 by the end of emission.

The proper-time equations for the source follow from the ordinary timelike radial junction with outgoing Vaidya–AdS on the far side. For $P=-dE/ds$, $\beta_i=\sqrt{1+R^2+v^2}$, $\beta_g=\beta_i-2E/R^2$, the source satisfies $dv/ds=-R-2E\beta_i/R^3-\beta_i P/E$ and $d\mu/ds=-4P(\beta_g+v)$. Every step is linked to a receiver event by $g=ds/d\tau=(\beta_g+v)/[a(1+e+H)]$, the frequency ratio measured by the two observers. The resulting total received power density is $F=2Pg^2/a^3$. Both sources together emit 0.490154 units per unit solid angle in their own frames. In the central run the receiver absorbs 0.890392 in its frame. The energy gain per arriving photon depends on the relative motion and gravitational frequency shift. [Source and receiver junctions](https://github.com/maldonado-research/HDblast/blob/28740381587f2516dfdbfa54385980c0186a725a/research/HDBLAST_DEEP_EMITTER_TRANSPORT_20261210/finite/README.md)

The receiver has a vacuum-like component with density $V$ and pressure $-V$, and a radiation component with density $r$ and pressure $r/3$. Its total density above tension is $e=V+r$. A specified fraction $\eta$ of the incoming power enters the stored component. An internal energy transfer $Q\ge0$ converts it into radiation later. The equations on the receiving proper clock are

$$
\dot V=\eta F-Q,\qquad \dot r+4Hr=(1-\eta)F+Q,\qquad
\dot H=a^{-2}-4(1+e)r-2\mu/a^4-F .
$$

Thus $e+p=4r/3\ge0$ and the transfer cancels from total local energy conservation. The outgoing source power, initial velocity, energy partition and later conversion law are specified inputs. A microscopic source and material producing these histories remain to be constructed.

## Which receivers turn around?

After the tail, $F=Q=0$ until the chosen release event. Then $V$ and $C=a^4r$ are constant. Writing $y=a^2$, the Friedmann constraint gives $y^2H^2=G(y)$, with

$$
G(y)=V(2+V)y^2-y+\mu+2(1+V)C+C^2/y^2.
$$

The convex function $G$ gives a second check on the evolution through $H=0$. Its largest simple root on the contracting path gives the minimum radius. The calculation checks the root on the allowed exterior interval, the positive slope of $H$ at the bounce and subsequent re-expansion. A double root is a limiting case with divergent approach time. Varying $\eta$ within the tested bracket 0.70–0.75 places a double root near $\eta=0.744784$. This value depends on the launch and pulse.

| Share deposited in vacuum-like storage | First turnaround in the post-tail exterior | Minimum radius | Wall time at minimum |
| ---: | --- | ---: | ---: |
| 0% | No | — | — |
| 70% | No | — | — |
| 75% | Yes | 1.77559 | 2.61254 |
| 80% | Yes | 1.86712 | 1.26569 |
| 100% | Yes | 1.93856 | 0.55636 |

For all rows the bulk mass at the tail is 0.439389. At the 80% bounce the local radiation density is 0.029306, $\dot H=+0.083447$ and the source on the same outgoing cut lies at radius 1.10173. The source and receiver remain timelike, separate and outside marginal spheres on all calculated cuts to the first return. During the pulse the code checks both lapses, junction constraints and separation on a resolved time grid. A conservative analytic ordering bound is also available: $v(s)\le3$ bounds source motion by 0.0006 during emission. The numerical receiver radius at the tail exceeds 1.99995 and decreases throughout the pulse in all five runs. After emission the source moves inward ever faster on its own clock. On the outer branch of $G$, convexity and $G(y_b)=0$ imply $yG'(y)-G(y)\ge y_bG'(y)\ge0$. Hence the receiver’s inward proper speed $-\sqrt{G(y)/y}$ increases toward zero as its radius shrinks. The source’s tail speed already lies below the receiver’s. At a common radius in the static gap, $dr/du=v(\sqrt{f+v^2}+v)$ increases strictly with $v$ for $f>0$. A first encounter approaching the bounce is therefore impossible. Separation continues while the receiver expands.

## Release into radiation

In the 80% case the receiver returns outward through radius 2 at time 2.530306. We use that event to activate a smooth internal transfer over the next 0.05 receiver proper-time units. For $x=(\tau-\tau_{\rm start})/0.05$, take $Q=V_{\rm start}\,140x^3(1-x)^3/0.05$ inside the interval and zero outside. This exhausts the stored component. Integrating the radiation ledger gives $\Delta(a^4r)=\int a^4 Q\,d\tau$ during release. The timing and width are choices made for this demonstration.

| Receiver event | Wall time | Radius | Fractional expansion rate | Vacuum-like density | Material radiation density |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pulse ends | 0.001274 | 1.999957 | −0.111552 | 0.089040 | 0.022262 |
| Bounce | 1.265693 | 1.867122 | 0 | 0.089040 | 0.029306 |
| Release starts | 2.530306 | 2.000000 | +0.111570 | 0.089040 | 0.022260 |
| Release ends | 2.580306 | 2.011155 | +0.106568 | 0 | 0.109835 |
| Expansion ends | 2.975793 | 2.053029 | 0 | 0 | 0.101145 |

The receiver continues to expand with only material radiation above tension for 0.39549 proper-time units. Its radius grows 2.08% over that interval. Material radiation’s linear term contributes 89.11% of the sum of the local linear and bulk radiation-like terms, $2C/(2C+\mu)$. The closed shell then recollapses. With $C$ fixed, the upper turning radius also solves $a^2=2C+\mu+C^2/a^4$. The pulse, both receiving components and the energy exchange enter the gravitational equations throughout. The duration of this model radiation era and its equation of state alone do not determine a temperature, a particle distribution or an observed cosmological history.

Run `python -I -B check.py --output /tmp/moving-emitter-results.json` from this directory with NumPy and SciPy installed. The four-momentum conventions and earlier one-source normal-acceleration checks are documented with the source junctions. [Equations and independent root checks](check.py) · [Numerical records](results.json)
