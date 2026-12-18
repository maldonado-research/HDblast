# Can a reply reach an expanding wall in time?

Ricardo Maldonado · HDblast · 18 December 2026

[Illustrated brief](reply.pdf) · [Try the radius comparison](https://maldonado-research.github.io/HDblast/arrival/#reply) · [Proof of causal ordering](order.md) · [Lifetime energy limit](ceiling.md) · [Checks and critical behavior](checks.md)

A spherical receiver expands from radius 2. As soon as light from an inner layer can first reach it, the receiver sends a signal back. The inner layer answers instantly. **At source radius 1.8 the earliest possible answer reaches the receiver only at radius 7.47207.** This rules out feedback through the source during the entire expansion to 6, even if both communications travel at light speed.

The result matters for modeling a blast. A source that regulates its output using a measurement made by the receiver after first light cannot use that feedback to increase the radiation received by 6 in this example. Any calculation that requires it must change at least one assumption.

## When is a reply possible?

All radii use the anti-de Sitter length as the unit. The emitter stays fixed. The numbers are threshold radii of the **emitter**, while the deadlines refer to the **receiver**.

| Deadline | Full allowed power | Arbitrarily weak immediate emission |
|---|---:|---:|
| Receiver reaches 6 | 1.81750538 | 1.83621023 |
| Entire future of receiver | 1.73908183 | 1.76526087 |

* Below the first threshold in a row every allowed history misses that deadline.
* Between the thresholds in that row the power history matters. For example, at 1.825 full power succeeds by 6 and sufficiently weak power fails.
* Above the second threshold, even the vacuum travel times permit a reply if the probe leaves at the earliest opportunity. Delaying a message can spoil the result. A source with exactly zero power supplies no trigger.

Use the [enclosures](checks.md) close to a threshold. An arrival exactly at 6 counts. At the lifetime boundary the formal equality corresponds to infinite receiver proper time. There is no finite reception at that equality. The divergence of the reply radius has a [simple pole](checks.md#approaching-the-last-reachable-ray).

## How the model works

Use two identical five-dimensional interiors, each containing a regular anti-de Sitter core, an emitting layer and an outgoing Vaidya region. The expanding receiver joins them. Its constant tension and vacuum energy sum to $B=9/8$. It starts without radiation, absorbs radial null matter perfectly, and dilutes that radiation with equation of state $p_R=R/3$. Each gap starts with mass parameter 8 on a shared static-time slice. The emitting layer obeys the dominant energy condition. The [launch geometry](../HDBLAST_EMITTER_LAUNCH_20261218/launch.md) and [mass and pressure balances](../HDBLAST_STATIC_EMITTER_20261218/source.md) fix the light travel delay and power limit.

The clock labeling outgoing rays advances by a finite amount along the receiver even as its proper time increases without bound. Reducing the gap mass helps an inward ray travel faster. It also changes the receiver's motion. The [comparison theorem](order.md) proves that the latter change gives the inward signal *more* time. This is why two extremal solutions suffice for an entire family of power histories.

* **Energy.** At radius 1.8 at least 29.4475% of the initial local source energy remains when the last usable emission label is reached. Even as the initial gap shrinks to zero, the lifetime comoving yield reaches at most 87.772% of the unrestricted timing bound. The [optimization](ceiling.md) separates both quantities.
* **Motion.** A [finite response model](motion.md) allows the inner layer to move around radius 1.8. For all positive response times in that model the layer remains below 1.82 and the returning signal stays above 1.8247 through the deadline at 6.
* **Gravitational waves.** An [energy estimate](tensor.md) bounds the growth of a weighted quadratic norm by a factor of 20 for unforced linear tensor waves from first reception to 6 at fixed radius 1.8. It holds for all angular degrees $\ell\ge2$. The [earlier growing quadrupoles](../HDBLAST_SHELL_RIPPLES_20261218/README.md) describe scalar-type bending of a nonradiating layer. The corresponding problem on this emitting background remains open.

## Interpretation and next test

These are deductions and numerical checks for an idealized spacetime. The signal has negligible stress. No mechanism for producing an echo is assumed. Prior data, earlier messages, curvature scattering in the gap and genuine matter or radiation backreaction require separate treatment. A finite reflected flux changes the outgoing-only metric. The result gives neither a measured cosmic echo nor evidence for a higher-dimensional origin of the Big Bang. A radiation-like equation of state alone does not demonstrate production or thermalization of visible particles.

A useful next calculation is to propagate a gauge-invariant scalar quadrupole with both junction conditions and perturbed emission from first light to 6. At 1.8 the causal result eliminates one possible feedback route. It leaves the local response of the emitter and scattering between the layers to be solved.

## Related work

* [Caldwell and Langlois](https://arxiv.org/abs/gr-qc/0103070) compare paths between two points on a brane. [Langlois and Sorbo](https://arxiv.org/abs/hep-th/0306281) study emitted bulk gravitons and returns to a cosmological brane. Here a signal must visit a distinct inner layer before it can return.
* [Kodama, Ishibashi and Seto](https://arxiv.org/abs/hep-th/0004160) develop the gauge-invariant brane perturbation formalism. [Ishibashi and Kodama](https://arxiv.org/abs/1103.6148) review the harmonic decomposition and wave equations used in the tensor calculation.
* [Le, *Radiative steering of warp shells*](https://arxiv.org/abs/2606.22531) studies recoil, surface stress and stability for different radiating junctions. Those energy and motion bounds cannot be transferred directly to this spherical AdS geometry.
* The [companion pulse-budget study](https://doi.org/10.5281/zenodo.25399685) distinguishes the cost of completing a pulse from the part that can reach a wall in time. Here the lifetime cutoff is calculated on a self-gravitating matter background.

See [reproduction instructions](checks.md) and [license](LICENSE).
