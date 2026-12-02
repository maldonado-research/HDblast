# Would a fresh pulse after particle formation heat the stronger shell?

We keep the stronger launch’s fields, neutral population, shell size and expansion rate at first formation. We then add one transverse emission at the outer surface. This tests a specific way of delivering energy to particles that have already started to form. Changing the time of the original pre-formation emission could change the entire starting state and would require a separate simulation.

On the finest grid both new emissions delivered the same **0.0007817283** proper energy per unit angular volume at the outer surface. The earlier emission brought more energy per unit volume to the shell, whose radius was smaller at that time.

| Finest case, positive field orientation | Earlier added pulse | Later added pulse |
|---|---:|---:|
| Peak arrival age at the shell | 0.01998 | 0.68610 |
| Total wall-frame incident fluence | 2.43395 × 10⁻⁸ | 1.53478 × 10⁻⁸ |
| Fluence divided by no-emission control | 10.68 | 6.73 |
| Change in final particle kinetic energy per volume | +0.0000118% | +0.00000198% |
| Upper kinetic density permitted on a noncontracting shell with this received fluence | 0.00806127 | 0.00805926 |

The original, less intense launch reached a kinetic density of 0.01894467 in the same elapsed time. Added emission reached the stronger shell in both tests. The energy and current bound still leaves its maximum possible kinetic density below 43% of the original endpoint. Reversing the field direction preserved this conclusion. Its finest endpoint density changes were +0.0000102% early and +0.00000160% late.

All 12 simulations retained their respective control’s collision proposal sequence. The measured emitted energy agreed with the common target within 1.7 × 10⁻¹⁵ relative, and repropagating from each final shell history reproduced the applied incident field to within 6.1 × 10⁻¹⁶ in absolute field units. The two times and one emitter energy provide a finite test. Other energy budgets, sources or formation states require their own calculations.

## Matching energy at the emitter

The extra pulse has the same squared-sine profile and duration as the original launch’s late transverse emission. The duration is 0.006 on the clock of the outer surface. We issue it either 0.015 or 0.680 units of that clock after the stronger launch’s first formation. The first pulse arrives when the particles are newly forming, and the second when the unperturbed particle gas is close to its peak kinetic density. Each run adds just one pulse. With start time s, proper time τ and duration D, the extra physical inward field on the second component is

$$
I_{2}(\tau)=A\sqrt{8/(3D)}\,\sin^2[\pi(\tau-s)/D],\qquad s\leq\tau<s+D .
$$

The integrated squared field on this clock equals A². Because the area of the emitting surface changes, equal A² would yield different total emitted energies. We calibrate A and evolve the coupled solution until the actual proper energy per unit angular volume, $2\int r_{\mathrm{tube}}^3 I_2^2\,d\tau$, matches the finest original launch’s emission over its post-formation window. The stronger control emits zero during that window, so the measured tube emission in this experiment comes entirely from the added pulse.

We record the time of the peak change in the received second field component, the kinetic-energy history, collision counts, the expansion and the energy bound on each received waveform. We use the same initial draws and collision seed as each corresponding no-emission control and check the pre-emission histories. The highest-resolution setting also reverses the sign of the added field at both times, preserving the emitted energy and changing the direction of the electric kick. [Complete records](results.json) · [Simulation code](run.py)

For incident energy comparisons at the shell, the local difference in integrated intensity includes both the squared field difference and its interference with the control. The perturbed field is calculated on its own moving geometry. Particle kinetic energy per unit volume is measured in the shell frame. The gravitational model, conserved neutral inventory and assumptions on elastic collisions are the same as in the [moving-shell calculation](../coupled/).
