# The archived two-oscillator source on a larger receiver

Can a turnaround survive when the source keeps the proper energy and power history used in the earlier studies? Each donor starts with 0.97811515 in its rest frame per unit comoving solid angle. The proper oscillator frequencies, couplings, center/offset initial displacements and half of the energy directed toward the receiver come from the archived calibration. This transfer uses the power history from the isolated current sheet. It prescribes a pressureless emitting shell with a vacuum interior and retains the other half as rest energy. The original field phases, scattering and microscopic material stresses on the receiving shell require a separate wave model. [Original source study](../../HDBLAST_DEEP_EMITTER_TRANSPORT_20261210/native/README.md)

We start the empty, critically tuned closed receiver at rest at radius 4.7. One dust source on each reflected side starts at radius 4.6953. Changing the receiver radius fixes the initial gap mass to 22.09. With the given donor rest energy and zero mass inside it, the junction equation fixes the initial *magnitude* of its radial velocity. We choose the outward sign. The resulting speed measured by a static observer in the gap is 0.54543 times the speed of light. This launch requires prior directed motion. Its origin is an open physical input.

## Absorption and turnaround

The receiver initially puts 98% of the incident energy into an assumed component with pressure equal to minus its density and 2% into ordinary radiation. We keep that negative-pressure energy constant once emission stops for this turnaround test. The pulse begins on the common static initial slice. In the center run its first ray reaches the receiving shell at proper time 0.00100102. By time 0.00216307 it has deposited 1.30442 units per unit angle in the receiver frame. This last clock value was the earliest archived simulated trigger in the radius-2 model. The larger receiver has a different physical area. Triggering its original material response would require its signed local field and matter equations.

| Initial oscillator preparation | Combined local emission | Local energy received | Smallest receiver radius | Receiver time at the minimum |
| --- | ---: | ---: | ---: | ---: |
| Center | 0.978115 | 1.350515 | 4.622090 | 2.666176 |
| Offset | 0.978115 | 1.350508 | 4.622083 | 2.666392 |

The initially approaching sources supply a frequency increase. The energies on opposite ends of the beam use different local rest frames. The center computation leaves mass parameter 9.395991 in each gap, and the junction and mass-flux equations agree to within $1.1\times10^{-10}$. By the pulse tail the emitting shell is moving inward faster than the target. A first intersection on a common exterior light cone is impossible before the bounce, since the donor continues to accelerate inward and the receiver’s areal speed increases toward zero. On the exterior the outgoing-coordinate radial speed increases strictly with proper radial speed at fixed radius. [Second solution using the outgoing light coordinate](../original_cross/README.md)

The calculations with 5% ordinary radiation and 95% vacuum-like storage still turn around at radius 4.7 initial size. At 6% ordinary radiation the matched state has no turnaround. Sending all the energy into ordinary radiation also fails. At 2% radiation, reducing the starting receiver radius from 4.7 to 4.6 still gives a bounce, while 4.5 fails, with the source boost recomputed for the fixed rest energy in each run. These are parameter tests within this family. [Positive and failed controls](results.json) · [Postpulse root criterion](../window/README.md)

## Numerical method

In donor proper time the inner static-frame rapidity $\alpha$ obeys
$$
\frac{d}{ds}\left[\alpha-\ln(E/E_0)\right]
=-\frac{R\beta_i}{1+R^2}-\frac{2E}{R^3},\qquad
\frac{dR}{ds}=\sqrt{1+R^2}\sinh\alpha.
$$
We reconstruct the gap mass from the signed donor junction, evolve an independent mass-flux ledger, and evolve the receiving fluids, rate of expansion and clock on the same outgoing light ray. At the tail the code solves the conserved two-fluid potential for its first outer turning point and integrates the proper time to reach it. Stopping the extremely small oscillator tail after four donor periods in place of two changes the computed bounce time by less than $2\times10^{-9}$ in both preparations. The verifier also checks convergence in step size and tolerances. [Source code](check.py) · [Conditions on a stationary donor](../rest/README.md)
