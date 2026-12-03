# How closely can two free oscillators reproduce the earlier pulse?

The earlier prescribed pulse helped produce charged matter in one shell simulation. Fitting a few pulse moments leaves the field at each instant undetermined. We compare the entire signed field against the earlier target using every allowed release state of the calibrated two-mode source. This test holds the emitting radius fixed and sets incoming radiation from both directions to zero. The coupled shell experiments start the source immediately and include returning waves. [Original emitter calibration](../../HDBLAST_POLARIZATION_EMITTER_20261203/moments/) · [Prescribed waveform](../../HDBLAST_EQUAL_ENERGY_PREPARATION_20261202/emitter/)

## The best match at each release time

Write time $u$ in units of the prescribed width, 0.001 in emitter proper time. Let $A$ be the generator in energy-normalized oscillator coordinates and $h$ the output vector scaled so that $A+A^T=-hh^T$. The eigenvalues of $A$ have negative real parts. For a unit release vector $x$, the outgoing field is $h^T e^{Au}x$ for $u\ge0$ and zero earlier. Integrating the derivative of $\|e^{Au}x\|^2$ shows its squared field norm is one. Normalize the prescribed target $f(u)$ to the same norm.

For release delayed by $d\ge0$, the overlap is $x^T b(d)$, with

$$
b(d)=\int_d^{u_{\rm end}} e^{A^T(u-d)} h f(u)\,du .
$$

If $P$ projects onto the allowed initial states, the largest attainable signed overlap is $\|P b(d)\|$, by Cauchy–Schwarz. A maximizing initial state points along $P b(d)$. A release after the target ends has zero overlap. With equal fluence the squared relative field error at optimum is $2(1-\|P b\|)$. If amplitude is also freely fitted, the smallest squared residual is $1-\|P b\|^2$. These are field norms integrated over the entire pulse and tail. They do not measure the energy delivered to particles.

| Allowed states at release | Best overlap at zero delay | Best overlap with a delay, approximately | Estimated best delay in proper time |
|---|---:|---:|---:|
| Two displacements, both modes at rest | 0.21335 | 0.98604 | 0.001752 |
| Displacements and velocities with zero net initial current | 0.24049 | 0.99039 | 0.001619 |
| All displacements and velocities at fixed energy | 0.26133 | 0.99039 | 0.001619 |

Timing accounts for much of the disagreement between the free source and the prescribed waveform. Even with delay free to vary, the equal-fluence field error exceeds **16.4% for release at rest** and **13.5% with arbitrary initial motion**, using the conservative numerical envelopes below. The timing comparison allows the ideal source to be released later. Implementing a physical release mechanism on the moving tube is an additional initial-value problem. [Waveform comparison](../waveform-comparison.png) · [Measured values](results.json)

## Checking the delay search

We divide the support into 262,144 cells of width $\delta$. To evaluate the projection at every grid delay, we replace the target by its midpoint value on each cell. The cell integral of $e^{A^T u}h$ is evaluated by a block matrix exponential. A backward recurrence propagates each cell's contribution to every earlier release. The output norm follows from the same finite pulse, including the free source's complete decay after the support.

Analytic bounds control both the replacement of the target and the spacing of release times. For the unnormalized target $b_0$, the smooth carrier has a single maximum $M=2/(3\sqrt3)$ and variation at most $2M$. Each of the two taper factors varies monotonically by one. The product rule gives $\mathrm{TV}(b_0)\le4M$ and $\mathrm{TV}(b_0^2)\le4M^2$. The integral of the cellwise absolute replacement error is at most $\delta\,\mathrm{TV}(b_0)$, and the squared-norm integral differs by at most $4M^2\delta$. Passivity gives $|h^Te^{Au}x|\le\|h\|$ for any unit $x$. Translating the target through a distance $s$ changes its unnormalized overlap by at most $s\|h\|\mathrm{TV}(b_0)$. This also holds across release time zero because the full-line target is continuously extended by zero. The nearest grid delay is at most $\delta/2$ away.

Including normalization, the computed knot errors are bounded to about 0.000317 from discretization, with a further 0.000141 between delays. The report lists a separate floating-point allowance of $5\times10^{-9}$. We check the peak grid delay and zero delay by independent adaptive integration of the continuous waveform. These numerical envelopes include the analytic discretization errors and an arithmetic allowance. They condition on the calibrated source parameters and target shape. [Calculation](check.py)

The positive reflected preparation has overlap 0.20851 with the prescribed pulse at zero delay, versus 0.17452 for the original preparation. The reflected state also matches the original signed area and fluence in this isolated experiment. Those three summaries still do not determine the scalar's response on a moving wall. [Source preparations](../prediction/) · [Coupled histories](../runs/)
