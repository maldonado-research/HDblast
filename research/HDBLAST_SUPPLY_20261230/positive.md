# Does the momentum test depend on backward substeps?

[Study](README.md) · [Original split](share.csv) · [Positive steps](positive.csv) · [Independent implementation](positive.py)

**The same pilot cases reach the momentum boundary with forward steps alone.** Assign half the loaded energy to an identical uncoupled receiver. The active half keeps the same initial speed, with energy $D_a=2.5v^4$ and momentum $p=\kappa v^3$, $\kappa=10/3$. In this test the centered drive completes the stroke with about 4.932 units left. The disabled and offset cases reach a proposed kick that would exhaust the active momentum. This is evidence of a possible stall in the finite model.

| Pilot | Event | Time at step 0.000750 | Time at step 0.000375 | Stroke reached, finer step |
|---|---|---:|---:|---:|
| Disabled | Momentum boundary | 0.0610310 | 0.0610313 | 60.92% |
| Centered | Complete | 0.1018570 | 0.1018566 | 100% |
| Offset | Momentum boundary | 0.0581214 | 0.0581219 | 57.63% |

Times are conformal intervals after release begins. The original split has a backward substep and reports the last accepted full step before a rejected kick. This calculation instead interpolates the first momentum crossing. Agreement concerns which cases reach the boundary.

## Independent update

Reuse the three pilot launch states. Rebuild the pump sine matrix, four radial oscillator blocks and changing potential from the finite Hamiltonian. Compare the starting matrix of potential values and the initial energy against the launch. The implementation uses a symmetric potential half kick, free drift and potential half kick. All durations are positive. It does not call the original discharge solver.

For stroke coordinate $s$ measured from the release gate, let $x=\min(1,s/0.145)$ and $g=10(1-x)^3(1+3x+6x^2)$. At fixed coordinate the potential only changes phases, so its momentum force $F=-g_s\langle\partial_g H_0-G/10\rangle$ is constant throughout that kick. Here $G$ is the joint ground energy. Combining two adjacent half kicks gives $p_+=p_-+hF$ at node $n$, with momentum samples staggered by $h/2$. During the free drift, the active clock advances by $h(p/\kappa)^{1/3}$.

* If $p_->0$ and $p_+\le0$, stop. Estimate the event time by $h(n-1/2+p_-/(p_--p_+))$. The reported progress uses the fixed coordinate at the kick. The **energy_before** column uses $p_-$ and can remain positive.
* If the drift reaches the end of the stroke, interpolate at constant speed within the drift. Subsequent clock force vanishes.

The interpolated times change by less than $6\times10^{-7}$ on halving the step. The largest absolute energy discrepancy at accepted synchronized nodes is below 0.0028. The speed derivative with respect to momentum diverges at zero. Step refinement here establishes neither a rigorous time bracket nor a physical continuation through that boundary. The calculation shares the original preparation and truncation.

Run **python3 -IB positive.py** to check the saved signs, time interpolation, energy relation and refinement. **python3 -B positive.py CACHE** uses the pilot files from [the launch](collect_wave.py) to regenerate the table with NumPy and SciPy on one thread.
