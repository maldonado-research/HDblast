# Where did the wave arriving at the shell come from?

The wave can enter the modeled radial region from the outer source, enter it as outgoing radiation from the shell, or already be present when particle formation begins. At a fixed numerical space-time, Maxwell’s equations are linear in the wave. We replay each of these three inputs separately, then add their **fields** to reconstruct the incoming signal at the shell. This decomposition preserves the actual outgoing radiation of the interacting shell in the third contribution. Changing the source in a new experiment can change all three histories. [Transport solver](transport.cpp) · [Measurements](results.json)

The table reports each wave alone and the combined interference, as percentages of the total reconstructed fluence at the shell. They use the finest independent spatial grid. The total reconstructed waveform differed from the original coupled solver by 0.079% RMS for the original launch and 0.000077% RMS for the stronger launch. Each component is measured on that launch’s responsive geometry.

| Contribution | Original launch | Stronger launch |
|---|---:|---:|
| Fields initially in the radial region, alone | 0.0082% | 0.5038% |
| New outer emission, alone | 99.3879% | 0% |
| Measured radiation emitted by the shell, alone | 0.6659% | 98.9943% |
| Interference, all pairs | −0.0620% | +0.5019% |

The 99.3879% here uses the total received fluence over the interval as its denominator. The direct-ray energy ratio in the [clock and propagation test](../frame/) uses the energy emitted in one outer pulse and includes the areas of the emitting and receiving surfaces.

## An independent transport calculation

Use the sampled time-dependent geometry from the converged coupled run, its three incoming outer source amplitudes, its original three radial field modes at formation, and its measured outgoing wall characteristic $O_w=E_w-I_w$. We prescribe $O_w$ itself so that a signal leaving the radial region at the shell exits a component calculation without a prescribed reflection. For example, the outer-source component tracks waves supplied at the outer boundary since formation, including waves scattered within the radial region. Radiation subsequently re-emitted by the shell is counted under the wall input.

The independent solver interpolates the metric onto a uniform spatial grid, uses second-order upwind differences along both characteristic directions and advances the three components and three polarizations with fourth-order Runge–Kutta integration. Its initial potential and its polarization conventions come from the original launch. As a control, both boundaries drive an exact traveling Maxwell mode on a constant-radius cylinder with frequency $\omega^2=k^2+4/r^2$. On 48, 96 and 192 spatial intervals the relative RMS discrepancies were 2.42%, 0.614% and 0.154%. The record separately compares 24, 48 and 96 spatial intervals against the coupled solver on both physical launch histories.

For real vector fields $I_i$ labeled by origin, the fluence matrix is $G_{ij}=2\int I_i\cdot I_j\,dt$. The total fluence is the sum of **all nine** entries. Diagonals give the fluence each component would carry alone. Off-diagonals record interference and each distinct pair enters twice. The integration is exact for the piecewise-linear output waveforms. Fluence here is measured locally in the shell frame over the modeled interval.

## Bound using the energy of the shell and its two radial regions

A separate calculation asks how much local particle kinetic energy is even possible if the radiation received at the shell is unknown. Assume the measured metric history, a noncontracting shell, the original constant coupling, no additional external fields, and the stated finite neutral inventory. Use $k$ for charged kinetic energy density and $U_w$ for the brane electromagnetic energy density. In one radial region use
$e=I+O$, $z=I-O$, wave potential $A$, and

$$
B=\int_0^d \left[\tfrac12 r^3(|e|^2+|z|^2)+2|A|^2/r\right]dx .
$$

Here $r$ is the areal radius, $N$ is the lapse, and $u$ the rate of change of the areal radius in local proper time. The radial Maxwell equations give a flux difference and a geometric work term,

$$
\dot B=[Nr^3 e\!\cdot\!z]_{0}^{d}
 +\int_0^d\left[r^3N_x e\!\cdot\!z +
 \tfrac12 Nu r^2(|z|^2-|e|^2)-2Nu|A|^2/r^2\right]dx .
$$

At the shell the first term contributes $a^3(|O_w|^2-|I_w|^2)$. The shell energy equation contributes its negative *twice*, in the model’s two-sided normalization. Thus the wall exchange cancels from $L=a^3(k+U_w)+2B$, even for a strong incoming wave. The pressure work of expansion of the charged gas and brane fields can only reduce $L$. Elastic collisions preserve energy. The kinetic energy injected as neutral particles decay is bounded by $(R_{\max}-1)Y_0=0.05Y_0$ over the interval in comoving units.

The largest eigenvalue of the local geometric work form on $(e,z)$ relative to their energy is $\sqrt{N_x^2+(Nu/r)^2}$. This value also bounds the growth coefficient of the potential energy. Let $g(t)$ bound this quantity everywhere in the collar and write $P_\text{src}=2N_d r_d^3|I_d|^2$. Dropping the nonnegative energy escaping the outer boundary gives

$$
 k(t)\le \frac{L(0)+0.05Y_0+\int_0^t P_\text{src}\,ds}{a(t)^3}
       \exp\!\left(\int_0^t g\,ds\right).
$$

The solver bounds spatial cubics by their Bernstein coefficients in each cell and encloses adjacent times for their linear interpolants. It also adds conservative allowances for the interpolation differences between the supplied $N_x,r_x,Nu$ and the derivatives of the interpolated $N,r$. These enter the estimate of $g$ as $|N_x-\partial_xN|+3N|r_x-\partial_xr|/r+3|\partial_t r-Nu|/r$. We verify continuity of the metric at radial cell faces so their fluxes cancel. The growth rate also covers any positive difference between the interpolated wall volume growth and the expansion used in the energy equation. The source allowance includes the largest ratio of the interpolated outer lapse to the sampled source clock rate on emitting intervals. Initial stored radial energy is bounded cell by cell in the same representation. Before the compact pulse can enter the tube its additional energy allowance is zero. From its first possible overlap onward the full pulse is allowed using its maximum emitter area over support. The numerical enclosures use floating-point margins. The bound covers the stated metric envelopes. A different gravitational history or matter model requires its own inputs. [Energy calculation](energy.py)

One can invert this bound before choosing an emission time. Let $G=\max_t\{\exp(\int_0^t g\,ds)/a(t)^3\}$ and allow an arbitrary post-formation source history with total emitted proper energy $S$. Then $k\le G[L(0)+0.05Y_0+S]$ throughout the interval. For the recorded stronger geometry to permit the original density of 0.01894467 at even one time, the source needs at least **214.49** model energy units per normalized solid angle. That is **more than 274,000 times the energy of the original late transverse pulse** (0.00078173). Supplying one such pulse at any time leaves the upper density below 0.012092 on this geometry. This is a necessary condition, deliberately favorable to heating. Stronger sources may also alter the geometry and would require recomputing $G$. [Numerical inversion and inputs](results.json)
