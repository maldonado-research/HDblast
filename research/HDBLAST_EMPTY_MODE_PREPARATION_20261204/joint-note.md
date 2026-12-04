# Joint launch from one charged preparation

The nonlinear, closed-port preparation creates a slow excitation from the first of the two original fast modes. At the sixth zero of the active donor its displacement interaction vanishes. All three then coast under their own Hamiltonians to the first later zero of the *total* radiating current. Opening at that event supplies one definite set of positions and momenta for the two original fast modes and one definite position and momentum for the protected slow mode.

For each fast mode let $(C_i,P_i)$ be displacement and velocity quadratures in units of $\sqrt{2U_0}$. With native tube radius $r$, assign $Q_i=\sqrt{2rU_0}\,C_i/\Omega_i$ and $p_i=\sqrt{2U_0/r}\,P_i$. These obey the original emitter Hamiltonian and give $U_i=U_0(C_i^2+P_i^2)$. Both individual momenta are retained. The native incident characteristic is $I=-(g_1p_1+g_2p_2)/(2r)$, which vanishes at the selected time. The fast source then responds to its own emitted field and to waves returned by the bulk, as it does in the original native scheme. The numerical energy ledger debits its *actual* reduced energy at launch.

The value of the boundary field matches the initially unperturbed characteristic. Its proper-time slope is nonzero, as in the reference native source released from rest. The launch thus uses the same weak initial-boundary prescription. A differentiable match to quiet fields at all derivative orders would require a physical opening model. Its switch work and waveform would need their own assessment.

The isolated preparation uses a common proper clock and effective oscillator units. At matching the fast modes occupy the modeled tube ($r\simeq1.996005$ initially), and the slow mode occupies an ideal adjacent emitter following the wall ($a=2$ initially). Their subsequent clocks and radii enter their respective equations. The study identifies their local energy quadratures across this preparation-to-launch boundary. Transport between physical devices, the stresses supporting their separation, slow-source gravitational backreaction, angular coherence, and the microscopic latch are open physical assumptions.

The native calculation transports both independent slow quadratures on its actual contraction, bounce, and expansion, auditing energy exchange with expansion and the maintained closure of the density-dependent receiver. At radius 120 it carries exactly its prepared phase and energy into the previously published reciprocal receiver, on the corresponding *measured* high-source background. Controls remove the source port or the receiver's axial interaction at that same carried state. The high-source energy ledger contains the two mirror copies; the original allocation and the printed slow-mode energy are per copy per unit solid angle. All times and energies are in model units.

## Outcomes with the transported phase

| Native preparation | Slow energy after charging | Slow energy at radius 120 | Slow phase at radius 120 (rad) | First saddle after matching | First radiation majority | Longest majority interval through time 12 |
|---|---:|---:|---:|---:|---:|---:|
| Center, fourfold | 0.000657009 | 0.000691038 | +0.49130 | 0.78262 | 2.37317 | 1.10309 e-folds |
| Center, eightfold | 0.000657009 | 0.000691054 | +0.49164 | 0.78287 | 2.37394 | 1.10305 e-folds |
| Half-positive, fourfold | 0.000650627 | 0.000625681 | +2.79574 | none | none | 0 |
| Half-positive, eightfold | 0.000650627 | 0.000625618 | +2.79463 | none | none | 0 |

All four native trajectories pass through a minimum shell radius and reach the radius-120 match. The eightfold center receiver first crosses the saddle at radius 175.286 and reaches radiation majority at radius 376.213. Removing either the auxiliary source port or the axial interaction prevents the crossing in all four same-state controls for the center preparation. Both half-positive trajectories continue to time 12 with radiation fractions below $10^{-19}$. Across all four trajectories the final two-copy high-frequency energy ledgers close to within $7.53\times10^{-11}$ in the original units. Each of the two preparations is a specified dynamical example. These outcomes alone give no estimate of the probability of release under other source conditions.

## When a missed release stays inaccessible

After the density switch reaches one, the source port and axial coefficient are constant. On a continued regular expanding branch let $K_s$ and $P_s$ be kinetic and displacement energy of one slow emitter copy, $U_s=K_s+P_s$, $R$ the model radiation density and $S$ the electromagnetic sheet density. The reciprocal wall and finite source equations give

$$
\frac{d}{d\tau}\left[\tfrac12\dot q^2+V(q)-V(0)+R+S+2U_s/a^3\right]
=-2X^2-\frac{4H}{a^3}(K_s+2P_s)-3H\!\left[\dot q^2+\tfrac43(S+R)\right]\le0 .
$$

Thus a value of the bracket below the saddle height at a state still in the false basin excludes a later first crossing, provided the branch continues under the same equations with nonnegative bulk mass, a fully open switch and no new incoming source. The old scalar remains on its flat part if its remaining excursion $|\dot\phi|/[3\sqrt{V_0(2+V_0)-1/a^2}]$ fits inside its plateau interval. Until a first saddle, $V(q)\ge V_0$ because the release field lies on the false side of the barrier. This supplies the expansion bound needed to keep the old scalar on that plateau and keep the density switch open. For $x=q/F\le b$ the program evaluates $V(q)-V(0)=A x^2[b(2-b)/12 +(2-b)(b-x)/6 +(b-x)^2/4]$. All terms are nonnegative. The inequality is analytic conditional on the recorded endpoint. The numerical checks use two solver tolerances.


The half-positive fourfold endpoint has $1.85180\times10^{-9}$ of the required saddle energy in this monotone. The eightfold endpoint has $1.85239\times10^{-9}$. The remaining old-field drift is bounded by $5.86\times10^{-15}$ on both regular positive-mass continuations. An independent integration using log radius as its time variable resolves each ratio to better than $2\times10^{-10}$ relative. The finite-trajectory results and future bound have different scopes.

To regenerate the native study, run `python -I -B joint.py --research /path/to/HDblast/research --input handoff-results.json --work /tmp/hdblast-joint-work --output joint-results.json --jobs 2` with a C++17 compiler, NumPy and SciPy. Run `python -I -B closed_certificate.py --research /path/to/HDblast/research --joint joint-results.json --output certificate-results.json` for the conditional negative checks.
