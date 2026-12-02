# Where the axial field acquired its energy

We reconstructed the complete radial solution behind the particle benchmark, from the initially empty wall field through its last state with zero daughter-particle rest, at wall time 6.2516250523. This is the same state from which the particle study evolved the local current and fields. The recorder samples every accepted step of the original finite-collar solver. It includes the scalar, oscillator and shell energy accounts and adds no source to the equations. [Extractor](extract.py) · [Preceding particle-energy study](../../HDBLAST_PULSE_MEMORY_20261201/)

## Exchange between the radial wave, the scalar and the shell field

Let $a$ be the shell radius, $K$ the positive gauge kinetic coefficient, $X$ and $B$ the physical axial electric and magnetic fields and $I$ the incoming Maxwell characteristic at the wall. The outgoing characteristic is $X-I$. The comoving field energy per project-normalized volume is $U=a^4 K(X^2+B^2)/2$. Before charged particles appear its proper-time balance is

$$
\frac{dU}{dt}=2a^4 I^2-2a^4(X-I)^2+\frac{a^4}{2}\dot K(B^2-X^2).
$$

The native scalar transfer to the field is **+623.217284** and the native net radial transfer is **−9.829753**, leaving 613.387531 stored. Independent trapezoidal quadrature gives 1.952249 gross incoming and 11.782002 gross outgoing, and reproduces the scalar work. The initial field and the particle work both vanish. The largest absolute residual of the native field balance anywhere along the full trajectory is about $1.1\times 10^{-9}$ in these units. These comoving wall transfers have a different weighting from the energy emitted at the outer boundary. [Full results](results.json)

| Stage | Wall time | Electric energy | Magnetic energy |
|---|---:|---:|---:|
| Just before the preparation increase begins | 4.95759 | $7.1\times10^{-9}$ | 0.000131 |
| End of preparation | 5.36097 | 0.000352 | 11.14072 |
| Just before the final decrease of $K$ | 6.22469 | 0.46547 | 10.67543 |
| End of that decrease | 6.24820 | 616.70042 | 0.001372 |
| Immediately before particles appear | 6.25163 | 613.38711 | 0.000422 |

The late decrease takes $K$ from 3400.04 to 2.54. The electric displacement $a^2 KX$ changes from about −56.26 just before that decrease to −55.82 at particle formation. When the displacement is nearly preserved, the electric energy grows approximately as $1/K$. The scalar equation includes the opposing work on the scalar in the native simulation. A separate ledger converts between the scalar and field work using the appropriate powers of the changing radius. [Source equations](../../HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/prior/coupled/joined_forward.cpp)

## Which prepared fields can reach the benchmark?

For controlled comparisons, take the recorded $a(t)$ and $I(t)$ as fixed inputs at the wall. The canonical field coordinates $d=a^2 KX$ and $g=a^2 B$ obey the prebirth equations

$$
\dot d=-2d/K-2Kg/a+4a^2 I,\qquad \dot g=2d/(aK).
$$

An independent implicit-midpoint solution recovers the native peak-normalized energy history to $3.3\times10^{-8}$. Holding $K$ fixed at 3400.04 from just before its final decrease, with identical initial fields and incident characteristic, leaves **11.14089** units at birth. Keeping $K=2.54$ throughout the whole trajectory from zero field leaves **0.00001983** units. These controls isolate the electromagnetic response to a specified material history. A change to the actual scalar or outer source can also change the radius, reflection, birth time and transfer of energy. [Calculations](measure.py)

To test the role of field composition, retain the same **11.140893** units immediately before the final decrease and evolve each orientation with the original coefficient history. A purely magnetic initial field with the native magnetic sign yields 0.01539 units. A purely electric initial field with the native electric sign formally yields 14,583.8 units. This latter value assumes the previous scalar trajectory can be imposed externally, so it supplies the work demanded of it. The actual mixed state ends at 613.38753 in the coupled parent.

A necessary composition condition follows for an arbitrary orientation on this same fixed history. Define energy-normalized coordinates $y=(d/\sqrt{2K},g\sqrt{K/2})$, so $\|y\|^2=U$. Let $S_E,S_B$ be the columns of the linear source-free propagator from just before the decrease to the birth endpoint. Its additive forced response from zero initial data is $w$. The numerical column norms are 36.18047 and 0.0371001, and $\|w\|=0.00033739$. Since $|y_B|\le\sqrt{U_0}$, the triangle inequality implies that attaining a target energy $U_*$ requires

$$
U_E\geq
\left[\frac{\max(0,\sqrt{U_*}-\|S_B\|\sqrt{U_0}-\|w\|)}{\|S_E\|}\right]^2.
$$

With $U_0=11.140893$ and the preceding kinetic study's required stored energy $U_*=499.67055$, at least **0.37748 units**, or **3.388%**, must be electric immediately before the decrease. The native state contains 0.46547 electric units, or 4.178%. This necessary inequality uses numerical transfer coefficients and allows either sign of each component. Actual delivery also depends on the available scalar energy and on how the source prepares the fields. [Input energy floor](../../HDBLAST_PULSE_MEMORY_20261201/energy_ceiling.json)

The extractor also supports a smaller radial time step on the same spatial mesh. Using `--cfl-factor 0.25` in place of the reference 0.5 gives 973,934 steps to the last zero-daughter state and 613.38750 units of axial energy. Scalar work is +623.21742 and the net radial contribution is −9.82991 on that temporal refinement. From this directory, both the reference and this check can be generated as follows.

~~~sh
python -I -B extract.py --output /tmp/hdblast-prebirth.npz
python -I -B measure.py /tmp/hdblast-prebirth.npz --output /tmp/hdblast-origin.json
python -I -B extract.py --cfl-factor 0.25 --output /tmp/hdblast-quarter.npz
python -I -B measure.py /tmp/hdblast-quarter.npz --output /tmp/hdblast-origin-quarter.json
~~~
