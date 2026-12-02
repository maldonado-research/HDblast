# Six source-to-wall histories after first particle production

We reran the coupled radial model from the original outer source, including the wall scalar, shell expansion, field and charged fluid. We compare the benchmark amplitude with an increase of 0.1% on three radial grids. The executable reuses the existing recorder and the same initial conditions, collision-channel fraction, scalar action and mass parameter. The source dose scales as the square of its amplitude. The cell counts are 24/6, 48/12 and 96/24 before/after the grid switch, each at CFL 0.04. [Recorded parent parameters](../../HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/prior/envelope/ENVELOPE.json) · [Earlier launch study](../../HDBLAST_AXIAL_ENERGY_ORIGIN_20261202/launch/)

The left end of each birth bracket is the last recorded wall step with zero cumulative accepted daughter rest mass, $D$. We compare runs at equal elapsed wall proper time from that knot. The age $7.05-6.251625052306012=0.7983749476939881$ comes from the nominal benchmark endpoint. The uncertainty in the first accepted birth time is one step, at most $1.34\times10^{-5}$ wall-time units. The exported histories include a further 0.0005 for interpolation. The signed field integrals and physical endpoint values below use the matched age.

| Amplitude | Grid multiplier | Wall time at birth knot | Radius at birth | Radius at matched age | $D$ at matched age | Axial field sign reversals | $C$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 6.251625 | 10.3017 | 12.7529 | 0.001302012 | 4 | 0.350488 |
| 1 | 2 | 6.250058 | 10.2933 | 12.7428 | 0.001301954 | 4 | 0.350521 |
| 1 | 4 | 6.249881 | 10.2924 | 12.7417 | 0.001301950 | 4 | 0.350521 |
| 1.001 | 1 | 9.722441 | 29.9322 | 36.7128 | 0.001279490 | 1 | 0.999437 |
| 1.001 | 2 | 9.935868 | 32.2736 | 39.5651 | 0.001279563 | 0 | 1.000000 |
| 1.001 | 4 | 9.963391 | 32.5887 | 39.9494 | 0.001279569 | 0 | 1.000000 |

Here $C=|\int aX\,dt|/\int a|X|\,dt$ measures cancellation in the longitudinal electric impulse from the fluid-based wall history. The numerator retains the direction of the force. Opposite signs in the denominator both contribute positively. We integrate the piecewise-linear $aX$ and include interpolated zero crossings when integrating its absolute value. On the finest benchmark grid the field reverses at wall ages 0.22008, 0.40929, 0.55640 and 0.68790. At the stronger launch the latest native-grid crossing at age 0.78447 disappears on the two finer grids. $C$ pertains to the direction of the axial input. The particle calculation evolves a separate current and includes births over the interval.

## Clocks and transverse input normalization

Both transverse $\kappa=2$ test waves start at the outer source. The early wave uses the same dose-dependent incoming waveform as the axial source. The late compact wave has support within $6.2546\pm0.003$ in **outer-source proper time** at every amplitude and resolution. Its input amplitude is the nominal flux-normalizing factor 0.021033944837006994 times $A$. We fixed the input waveform as the geometry changed. Tube proper time at first wall production on the finest grid is 6.23649 at $A=1$ and 9.94228 at $A=1.001$. Thus the compact wave is emitted after the benchmark's birth knot and well before the delayed history's birth knot. [Waveforms](../../HDBLAST_POLARIZATION_20261121/fields/waveforms.hpp) · [Reference normalization](../../HDBLAST_POLARIZATION_20261121/fields/FIELDS.json)

Changes in the source radius affect the comoving emitted energy $2\int r_{\rm tube}^3 i^2 \,d\tau$ for a prescribed tube waveform $i$. On the finest grid the late wave carries 0.977161 and 0.634425 units at the two amplitudes, respectively, before multiplying its fields by the particle driver's $0.04/\sqrt{2}$. These are passive mode histories on the fluid geometry. The geometry and incident histories used downstream include the fluid response. A fresh bulk response to the kinetic particles would require a further coupling step.

## Reproduction and checks

Run the command from the study root with a C++17 compiler, NumPy 2 and SciPy available. The research path should contain the earlier HDblast research directories, including the nested source files used by the parent compiler.

```sh
python parent/extract.py --research .. --output-dir /tmp/hdblast-histories --output /tmp/hdblast-parent.json --jobs 2
```

The optional `--meshes 1 2 4` selects radial refinements. Each independent run must reach its buffered endpoint, recover both prior birth-bracket states, retain strictly ordered times, keep $D$ nondecreasing and preserve the $K=2.54$ plateau. The current is independently reconstructed from the density and bulk momentum, and the three Maxwell field pairs are reintegrated from the incoming characteristics and current. Across all six histories the largest normalized field-replay or ledger error is $2.60\times10^{-6}$. The native benchmark also recovers the archived particle inputs and transverse field markers. The normalized work counter in the history uses the nominal benchmark's absolute-work scale. [Extractor](extract.py) · [Full numerical results](results.json)
