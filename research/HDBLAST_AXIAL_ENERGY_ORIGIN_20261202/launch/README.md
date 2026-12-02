# What happens when the source itself changes?

The earlier particle simulation begins with a specified amount of energy on a shell. Here the simulation starts before the wave is emitted. The amplitude of the outgoing disturbance at the outer source is multiplied by a factor $A$. We evolve the radial fields, the wall scalar, the shell radius and its charged-fluid precursor together, and record when the comoving rest of charged daughter particles first becomes positive. The shape and timing of the waveform in the source's proper time are fixed. The source parameter called `dose` enters the field amplitude as its square root, so we multiply it by $A^2$. Geometry can respond to this change, including at the emitting surface. [Parent source and wall equations](../../HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/prior/coupled/joined_forward.cpp) · [Driver and sampling](scan.py)

## First particle formation depends on the history

All times, radii and energy quantities use model units. A first-formation value below is evaluated at the last accepted step with zero daughter rest immediately before the first positive value. We also retained the first positive step. The common comparison time, 6.251625052306012, is the left endpoint of that bracket in the archived benchmark. The following selected rows use the benchmark's 24-cell initial radial mesh and six cells after remeshing. [All 42 runs and both endpoint records](results.json)

| Launch amplitude $A$ | First formation time | Comoving axial energy at formation | What happened during the run |
|---:|---:|---:|---|
| 0 | — | — | Shell contracted to the lower radius limit of 1.6 with zero charged rest. |
| 0.9995 | — | — | Scalar reached 0.35884, below preparation at 0.36. Shell expanded to the upper radius limit of 120. |
| 0.9999 | 6.57492 | 422.04 | Scalar completed its release and the decay channel opened. |
| 0.99999 | 6.27519 | 595.52 | Charged particles appeared. |
| 1 | 6.25163 | 613.39 | The archived onset and stored field were reproduced. |
| 1.00001 | 6.23146 | 629.30 | Charged particles appeared earlier. |
| 1.0005 | — | — | Scalar entered the release stage, reached about 0.52701, and fell short of the mass threshold near 0.53 before radius 120. |
| 1.001 | 9.72244 | 12,100.05 | Charged particles appeared when the shell was much larger. |
| 1.05 | — | — | The parent solver stopped at time 2.95843 when the averaged oscillator re-entered the driving region. |
| 1.1 | — | — | Shell contracted to radius 1.6 with zero charged rest. |

The amplitude samples were exploratory. They establish that raising the launch strength can delay formation, advance it or yield no recorded births during a run. A single monotone cutoff cannot describe the listed outcomes up to the stated stopping points. No occurrence rate or total width in parameter space can be inferred from these samples. The upper and lower radius limits come from the original parent model, and the drive re-entry case identifies a limit of the averaging approximation. A dash denotes an unavailable formation marker.

## A larger store can have a lower local energy density

The distinction matters when comparing different radii $a$. For local axial energy density $\rho=K(E^2+B^2)/2$, the comoving energy in the wall ledger is $a^4\rho$. Proper energy per unit angular volume is $a^3\rho$. Multiplication by the unit three-sphere volume gives the full-shell proper energy in the same normalization. At each recorded left and right state, the driver independently compares the density from $K,E,B$ with the comoving energy divided by $a^4$. Common-time quantities interpolate bracketing states. [Definitions in the solver](scan.py)

| On the fourfold-refined radial mesh | Shell time | Radius | Comoving energy | Proper energy per unit angular volume | Local energy density |
|---|---:|---:|---:|---:|---:|
| $A=1$, own formation | 6.24988 | 10.2924 | 614.761 | 59.7298 | 0.054783 |
| $A=1.001$, own formation | 9.96339 | 32.5887 | 12,283.157 | 376.915 | 0.010890 |
| $A=1$, common time | 6.25163 | 10.2987 | 613.074 | 59.5290 | 0.054497 |
| $A=1.001$, common time | 6.25163 | 8.9135 | 11.236 | 1.2605 | 0.001780 |

At each history's own first formation, the 0.1% stronger launch left about 20 times the comoving energy, 6.31 times the proper axial field energy, and 19.88% of the benchmark's local field energy density. At the common time its comoving store was only 1.83% of the benchmark. The higher-amplitude history expands for longer before formation. The energy needed to reach a later particle target must be recomputed on that history with its own births, radius and other available energy. The 499.67-unit storage requirement in the preceding study applies to that study's benchmark. [Preceding energy requirement](../../HDBLAST_PULSE_MEMORY_20261201/)

![Ratios of comoving axial field energy, proper energy and local density for the 0.1% stronger launch, compared at a common time and at each run’s first particle formation](energy-comparison.png)

## Changing the shell’s response at fixed launch

A separate group holds $A=1$ and sets the final gauge increment equal to the preparation increment, 3,400. The fully coupled solver retains $K=3400.04$ across the interval that would normally bring it down to 2.54. The other stages of $K$ and the scalar potential keep their original laws. Charged particles still appear. On the benchmark mesh this occurs at 6.24108, with only 11.14088 comoving energy units in the axial field. Doubling the radial resolution gives 11.14095. Suppressing this one drop leaves about 1.82% of the benchmark storage at the respective onsets. [Three live release controls](results.json)

## Numerical scope

The benchmark uses CFL 0.04. We repeated selected runs with CFL 0.02 at the same resolution and with doubled radial resolution at CFL 0.04. The radial comparison therefore also halves the cell crossing time. For $A=1$ and $1.001$ we also used four times the initial and late cell counts with CFL 0.04. In order of increasing radial resolution, formation times at $A=1.001$ were 9.72244, 9.93587 and 9.96339. Halving the time step at the original cell counts gave 9.72236. The spatial change matters for this delayed history. The intermesh spread is a resolution check, and the continuum error has not been certified.

The energy ledger, sampled Friedmann residual, chart lapse and areal radius are retained. The first-positive daughter-rest condition refers to the parent fluid with its existing formation law. The earlier discrete-particle model would need to be evolved again on any changed background to determine what kinetic energy the new particle distribution eventually receives.

From this directory, run the following on a checkout or the research archive with its predecessor sources.

~~~sh
OPENBLAS_NUM_THREADS=1 python -I -B scan.py --output /tmp/hdblast-launch-scan.json --jobs 2
python -I -B figure.py --output /tmp/hdblast-launch-energy.png
~~~
