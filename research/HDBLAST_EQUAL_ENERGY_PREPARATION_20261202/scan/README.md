# Does pulse duration affect the first charged particles at fixed emitted energy?

We start the coupled shell calculation before the source emits its pulse. The same radial fields, shell, scalar and neutral precursor evolve from the same initial data in every duration comparison. We change how long the outer source emits and adjust its amplitude to deliver the original energy on the evolving emitting surface. This tests whether a single number, the emitted pulse energy, specifies the preparation of the charged population in this benchmark.

## Results

On the finest mesh, the standard pulse creates charged daughters at both energy budgets. At the same switch-on time, shortening the pulse by just 0.1% leads to zero daughter rest through radius 120 at both budgets. The sampled widths preserve their birth or absence classifications on all three radial meshes. The independent time-step test preserves the classifications at its three sampled widths.

| Width / original | Original energy budget | Energy budget of the 1.001-amplitude reference |
|---:|---|---|
| 0.990 | No birth, peak φ 0.527071 | No birth, peak φ 0.474894 |
| 0.999 | No birth, peak φ 0.527855 | No birth, peak φ 0.521192 |
| 1.000 | Birth at 6.24988, density 0.05478 | Birth at 9.96339, density 0.01089 |
| 1.001 | Birth at 6.35301, density 0.03942 | No birth, peak φ 0.526820 |
| 1.010 | No birth, peak φ 0.359567 | No birth, peak φ 0.526976 |

Increasing the width by 0.1% at the original budget retains formation. The first birth occurs at a shell radius of 10.8324, compared with 10.2924 at the original width. Its local axial field energy density is 28.0% lower. The proper axial field energy per unit angular volume changes from 59.730 to 50.103. The table uses each history’s own last zero-rest state immediately before its first positive-rest step. The JSON also gives the first positive step and common-time comparison. [All event brackets](results.json)

### Holding the mean emission time fixed

| Width / original | Width whose mean emission time is matched | Original energy budget | Energy budget of the 1.001-amplitude reference |
|---:|---:|---|---|
| 0.999 | 1.000 | No birth, peak φ 0.527850 | No birth, peak φ 0.521148 |
| 0.990 | 1.010 | No birth, peak φ 0.527068 | No birth, peak φ 0.474611 |
| 1.000 | 1.010 | Birth at 6.24430, density 0.05583 | Birth at 12.44139, density 0.00035 |

The 0.999-width source starts 0.00000275 emitter-time units later to preserve the original pulse’s energy centroid. Both original pulses form daughters, and both 0.999-width pulses at their respective original centroids reach radius 120 with zero daughter rest. Across the 48 histories, the largest measured relative discrepancy from the native energy target is 6.44 × 10⁻¹⁵. Across the timing controls, the largest measured discrepancy from the targeted native energy centroid is 8.68 × 10⁻¹⁹ emitter-time units. These tolerances refer to numerical quadrature on the stated meshes. [Independent quadrature and sampling sensitivity](../emitter/)

The unchanged-width rows also test a shift in the source clock. We delayed the original profile by 0.0000274915 emitter-time units, with a relative amplitude adjustment of about 2.86 × 10⁻⁸ to maintain its emitted energy. At the original energy budget, birth moved from shell time 6.24988 to 6.24430. At the larger budget, birth moved from 9.96339 to 12.44139, with the shell at radius 78.32265. The local axial density at that later birth was 0.00035347, approximately 3.25% of the unshifted value. The corresponding double-mesh times were 9.93587 and 12.19277. The delay has the same qualitative effect at these two resolutions, and the later time retains visible mesh dependence.

These finite histories show that source energy and mean emission time allow multiple formation outcomes in the chosen model. Locating full formation intervals requires a finer parameter search. The initial neutral precursor, its interactions, the single electromagnetic mode and the chosen shell geometry are benchmark assumptions. Predicting a late-time particle yield, or connecting the results to the observed hot universe, would require further physics and data.

## What is held fixed?

Let σ denote proper time on the emitting surface, σ₀ its switch-on time, r its instantaneous areal radius, and I its prescribed inward field amplitude. The inherited compact, positive source profile is evaluated at s = (σ − σ₀)/w. The support extends to s = 3 + ln(39)/4 + 1/16. The standard width parameter is w = 0.001 in model time units. We multiply w by a factor f. All scalar potential, electromagnetic response, initial matter and decay parameters retain their registered values. The emitter width and the shell's response width are separate parameters in this experiment. [Parent equations and amplitudes](../../HDBLAST_AXIAL_ENERGY_ORIGIN_20261202/launch/)

The two target budgets equal the original emitted energies at launch amplitudes A = 1 and A = 1.001. Each target uses the archived unmodified run on its own mesh. For each width we calibrate the dose against the actual source ledger

$$
E_{\rm src}=2\int r(\sigma)^3 I(\sigma)^2\,d\sigma.
$$

Energies omit the fixed volume of the unit three-sphere. A short integration evolves the same coupled system until the pulse is dark. The amplitude is multiplied by the square root of target energy divided by measured energy, and the solve is repeated to relative tolerance 3 × 10⁻¹³. An independent full evolution from the initial state verifies the calibrated energy. The fine-mesh targets are approximately 0.978037442439 and 0.979994345252. The maximum difference between either target and its nominal-mesh counterpart is below 4 × 10⁻¹² in the same energy units. [Calibration iterations and complete results](results.json)

The primary experiment holds σ₀ = 0. For timing controls, we delay the 0.99- and 1.00-width pulses to align their energy-weighted mean emission times with the 1.01-width pulse. We also delay a 0.999-width pulse to match the original 1.00-width pulse at its own registered time. Both original energy budgets produced births at that reference width. The mean is ∫σr³I² dσ / ∫r³I² dσ. The amplitude and onset are calibrated together. All of each pulse's support lies on or after the initial surface. A matched centroid still leaves the detailed timing and the field area ∫I dσ free to change. [Independent source quadrature](../emitter/) · [Complementary shape test](../shape/)

## How to read the data

A first birth is the first accepted solver step on which the comoving rest of charged daughters, D, becomes positive. Every formation record brackets this event with the last D = 0 state and the first D > 0 state. Each bracket gives shell time, emitting-surface time, radius, K, both field components, their energy and the particle rest ledger. Local axial field energy density is K(E² + B²)/2. The recorded proper axial field energy per unit angular volume is that density times the shell radius cubed. We also interpolate each recorded quantity between the two steps bracketing a common shell time of 6.251625052306012. Results at the common time and at each run's first particle formation answer different questions. The parent equations are integrated until both markers are available or a registered stopping condition is met. A case ending at radius 120 gives a finite interval over which D stayed zero. [Machine-readable records](results.json)

The standard mesh has 24 radial cells initially and 6 after remeshing at the registered time. The double and quadruple radial resolutions use the same CFL factor of 0.04, reducing the time step along with the spatial step. A separate run halves the time step on the standard mesh for widths 0.99, 1 and 1.01 at both budgets. The source-centroid control uses double and quadruple radial resolution. At the original energy and duration the nominal, double and quadruple meshes record positive incident field at 1,195, 2,391 and 4,783 emitter-clock knots during the pulse. Changing the duration by 0.1% changes its full support length by 0.00000397839 in these units.

From the repository root, reproduce this component with Python, NumPy and a C++17 compiler using the command below.

```sh
python -I -B research/HDBLAST_EQUAL_ENERGY_PREPARATION_20261202/scan/run.py \
  --output /tmp/hdblast-equal-energy/results.json \
  --traces /tmp/hdblast-equal-energy/traces --jobs 2
```

The optional trace directory stores the emitting radius and field during emission, the early shell response, and the shell's later scalar history for the three diagnostic analyses. The master driver verifies inherited inputs and reruns all components. [Master driver](../study.py) · [Source and sampling code](run.py)
