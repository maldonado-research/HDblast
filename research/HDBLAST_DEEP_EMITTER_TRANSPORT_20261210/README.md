# Radiation from a deep source reaching a contracting shell

Could the radiation source used in the HDblast simulations still trigger the same early event if it started far enough from the receiver to satisfy its own gravity? At the outermost allowed launch position, the first light arrives **too late by a factor of about 387–421**. The radiation that arrives later carries appreciable energy. In the reference case the receiver measures **24.90% of the energy emitted toward it**. It keeps contracting throughout. A separate bound shows that even changing the receiver’s material pressure cannot restart expansion from these initial conditions if its energy density plus pressure stays nonnegative. All times, radii and energies below use the dimensionless conventions of the simulation. [Prior source-mass calculation](../HDBLAST_GRAVITATING_PREPARATION_20261204/constraints/emitter.md) · [Working archive](https://doi.org/10.5281/zenodo.25040388)

![Earlier trigger times and first light from the deeper source, alongside the analytical limit on received energy and three simulated pulse strengths](transport.png)

The first panel compares events on the same receiving clock. The earlier launch is a timing reference from a different model. In the second, both the numerator and denominator count the two identical emitting faces. Each energy is measured by the local observer at its own surface. The endpoints of the line describe limits.

## Which early events are possible?

The source and the receiver start at rest on the same static time slice. The gap between them is initially empty of radiation and has gravitational mass parameter 4. The source contains 0.978115 energy per unit solid angle on each side of the receiver. Its own gravity restricts its initial radius to at most 1.277130 for the construction tested. The receiver starts at radius 2. A radial light signal from that outermost position reaches it at time 0.911576, when its radius is already 1.780177. Starting deeper in the same untrapped region delays the signal further.

Earlier runs placed a source near radius 1.996005. Their simulated trigger fired between 0.002163 and 0.002353. Working backwards from the 0.002190 trigger requires a launch radius of at least 1.995631. At that radius the permitted initial source energy is at most 0.473183, below the 0.978115 used to calibrate it. Changing the shape of a pulse launched at time zero cannot close this timing gap. Changing the initial state, or supplying radiation before that slice, poses a different physical question. [Light rays and two timing methods](ray/README.md) · [Trigger times and radius inversion](native/README.md)

## How much energy does the receiver absorb?

The gravitating sources emit into two mirror-image gaps. The receiver perfectly absorbs the arriving radial radiation and adds it to a fluid with pressure equal to one third of its energy density. The receiver’s motion changes the frequency it measures. Recoil also changes the motion of each emitter during the pulse. The source energy, bulk gravitational mass and locally absorbed energy have separate balance equations. In particular, compression can increase the energy already stored on the receiver after radiation arrives. [Equations and energy balance](finite/README.md)

| Fraction of each source’s initial energy sent toward receiver | Combined emitted energy | Locally absorbed energy | Received / emitted |
| ---: | ---: | ---: | ---: |
| 1% | 0.019562 | 0.006464 | 33.04% |
| 50% | 0.978115 | 0.243565 | 24.90% |
| 90% | 1.760607 | 0.321516 | 18.26% |

These three rows use the same archived two-oscillator power shape. The 50% case matches the energy directed toward the wall by the earlier isolated current sheet. We hold the other half in the source as rest energy to preserve its vacuum interior. The 90% run tests a more strongly directed source. An offset oscillator preparation at 50% gives 0.243558 absorbed. The source particles and their initial energy are assumed present. No calculation here generates that initial population. [Pulse normalization and numerical records](native/README.md)

For any nonnegative emitted power in this benchmark, the mass and clock equations bound the received energy per unit comoving solid angle by **0.3260325543 × (2f − f²)**, using the unrounded coefficient in the calculation. Here f is the fraction of each source's initial rest energy emitted toward the wall. For f = 0.5 the ceiling is 0.244524, or just under 25.00% of the emitted energy. Progressively shorter test pulses approach the analytical limit. The proof applies while both surfaces remain timelike, ordered and in the communicating exterior. For the strong 99% long pulse the source reaches a marginal sphere, where the exterior calculation no longer determines the fate of later radiation. [Derivation and assumptions](proof.md) · [Independent solution and short-pulse limit](independent/README.md)

## What this tells us about HDblast

The no-bounce result extends beyond the assumed radiation fluid. Let $H$ be the shell’s fractional expansion rate, negative during contraction. For any regular isotropic absorbing fluid whose density plus pressure stays nonnegative (the null energy condition), the equations give $dH/d\tau\le-0.31636746$ on the communicating exterior after the first ray. The geometric mass remaining in the gap keeps $H$ falling, even if the material reaches vacuum-like pressure. The acceleration of the radius itself is a different quantity. This extension excludes a turnaround at this benchmark. The numerical absorption percentages still use radiation pressure. [Pressure-independent contraction bound](pressure.md)

Within this five-dimensional, spherical model, the same prepared source cannot both satisfy the adopted gravity constraint and cause the earlier trigger on schedule. It can deliver energy later to a contracting shell. To test whether later arrival can produce the proposed particles, the next calculation needs to transport a signed electromagnetic field to the moving shell and compute its absorption, scattering and coupling to matter. A radial power profile discards polarization and phase. Perfect conversion into a radiation fluid is a model input. These results alone supply neither a mechanism for starting hot expansion nor an observational significance level for HDblast. [Related research and differences in physical assumptions](literature.md)

## Reproduce the calculation

From this directory in the repository or in the archive’s repository layout, run the commands below. Use a new or empty output directory. The verifier authenticates the five historical inputs using SHA-256. It regenerates the light-ray map, finite pulse sweep, second formulation using a different evolution clock and the two calibrated oscillator preparations, then checks the records and physical constraints. The reference environment uses Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8 for the figure. [Input digests](inputs.sha256) · [Verification code](verify.py)

```sh
python -I -B verify.py --output-dir /tmp/hdblast-transport-replay
python -I -B figure.py --records /tmp/hdblast-transport-replay --output /tmp/hdblast-transport.png
```
