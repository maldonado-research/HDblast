# Can a gravitational wave take the shorter path?

**HDblast · Ricardo Maldonado · 14 December 2026 · Research note and reproducible model calculation**

The [previous study](https://doi.org/10.5281/zenodo.25165890) found a faster path for light through a five-dimensional region adjoining a round shell. An available path alone does not tell us whether a wave travels along it. Here a specified, weak, localized tensor stress gives a nonzero first gravitational signal on that path under smooth, transverse propagation conditions. Its two polarizations encode the launch direction. This offers a way to test the geometry with **one source and two receivers**.

[Explore the intervals](https://maldonado-research.github.io/HDblast/first-signal/) · [Download the offline calculation](https://maldonado-research.github.io/HDblast/first-signal/HDblast_First_Signal.zip) · [Geometry](geometry.md) · [Fixed positions](fixed.md) · [Field calculation](signal.md) · [Checks and references](controls.md)

## The experiment

1. Fix two comoving receivers on the same great circle at $1/47$ and $5/47$ radians from the source. Use one emission at clock $s=3.4$. Keep the angular positions unchanged when changing the model.
2. For the calibrated stress in [signal.md](signal.md), measure the leading plus and cross components in transported frames. Call their ratio $r=H_+/H_\times$. At each receiver the ideal ratio equals $b_e$, the fraction of the initial ray velocity tangent to the shell.
3. Compare $D=10^6(1-r_{\rm far}/r_{\rm near})$ in parts per million (ppm). This cancels a common relative source gain. Independent timing experiments can check the same number through the ratio of two derivatives of angular reach with respect to emission time.

For a single freely accessible, isotropic speed confined to the shell, the **timing** prediction is zero, even for a speed changing in time. The polarization comparison needs the corresponding matched coupling and equal propagation of the two components. More general four-dimensional models can evade the test.

## What the calculation gives

$R$ is the signed reflection amplitude of a separate internal channel. The two partial families cover $|R|\in[0.299,0.300]\cup[0.310,0.316]$. In particular $R=\pm0.300$ reflects the same 9% of incident power. The sign changes the background response and hence the geometry sampled by the probe.

| Internal boundary | $D$ in ppm | Near time lead | Far time lead |
| --- | ---: | ---: | ---: |
| Fixed, $R=-1$ | 0.15086–0.18497 | 0.212–0.264 | 22.48–32.96 |
| Negative partial | 0.26466–0.31654 | 0.347–0.424 | 43.41–56.20 |
| Matched, $R=0$ | 0.35805–0.42571 | 0.459–0.558 | 57.37–79.02 |
| Positive partial | 0.47680–0.59817 | 0.602–0.769 | 75.15–114.97 |
| Free, $R=1$ | 0.93957–1.18725 | 1.153–1.489 | 143.92–238.54 |

Time leads over light confined to the shell are in **billionths of the AdS time unit**. The table rounds outwards. These are deterministic enclosures conditional on the archived background bounds, with no probability attached. They are not measurements.

**How far can these ranges be widened?** At this start the smallest adjacent gap exceeds 0.0415 ppm. A total additive uncertainty of ±0.020 ppm on each prediction preserves separation of all five. For just the two partial families the gap exceeds 0.160 ppm, so ±0.080 ppm on each still works. These are sufficient error budgets on $D$, including source preparation, finite pulse width, timing, alignment and calibration. We have no evidence that such precision can be reached.

The start was selected after inspecting the scan and stays inside the clock interval $(3,4)$. Of 28 common starts, 10 give mutually disjoint ordered geometric ranges for all five families, from 2.8 through 3.7 in steps of 0.1. At 1.0 all five ranges coincide. The scan includes windows that cross delayed pulse joins. For those windows in particular, use the numbers only as geometric factors unless the required wave regularity is separately established.

**Why the time of the measurement matters.** In a [soluble flat-slab test](finite.md) the polarization ratio at a single receiver shifts by 0.01429 ppm and then 0.02143 ppm at two times just behind the front, even before the second image can arrive. The second shift alone is comparable to the full five-family error budget. Only a differential shift between receivers affects the proposed comparison. The slab gives no numerical bound for the evolving shell.

## What is established and what remains open

* **Geometry.** The first ray has a positive transverse beam area. A bound on its angular gain also bounds how early it reaches a fixed receiver. The fixed-position result does not require selecting a different distance for each model.
* **Wave theory.** The conditional first term for a particular imposed tensor source scales as elapsed proper time to the power $5/2$. A family of smooth pulses with bounded peak stress has a nonzero early trace for sufficiently small widths under the stated hypotheses. The signal shrinks as the width decreases. A spherical radial pulse alone gives zero linear tensor drive.
* **Next discriminating calculation.** Solve the time-dependent tensor boundary problem at finite bandwidth near grazing incidence. Compare directly computed ratios to the geometric prediction as width decreases. Resolve the very short lead, account for both receiver response functions and show convergence with error below the relevant budget. Failure would limit this probe even if the ray geometry survives.

This study supplies no source mechanism for the Big Bang, reheating calculation, observational detection or unique identification of an extra dimension. It is an AI-assisted theoretical study with internal checks. No external review is implied.

## Reproduce the numbers

With Node.js 20 or newer, from the repository root or the extracted archive, run

~~~sh
node research/HDBLAST_FIRST_SIGNAL_20261214/replay.cjs
~~~

No network or packages are required. The script checks the Git blob identifier of the [input](../HDBLAST_ECHO_GEOMETRY_20261213/windows.csv), evaluates all 3,416 rows, requires byte-for-byte agreement with both result tables and runs [three independent controls](controls.md). The archive includes the frozen input. The upstream derivation and full prior history are available at [the source revision](https://github.com/maldonado-research/HDblast/tree/ed1c4ff249b8970406f48f4775f9ba58ac1ca314/research/HDBLAST_ECHO_GEOMETRY_20261213). Replaying this study assumes the input bounds. It does not rerun the upstream evolution or validate a continuum limit of initial data.

* [flight.csv](flight.csv) has 305 rows. Divide ticks by 100 for $s$. At the nominal end clock, mu and arrival are absolute normal fractions, tangent is $b_e$, shift is received over emitted frequency, area is transverse three-volume per unit launch solid angle, and cross and plus multiply $Q_s\delta^{5/2}$ for $H$. The **fixed** columns give $b_e$ at a fixed angle, and **lead_nano** gives the corresponding proper lead times $10^9$. For these columns the stop tick labels the nominal window. The actual arrival is earlier.
* [paired.csv](paired.csv) has 140 rows. The near clock interval is 10 ticks and the far one 50. The ratio is far over near and gap is $10^6$ times one minus that ratio. Unprefixed columns use fixed clocks. **fixed_ratio** and **fixed_gap** use the common receiver positions in the experiment. The family called fixed refers to $R=-1$.
* Rows combine bounds over the archived cases and refinements. The same case is used for the two legs before taking the family envelope. All lower and upper endpoints are rounded outwards to 12 decimal places. The material is covered by the [project licenses](LICENSE).
