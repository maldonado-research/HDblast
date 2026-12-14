# Can the pulse explain primordial fluctuations?

Ricardo Maldonado · HDblast · 14 December 2026

[Two-page summary](brief.pdf) · [Interactive frequency test](https://maldonado-research.github.io/HDblast/scalar-power/) · [Zenodo edition](https://doi.org/10.5281/zenodo.25215372) · [Reproduction workflow](../../.github/workflows/scalar-power.yml)

**A pulse can start the expansion in this model without explaining the structure we see today.** The [previous study](https://doi.org/10.5281/zenodo.25199545) found a reduced model that reaches a radiation-dominated phase of sufficient size. Its cold estimate of primordial fluctuations was very small. We have now coupled the scalar field, gravity and radiation fluctuations in a four-dimensional approximation and tested both the initial pulse and the proposed source of heating.

* **The earlier example remains far too quiet.** For the first pulse at a bulk length of 10 nm the initial vacuum contribution to curvature power is $8.64\times10^{-55}$. Thermal energy exchange raises the result to $2.21\times10^{-43}$, or $8.74\times10^{-43}$ with thermal initial fluctuations as well. The reference from the cosmic microwave background is about $2.1\times10^{-9}$. Even the largest of the 16 original comparisons falls short by more than 26 orders of magnitude.
* **A different scalar potential permits a fit to one number.** With a shallower descent, changing the bulk length $L$ can set the power at one spatial scale to the reference value. This uses the measured amplitude as an input. The spectral tilt, tensor estimate and required frequencies then provide additional tests.
* **A timing constraint changes which pulses work.** Spreading the incident energy over a longer time lowers its frequencies. At fixed response, we show that any uniform stretch from 2 through 30 prevents either archived pulse from crossing the barrier before the first echo. Changing the field range, coupling and impedance with the pulse restores the crossing in six selected examples.

These are theoretical results under stated assumptions. There is no detection of extra dimensions or evidence here that a higher-dimensional blast caused the Big Bang.

## 1. A test with two independent perturbation calculations

[The method](method.md) follows the closed shell past its bounce, then starts a flat general-relativistic comparison solution. This approximation changes the expansion rate by about 0.3% at the match. A random impulse to the field takes the corresponding energy out of the radiation. We evolve a response backwards in spatially flat gauge and [covariances forwards in Newtonian gauge](newton.md). In five comparisons all four contributions to final power agree to within one part in $10^8$ between the numerical methods. This tests the equations and implementation under shared assumptions. It does not check the physical adequacy of the assumed drag or the initial state.

Could the earlier pulse have supplied the missing fluctuations directly? A separate [classical seed energy calculation](seedcost.md) tests a restricted passive scalar transfer. At curvature magnitude .01 and the later match, three spatial degrees alone would need at least 3.86 times the available shell matter energy at the bounce for a smooth reference spectrum. That would invalidate treating the seeds as small perturbations. Other sources or active bulk driving could change the conclusion.

## 2. What fitting the amplitude costs

For the following examples take the first input, reflection coefficient −.3, descent parameter $m=.02$ instead of .03, match at $\ln(a/a_{\rm contact})=7$, and start fluctuations at five times the Hubble frequency. The pivot is $k_*=.05$ per Mpc. The thermal and minimal choices differ only in the starting covariance. Both include later thermal kicks. The last column is the fraction of incoming squared amplitude below the trial bulk Planck scale $M_5$.

| Drag $g$ | Initial state | Fitted $L$ in m | Tilt $n_s$ | Vacuum tensor estimate $r$ | Fraction |
|---:|---|---:|---:|---:|---:|
| .01 | Minimal | $4.02\times10^{-31}$ | .9767 | .05659 | 13.45% |
| .01 | Thermal | $7.02\times10^{-31}$ | .9771 | .01844 | 18.99% |
| .03 | Minimal | $7.46\times10^{-31}$ | .9819 | .01467 | 19.71% |
| .03 | Thermal | $1.03\times10^{-30}$ | .9789 | .00769 | 23.82% |
| .10 | Minimal | $1.69\times10^{-30}$ | .9821 | .00197 | 31.48% |
| .10 | Thermal | $1.82\times10^{-30}$ | .9804 | .00168 | 32.87% |
| .30 | Minimal | $3.17\times10^{-30}$ | .9793 | .000212 | 44.73% |
| .30 | Thermal | $3.38\times10^{-30}$ | .9816 | .000186 | 46.35% |

The [CMB-only reference](https://arxiv.org/abs/2512.10613) gives $n_s=.9682\pm.0032$ and $r<.034$ at 95% confidence under its assumptions. Adding DESI shifts the tilt to $.9728\pm.0029$. The primary fits generally favor a higher tilt. At $g=.01$ the initial state changes which side of the tensor reference the estimate falls on. Varying the initialization time at the same fitted length changes the power by factors of about 0.50–1.68 across our sensitivity tests. These comparisons do not replace an observational likelihood.

[Changing when each mode starts](surfaces.md) can shift the tilt even at identical pivot power. In the thermal example at $g=.01$, fixing the starting physical momentum across neighboring modes changes $n_s$ from .97707 to .97296. In the minimal example at $g=.30$, it changes .97932 to .98862. A microscopic preparation rule is needed to choose between these predictions.

## 3. A frequency test and a way around part of it

The [frequency inventory](inventory.md) makes a conditional link between the measured amplitude, the tensor estimate and the portion of the original pulse below a proposed frequency cutoff. $M_5$ is a trial scale. Neither a sharp cutoff nor a 90% threshold is established physics. **All 48 fitted examples keep less than half the original pulse energy below that trial scale.** The full input is used when solving the equations.

[The continuous stretch bound](stretch.md) explains why lengthening the pulse alone fails. On the ascent the field sends too much energy back. [Changing the response with the pulse](joint.md) instead places 94.03%–99.55% below the trial scale and produces expanding solutions. Different launches give nearly identical local tilt and tensor ratios. This weakens the case for identifying the original launch from those observables.

A [further twelve trials at lower drag](surfaces.md) include nine cases that reach the contraction stop and three that expand to the match. With a sevenfold stretch and $g=.03$, the two inputs give opposite outcomes. Only the second expands to the match. With thermal initial conditions it puts 91.53% of incident energy below the trial scale. Starting that mode earlier with minimal fluctuations and letting the same thermal exchange operate produces only 65.3% of the target power at the same length.

Two difficulties remain even in the expanding examples. Extrapolating today's pivot wavelength all the way back to the bounce would take it far above the candidate bulk scale. We need a physical mechanism for initializing fluctuations later. Also, [a thermal diffusion test](drag.md) shows that the earlier weak-bias heating proposal cannot justify the fitted constant coupling with the trial diffusion coefficient.

**Next discriminating calculation.** Specify the microscopic energy transfer and its time correlations. Use those same interactions to evolve the background and prepare each spatial mode below a physically justified scale. Compare the resulting spectrum with an ordinary four-dimensional model having the same late expansion. A distinctive prediction must survive that comparison and changes in the initial state.

## 4. Reproduce the study

Keep the sibling studies in their repository locations. The [workflow](../../.github/workflows/scalar-power.yml) lists the exact paths and wheel hashes. The cumulative Zenodo archive also includes the numerical dependencies from earlier HDblast studies. From this directory, on Linux with a C++ compiler, Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0, run

```sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B replay.py
```

The default run recomputes and compares 247 rows in 16 tables and the data in [chart.json](chart.json). The optional `--write` flag replaces those outputs. [brief.py](brief.py) uses ReportLab and DejaVu fonts to rebuild the PDF separately.

| Files | What to check |
|---|---|
| [benchmark](benchmark.csv) · [gauge](gauge.csv) | Exact de Sitter comparison and independent perturbation solvers |
| [match](match.csv) · [history](history.csv) | Closed shell at two matching times and subsequent expansion |
| [original](original.csv) · [seedcost](seedcost.csv) | Earlier model and energy bounds for three scalar modes |
| [calibration](calibration.csv) · [sensitivity](sensitivity.csv) · [drag](drag.csv) | Fitted lengths, changing the initial time at fixed length, and the heating proposal |
| [thresholds](thresholds.csv) · [stretch_bounds](stretch_bounds.csv) · [stretch](stretch.csv) | Frequency requirements, continuous bounds and individual trajectories |
| [retimed](retimed.csv) · [joint](joint.csv) | New shell histories and six fits with changed response |
| [launch](launch.csv) · [surfaces](surfaces.csv) | Twelve additional trajectories, tilt shifts and thermal preparation |

The 48 calibrations include 32 combinations at $x_i=5$ (two pulses, two match times, four drag values and two initial states). Another 16 repeat the eight primary cases at $x_i=3$ and 7 with the length refitted. In contrast, [sensitivity.csv](sensitivity.csv) holds each primary length fixed at three alternative starts.

This AI-assisted theoretical study has not received external peer review. [License](LICENSE) covers the text and data under CC BY 4.0 and code under MIT.
