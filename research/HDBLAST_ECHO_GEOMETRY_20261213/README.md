# Can an echo reveal an extra dimension?

HDblast · Ricardo Maldonado · 13 December 2026 · [Four-page brief](brief.pdf) · [Zenodo](https://doi.org/10.5281/zenodo.25165890)

**The echo alone cannot tell us.** An internal wave can change when a contracting shell begins expanding. A continuum of ordinary oscillators on the shell can reproduce the same delayed force, energy and pressure. To probe the surrounding geometry we ask how far a localized signal could travel if it could leave the shell and return.

**In this five-dimensional model a signal can reach farther in one uninterrupted flight than if it must return to the shell at four intermediate times.** We prove that the optimal ray stays inside the shell between its endpoints. A signal confined to the shell already passes through it at every instant. Requiring those visits costs it no distance, even for a freely accessible speed that varies with time.

This is a theoretical comparison of causal paths. The inputs are prescribed histories. There is no detection of such a signal and no inference that a higher-dimensional event caused the Big Bang.

## The same reflected power can give different outcomes

In the [preceding study](https://doi.org/10.5281/zenodo.25163479) the far end reflected all the energy. Here a second channel carries most of the energy onward. Choose a round trip of 2 in channel time, initial impedance 1 and scalar descent parameter 0.08. Two impedance ratios, 13/7 and 7/13, both reflect **9%** of the power incident at the internal join. The returning amplitudes have opposite signs.

| Amplitude at the join | First turn or exclusion checkpoint, in proper model time |
|---|---|
| −0.300 to −0.299 | First turn at 6.16 to 7.39 |
| +0.299 to +0.300 | Exclusion by 6.22 |
| −0.316 to −0.310 | First turn at 5.94 to 6.74 |
| +0.310 to +0.316 | Exclusion by 6.19 |

These are closed parameter intervals. The negative partial returns allow a turn while the scalar is still moving forward. A fixed end reverses the field before the shell turns. Exclusion assumes the same regular gravity, a potential between zero and 0.01272 from the checkpoint to a proposed turn, and a proposed turn radius at least $10^{-4}$ times the initial radius. A turn guarantees only a local expanding interval. The 9% refers to the internal join at each encounter.

## A prediction before any turn

After the incident drive ends, adopt the [local five-dimensional solution](gr.md) with identical reflected interiors, ingoing radial radiation and the exact mass constraint. Consider an infinitesimal probe in that geometry. The channel coordinate remains internal.

For a nearby comoving receiver at arc distance $L$ at emission, the leading proper time advantage of the bulk ray is
$$
 t_{\rm shell}-t_{\rm bulk}=\frac{[3(e+p)]^2}{24}L^3+o(L^3)
$$
in model units, for positive shell enthalpy $e+p$ and the chosen inward orientation. Tension drops out. The [finite calculation](optics.md) bounds the advantage over finite intervals without truncating this expansion.

Let the **gap** be the largest reachable angle in one flight minus the sum of the largest angles in five equal parts. Compare the gap on the channel clock from 3.7 to 4.2 with the gap from 1.5 to 2.0 for the same history. A constant angular shortfall per flight cancels in this change.

| Channel | Change in gap, nanoradians |
|---|---:|
| Fixed end | −1.995 to −0.726 |
| Negative partial return | 3.811 to 4.967 |
| Matched, no reflection | 8.262 to 10.070 |
| Positive partial return | 13.934 to 18.071 |
| Free end | 35.523 to 44.331 |

The five ranges remain separate for total additive errors up to **1.64 nanoradians** in the change. A smaller error of **0.72 nanoradians** suffices to distinguish every range from zero. These numbers concern angles on the model shell. See [what would need to be measured](test.md).

We used two prescribed signals on two input grids, seven reflection cases and two solver step sizes. Each run encloses the coefficients on 61 intervals. The 3,416 records overlap. The ranges and times were selected during exploration. The exact matching is an added assumption, as are the isotropic effective stress, bulk radiation prescription and availability of the paths. A propagating field can have zero amplitude on a geometrically allowed ray. Source delays, detection thresholds and alternative routes can also change a measured result.

## Read or reproduce

| Question | Derivations, data and checks |
|---|---|
| How does the internal join work? | [Energy and pressure](junction.md) · [Solver](partial.py) · [56 event rows](partial.csv) |
| Can ordinary local matter mimic it? | [Oscillator response](mimic.md) · [Spectral checks](spectrum.py) |
| What supports the bulk metric? | [Einstein and Israel equations](gr.md) · [Signed stress](charge.md) · [Checks](charge.py) |
| Is the optimum on the retained side? | [Local coefficient](local.md) · [Optimal ray and strict loss](optimum.md) |
| How are finite distances bounded? | [Time-dependent comparison](optics.md) · [Constant comparisons](upper.md) · [Intervals](windows.inc) · [Data](windows.csv) |
| Can the channels be distinguished? | [Measurement design](test.md) · [Rational checks](reach.py) · [Reach](reach.csv) · [Paired change](change.csv) |
| Do numerical rays agree? | [Short rays](rays.md) · [Code](rays.py) · [Data](rays.csv) · [Five-part test](relay.md) · [Code](relay.py) · [Data](relay.csv) |
| What has been studied before? | [Literature and limitations](context.md) |

Keep the neighboring study directories together and run `python -I -B verify.py` here with assertions enabled. This checks [file hashes](SHA256SUMS), replays the seven linked earlier studies and verifies this edition. The separate duration experiment has its own replay. The workflow uses Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0 and g++ with C++17. The [earlier interval assumptions](../HDBLAST_FINITE_CHANNEL_20261213/enclosures.md) apply. Matplotlib is optional to rebuild the PDF.

AI-assisted research with internal checks. Independent external review, an observable signal calculation, the source of the incident histories, heating and sustained expansion remain open. [License](LICENSE).
