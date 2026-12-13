# Can more waves reverse the contraction?

[Illustrated summary](brief.pdf) · [Zenodo version](https://doi.org/10.5281/zenodo.25150904) · [Research context](context.md) · [Earlier two-wave result](../HDBLAST_FIRST_PULSE_20261213/README.md)

**The shell keeps shrinking throughout both incoming signals at both archived resolutions.** This holds for any finite selection of the allowed wave modes, even if substantial energy passes into the waves and charges. An energy balance limits how far the scalar can travel. It stays below 65% of the way from its starting position to the crest of its potential. A first bounce on the specified branch would require it to get past 78.8% while the shell retains more than 94% of its initial radius.

**A later bounce would take more than 440 times the duration of the longest supplied record.** This additional bound assumes the same regular dynamics, a turn in the stated radius and potential range and a scalar potential between zero and its crest during the final approach defined in [Section 4](turn.md#4-how-long-would-it-take-to-stop-shrinking). The shell would have to retain **between 94.01% and 98.31%** of its initial radius at that turn. The time bound is a necessary condition. No trajectory has been followed that far.

The earlier calculation controlled two waves. With a more specific initial charged state, **the amplification bound survives all 635 positive curl modes from index 3 through 12 together**. Electric amplitude increases by a factor over 11 million from a very small value at conformal time 20,000 to a specified drive threshold. The work transferred to the charged field has a positive average in one subtraction convention. Reversible polarization could account for it. Neither growth nor this work estimate establishes heating.

## Which conclusions travel together?

| Question | Scope and result | Derivation |
|---|---|---|
| Does the shell turn outward? | Either sign of curl, any finite selection. The expansion rate is below −0.013058 at each last sample, near proper time 0.00614. | [Equations and energy balance](model.md) · [Full records and bounce condition](turn.md) |
| Could it turn later? | If the same equations continue and the incident integral **from contact** stays at most 0.01313 through 0.0145, contraction persists to that time. Later incident data are unavailable. The separate test for a possible turn gives necessary conditions only. | [Continuation and first zero](turn.md) |
| Can the inputs be distinguished? | Four readings of a density and expansion combination distinguish the prescribed histories under bounded input error and timing error, unknown positive gain, offset and linear drift on the reported clock. | [Weights and exact threshold](contrast.md) |
| How do many waves grow? | Any nonempty subset of the positive band 3–12 with the same total seed. Accumulated drive reaches 10⁻⁷ after 249,000 and by 547,000 conformal units. | [Geometry](profiles.md) · [Growth and persistence](growth.md) |
| How much energy could they hold? | For all 47 modes through index 5, the absolute modified wave and charge density stays below 0.124% of the incident integral through proper time 0.002 over that whole interval. For 635 modes the 1% guarantee lasts through conformal time 632,000. | [Spectral limits](spectrum.md) |
| What do the charges receive? | With the fixed logarithmic subtraction, cumulative electrical work from contact, averaged over endpoints in the last 200 conformal units before crossing, exceeds 2.5 × 10⁻¹⁹ in comoving units. Static calibration leaves the sign open. | [Work and polarization](polarization.md) |
| Can spatial structure tighten the limits? | For ten particular waves at five wavelengths and a high cutoff, the sector stays below 1.79 × 10⁻¹¹ of scalar kinetic density over the specified late interval. | [One wavelength](torus.md) · [Five wavelengths together](mixed.md) |

The two energy ratios have **different denominators**. The spectral table uses a fixed integrated input. The spatial examples use the evolving scalar kinetic density. The end of any guarantee leaves later behavior undetermined.

## Assumptions and clocks

The input is prescribed. The finite-cutoff charged states evolve locally without spatial transport, magnetic deflection or collisions. The [model](model.md) fixes the initial data, charge, gravity law and subtraction range. The growth, spectral and work results further use the first-slope charged state, squared magnetic seed norm 10⁻³⁵, zero initial electric field, fixed logarithmic subtractions and a fixed canonical cutoff between 4 × 10⁶ and 2.5 × 10¹⁰. The spatial examples have their own cutoff and profile restrictions.

Times use dimensionless model units. Proper time is $t$, the reported clock is $s=\lambda t$ and conformal time obeys $d\eta=ds/\alpha$, where $\alpha$ is the radius divided by its initial value. The detailed field estimates concern the early interval through $t=.002$ or shorter prefixes. Only the contraction and scalar travel bounds here use the complete files.

## Reproduce the checks

Keep the study directories together under `research/`. In this directory run

```bash
python -I -B verify.py
```

The [workflow](../../.github/workflows/many-waves.yml) uses Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0. The script checks [file digests](SHA256SUMS) and runs the earlier [pair source](../HDBLAST_PAIR_SOURCE_20261213/), [initial state](../HDBLAST_INITIAL_STATE_20261213/), [after contact](../HDBLAST_AFTER_CONTACT_20261213/) and [first pulse](../HDBLAST_FIRST_PULSE_20261213/) checks before the new ones. The separate [duration experiment](../HDBLAST_PULSE_DURATION_20261213/) has its own checks.

The scripts verify numerical bounds, identities and input calculations. [geometry.py](geometry.py) also samples angular identities with 120 seeded draws and checks Gram matrices by quadrature. [brief.py](brief.py) uses Matplotlib to redraw the illustrated summary from stated results. Run it separately, since PDF metadata can change the digest.

These are internal checks of AI-assisted work. The derivations have not received external peer review. The same boundary history from a four-dimensional source would pass the same tests. A physical origin, transition to expansion and thermal history remain unresolved.

[License](LICENSE) · Ricardo Maldonado · 13 December 2026
