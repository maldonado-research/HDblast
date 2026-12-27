# Can the resonators load fast enough?

**Ricardo Maldonado · HDblast · 27 December 2026**

[Four-page report](resonators.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#resonators) · [Reproduction and sources](checks.md) · [Earlier tracking result](../HDBLAST_POSITIVE_TRACKING_20261227/README.md)

**A reflecting resonator fails the longer of the two previous storage settings even if the returning waves interfere as favorably as possible.** At the same outgoing power and normal stress, the launch leaves too little room for the energy needed to cancel reflection. An alternative switch can fit in a model with prepared inputs. Preparing them from a thermal field remains open.

The hypothetical source is a stationary self-gravitating surface in five-dimensional anti-de Sitter space. It emits a pulse toward an expanding shell. All times below are proper ages or durations at the source in units of the anti-de Sitter radius with light speed one. This calculation tests a source of radiation. It provides no observation of a higher-dimensional origin of the Big Bang.

## The pressure test

Both stores emit half the power $J$. Their energy lifetimes are $\tau$ and $2\tau$. Compare stored energy $B$ with simultaneous output power at age 0.10001. The shell pressure and the previously assumed steering reserve require $B/J<0.0002435$. This ceiling also holds with the earlier short smoothing of the launch.

| Shorter lifetime | Ideal $B/J$ | Passive resonator $B/J$ must exceed | Result with reflecting inlet |
|---:|---:|---:|---|
| 0.00010 | 0.000150 | 0.00018726 | Open |
| 0.00014 | 0.000210 | 0.00026216 | Excluded |
| 0.00016 | 0.000240 | 0.00029961 | Excluded |

The [wave bound](resonator.md) assumes no direct transmission, a frozen decay law bounding all leakage, thermal illumination restricted to the launch cone, isotropic internal radiation pressure $B/3$ and the original output. A passive device of this type needs **$\tau<0.0001301$**. A finite-interval energy inequality gives this result without assuming steady state. Two particular consequences follow.

* At 0.00016, retaining the same outputs requires peak drive power above 68.9% of simultaneous output on ages 0.10001 to 0.10401. Net work transferred to the resonant radiation from 0.10001 to 0.10051 must exceed 66.6% of the energy emitted during that shorter interval. This term may involve internal transfers.
* At 0.00010, with a separate temporal covariance assumption and independent angular harmonics, a uniform cap on the number of complex storage states per harmonic copy and scalar species must be at least 37 across the two branches. The [independent numerical checks](numerical/check.md) reproduce the shell pressure, mode count and work estimates and test energy balance with two driven resonators.

**How much direct transmission is needed?** If a lossless prompt path bypasses the resonators at 0.00016, its [power on its own](resonator.md#how-much-direct-transmission-would-change-the-test) must exceed 1.35% of simultaneous output at some point on the launch interval. If direct and resonant powers add without interference in each outgoing branch, that necessary peak rises above 13.8%. Neither value guarantees a working source.

A [coherent envelope example](coherent/README.md) reproduces the two total powers with a direct contribution below 4.008% in isolation. At constant power the missing 32% comes from constructive interference. This uses a prescribed coherent drive and an ideal rotation. Thermal preparation and the angular stress remain open.

**Can a thermal copy do the same?** With the direct term capped at 4.008% of output, the resonant and direct waves need [normalized field correlation above 0.465](coherent/thermal.md) somewhere in the launch interval. A simple delayed replica of the specified thermal spectrum stays below 0.43 for delays between 0.00008 and 0.00032. An actual resonant filter can reshape the spectrum, so that case remains open.

## Can another design avoid reflection?

These are separate tests of an alternate device. Its input switch sends one output to the store and returns the unused energy locally. Orthogonal flight paths replace reflective resonators. The loading bound above does not apply to the lines.

1. **Thermal input.** A [common split in each carrier class](split/split.md) gives the prescribed angular power at fixed temperature without opening whole angular multiplets one at a time. At the original frequency cutoff, the fractional transmission stays below 0.932.
2. **Switching.** A pair of [equal-frequency oscillators](switch/switch.md) can split energy with zero net switching work. A whole bank using the original low frequencies with a common duration fails the pressure test at 0.00016. [Removing the slowest carriers](switch/cutoff.md) raises the minimum frequency from 136000 to 680000. The faster bank fits with a reserve surplus above $1.50\,10^{-8}$ using the original exponential inventory. It requires prepared batches and a permanently loaded bank.
3. **Release.** [Fixed delay lines](paths/paths.md) with the same prescribed input change the normalized angular distribution by less than 0.162 parts per million in total variation at every age from 0.52 to 0.80, relative to the smoothed corrected exponential output. They change total output slightly. The example assumes 16,777,216 orthogonal shares per class, ideal matching and negligible hardware stress. Even this small perturbation is included in a [separate reserve check](switch/cutoff.md).

**A distinguishing test.** Inject an isolated pulse of known duration into the ideal paths. The last copy ends after a further $2\tau(1+\log 2^{24})$, about 0.00564 for $\tau=0.00016$. The exponential law predicts continuing decay. Finite sensitivity or unresolved paths could hide the difference. This is a prediction of the instrument models at the source.

## Next calculation

Replace the programmed batches with a finite collection of incident thermal wave packets. Keep the correlations of both outputs and charge the energy and entropy of preparation, reset and returned radiation. Test how frequency shifts at fixed angular degree redistribute the outgoing directions. Only then apply the corrected pulse to the moving receiver. Earlier receiver contrasts cannot be transferred to the new source without a new evolution. Formation of a visible plasma and thermal equilibration remain separate issues.
