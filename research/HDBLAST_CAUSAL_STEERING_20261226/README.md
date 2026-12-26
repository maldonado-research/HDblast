# Same steering spectrum, different late pulses

**Ricardo Maldonado · HDblast · 26 December 2026**

[Five-page report](steering.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#steering) · [Reproduction](checks.md) · [Results](results.csv) · [Previous edition](https://doi.org/10.5281/zenodo.25655335)

**Two steering histories with the same Fourier magnitude at every frequency give opposite late flux changes.** In a five-dimensional simulation, one brightens the last exposure by **0.557%** and the other dims it by **3.475%**. The emitters deliver the same power at each age. Their angular distributions differ in time. The result shows why a steering power spectrum alone cannot determine the outcome of this particular finite observation.

## What the receiver sees

A spherical wall expands between two identical gravitational fields. Each stationary emitter releases radiation into a range of angles. The rays share the geometry and change it as they travel. The same solution advances the wall and accounts for absorption, expansion work and energy still in transit. We compare both trials with an unsteered band of the same width on a common wall clock.

| Change from unsteered | History A | History B |
|---|---:|---:|
| Previous mean flux | −0.5676% | −0.2503% |
| Late mean flux | **+0.5566%** | **−3.4745%** |
| Energy received through closing | −0.0244% | −0.0881% |
| Expansion work | −0.0184% | −0.0413% |
| Stored energy at closing | −0.0488% | −0.2783% |

A sends a quarter of the steering command immediately and the rest after 0.12 emitter time units. B sends three quarters after 0.06 and the rest after 0.18. Each command uses the same amplitude 0.004 and relaxation time 0.005. The delay distributions have the same mean 0.095 and variance 0.002725 including relaxation. The last part of B starts after the sampled source ages that feed the closing event.

The [phase calculation](phase.md) proves equality of the complete steering spectra in magnitude and of the total mechanical work for an idealized steering coordinate. Phase and a third time moment distinguish the histories. These identities apply to the control variable. Photon spectra, pressure, and work through a finite time need not agree. A shorter pair finishes inside the tested source interval. Its late flux changes also have opposite signs, **−0.0610%** and **+0.0447%**. The spacings were selected to expose the ambiguity.

## What changed since the previous study?

1. **More room for unavailable channels.** The previous prescription tolerated [about 0.632% loss](../HDBLAST_THERMAL_BANDS_20261226/loss.md) of spectral capacity for the gradual continuum pair. We now widen the band by 25% in $\sin^3\theta$ and taper the edges. [Source bounds](source.md) allow **12%** uniformly unavailable power through age 0.8 for the tapered profile, even with discrete angular harmonics and continuous normal frequencies. **12.5% fails** by age 0.60. This test removes channels without heating the source.
2. **Finite steering response.** With a mean lag of 0.04, exponentially relaxing steering yields **+0.8263%** while a pure delay gives **−0.3982%** at amplitude 0.004. At amplitude 0.005 and relaxation time 0.005 the late gain reaches **6.0669%**, with 0.1017% less cumulative input. [Two numerical methods](grid.md) locate several sign changes, including a narrow region where stored energy and surface density change in opposite directions.
3. **Steering work.** An [overdamped actuator](actuator.md) can be charged against the internal energy store and local entropy allowance. Its assumed stiffness gives a drag power below 0.254% of the emitted power during steering. Building the delays and controlling each frequency could cost more.

## Interpretation and next test

The exact identities concern a specified control law. The [transport results](transport.md) are numerical, and the power and work constraints are conditional on the material model. In particular, only steering has a finite response here. Spectral transmission can still be changed instantaneously. The receiving surface absorbs all incident radiation and uses an assumed equation of state. No observed cosmological signal is used. Neither visible plasma formation nor a higher-dimensional origin of the Big Bang follows.

A decisive next test would impose a causal, frequency-dependent transmission law on each spherical harmonic, charge the required work and account for any new frequencies or returning flux. Check the full stress and entropy budgets before repeating the two exposures. Also vary the observation interval to measure how much phase information is lost on integration. An observational test would need a defensible map to a detector and alternative source histories.
